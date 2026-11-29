import contextlib
import csv
import io
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import dendropy
import pandas as pd

from bin import compare_trees
from bin.reconstruct_sim_tree import build_dendropy_tree, read_sim_log


PROJECT = Path(__file__).resolve().parents[1]
MATCHING_TREE = "((center_1_3[&type=center]:7,edge_2_3:7)[&posterior=1]:2,(edge_3_3:4,center_4_3:4):5)"
DIFFERENT_TREE = "((center_1_3:7,edge_3_3:7):2,(edge_2_3:4,center_4_3:4):5)"


class CompareTreesTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.ancestry = self.directory / "ancestry.tsv"
        # x is a unary ancestor: x + a must collapse into a branch of length 2.
        pd.DataFrame([
            ("r", None, 0, 1, "center"),
            ("x", "r", 1, 2, "center"),
            ("a", "x", 2, 3, "center"),
            ("b", "r", 1, 6, "edge"),
            ("1", "a", 3, 10, "center"),
            ("2", "a", 3, 10, "edge"),
            ("3", "b", 6, 10, "edge"),
            ("4", "b", 6, 10, "center"),
        ], columns=["id", "parent_id", "birth_date", "death_date", "states"]).to_csv(
            self.ancestry, sep="\t", index=False,
        )
        self.summary = self.directory / "summary.tree"
        self.write_summary(MATCHING_TREE)

    def write_summary(self, *trees):
        records = "\n".join(f"Tree MCC{i} = [&R] {tree};" for i, tree in enumerate(trees))
        self.summary.write_text(f"#NEXUS\nBegin trees;\n{records}\nEnd;\n")

    def load_summary(self):
        return compare_trees.load_beast_tree(self.summary, dendropy.TaxonNamespace())

    def simulation_tree(self):
        return build_dendropy_tree(read_sim_log(self.ancestry))

    def run_cli(self, *options):
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        env.setdefault("MPLCONFIGDIR", str(self.directory / "matplotlib"))
        return subprocess.run(
            [sys.executable, str(PROJECT / "bin" / "compare_trees.py"),
             "--beast-tree", str(self.summary), "--ancestry-log", str(self.ancestry), *options],
            cwd=self.directory, env=env, text=True, capture_output=True,
        )

    def read_metrics(self, path):
        with path.open() as handle:
            return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}

    def test_matching_tree_collapses_ancestors_and_preserves_inputs(self):
        sim_tree, inferred_tree = self.simulation_tree(), self.load_summary()
        before = [tree.as_string(schema="newick", suppress_leaf_node_labels=False)
                  for tree in (sim_tree, inferred_tree)]
        result = compare_trees.compare_trees(sim_tree, inferred_tree)
        self.assertEqual(result.metrics["rf_distance"], 0)
        self.assertEqual(result.metrics["normalized_rf_distance"], 0)
        self.assertEqual(result.metrics["sim_branching_ancestors"], 3)
        self.assertAlmostEqual(result.metrics["pairwise_distance_spearman_rho"], 1)
        self.assertAlmostEqual(result.metrics["pairwise_distance_mean_absolute_error_scaled"], 0)
        self.assertFalse(result.only_inferred)
        self.assertFalse(result.only_sim)
        self.assertEqual(before, [tree.as_string(schema="newick", suppress_leaf_node_labels=False)
                                  for tree in (sim_tree, inferred_tree)])

    def test_known_topology_difference_reports_correct_clades(self):
        self.write_summary(DIFFERENT_TREE)
        result = compare_trees.compare_trees(self.simulation_tree(), self.load_summary())
        self.assertEqual(result.metrics["rf_distance"], 4)
        self.assertEqual(result.metrics["normalized_rf_distance"], 1)
        self.assertEqual(result.only_inferred, {frozenset(("1", "3")), frozenset(("2", "4"))})
        self.assertEqual(result.only_sim, {frozenset(("1", "2")), frozenset(("3", "4"))})

    def test_branch_length_scale_does_not_change_distance_metrics(self):
        inferred = self.load_summary()
        for node in inferred.preorder_node_iter():
            if node.edge_length is not None:
                node.edge_length *= 12
        result = compare_trees.compare_trees(self.simulation_tree(), inferred)
        self.assertAlmostEqual(result.metrics["pairwise_distance_mean_absolute_error_scaled"], 0)

    def test_cli_writes_metrics_and_readable_report(self):
        output = self.directory / "nested" / "metrics.tsv"
        result = self.run_cli("--output", str(output))
        self.assertEqual(result.returncode, 0, result.stderr)
        metrics = self.read_metrics(output)
        self.assertEqual(metrics["simulation_branch_length"], "time")
        self.assertEqual(metrics["tips_compared"], "4")
        self.assertEqual(metrics["rf_distance"], "0")
        self.assertIn("RF distance: 0", result.stdout)
        self.assertIn("Clades only in inferred: 0", result.stdout)

    def test_cli_mutation_mode_uses_generations(self):
        result = self.run_cli("--branch-length", "mutation")
        self.assertEqual(result.returncode, 0, result.stderr)
        metrics = self.read_metrics(self.directory / "tree_comparison.tsv")
        self.assertEqual(metrics["simulation_branch_length"], "mutation")
        self.assertEqual(metrics["rf_distance"], "0")
        self.assertGreater(float(metrics["pairwise_distance_mean_absolute_error_scaled"]), 0)

    def test_mismatched_tips_fail_without_writing_metrics(self):
        self.write_summary(MATCHING_TREE.replace("center_4_3", "center_5_3"))
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Only in sim: ['4']; only in inferred: ['5']", result.stderr)
        self.assertFalse((self.directory / "tree_comparison.tsv").exists())

    def test_posterior_collection_is_rejected(self):
        self.write_summary(MATCHING_TREE, DIFFERENT_TREE)
        result = self.run_cli()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Expected exactly one summary tree", result.stderr)
        self.assertIn("TreeAnnotator", result.stderr)

    def test_duplicate_cell_ids_after_normalization_are_rejected(self):
        self.write_summary(MATCHING_TREE.replace("edge_2_3", "edge_1_9"))
        with self.assertRaisesRegex(ValueError, "duplicate cell ID 1"):
            self.load_summary()

    def test_nexus_translation_table_resolves_cells_before_normalization(self):
        self.summary.write_text(
            "#NEXUS\nBegin trees;\nTranslate\n"
            "3 center_1_3,\n1 edge_2_3,\n4 edge_3_3,\n2 center_4_3;\n"
            "Tree MCC = [&R] ((3:7,1:7):2,(4:4,2:4):5);\nEnd;\n"
        )
        result = compare_trees.compare_trees(self.simulation_tree(), self.load_summary())
        self.assertEqual(result.metrics["rf_distance"], 0)
        self.assertAlmostEqual(result.metrics["pairwise_distance_mean_absolute_error_scaled"], 0)

    def test_cli_refuses_to_overwrite_input(self):
        before = self.ancestry.read_bytes()
        result = self.run_cli("--output", str(self.ancestry))
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.ancestry.read_bytes(), before)

    def test_invalid_lengths_and_degenerate_distances_are_rejected(self):
        for newick, message in [
            ("((1:-1,2:1):1,(3:1,4:1):1);", "nonnegative"),
            ("((1,2):1,(3:1,4:1):1);", "nonnegative"),
            ("((1:0,2:0):0,(3:0,4:0):0);", "positive maximum"),
        ]:
            with self.subTest(newick=newick):
                inferred = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
                with self.assertRaisesRegex(ValueError, message):
                    compare_trees.compare_trees(self.simulation_tree(), inferred)

    def test_constant_pairwise_distances_have_undefined_rank_correlation(self):
        tree = dendropy.Tree.get(data="(1:1,2:1,3:1,4:1);", schema="newick", rooting="force-rooted")
        result = compare_trees.compare_trees(tree, tree)
        self.assertTrue(math.isnan(result.metrics["pairwise_distance_spearman_rho"]))
        self.assertEqual(result.metrics["pairwise_distance_mean_absolute_error_scaled"], 0)

    def test_fewer_than_three_tips_are_rejected(self):
        tree = dendropy.Tree.get(data="(1:1,2:1);", schema="newick", rooting="force-rooted")
        with self.assertRaisesRegex(ValueError, "At least 3 matching tips"):
            compare_trees.compare_trees(tree, tree)

    def test_sampled_ancestor_is_not_silently_removed(self):
        sim_tree = self.simulation_tree()
        sim_tree.seed_node.label = "sampled_ancestor"
        with self.assertRaisesRegex(ValueError, "sampled descendants"):
            compare_trees.compare_trees(sim_tree, self.load_summary())

    def test_notebook_entry_point_accepts_explicit_summary(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            compare_trees.compare_to_sdevo(self.simulation_tree(), self.summary)
        self.assertIn("SDevo: 4 tips", output.getvalue())
        self.assertIn("RF distance: 0", output.getvalue())


if __name__ == "__main__":
    unittest.main()
