import copy
import csv
from io import StringIO
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

from Bio import Phylo
import matplotlib.pyplot as plt
from plot_tree_comparison import align_tip_order, load_trees, main, plot_comparison


class TreeComparisonPlotTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.ancestry = self.directory / "ancestry.tsv"
        with self.ancestry.open("w", newline="") as file:
            writer = csv.writer(file, delimiter="\t")
            writer.writerow(("id", "parent_id", "birth_date", "death_date", "states"))
            writer.writerows([
                ("000", "", 0, 1, "edge"), ("001", "000", 1, 2, "edge"),
                ("002", "001", 2, 4, "center"), ("003", "001", 2, 8, "edge"),
                ("004", "002", 4, 8, "center"), ("005", "002", 4, 8, "edge"),
            ])
        self.summary = self.directory / "summary.tree"
        self.summary.write_text("""#NEXUS
Begin taxa;
  Dimensions ntax=3;
  Taxlabels edge_003_8 center_004_8 edge_005_8;
End;
Begin trees;
  Translate 1 edge_003_8, 2 center_004_8, 3 edge_005_8;
  Tree TREE1 = [&R] ((3:5,2:5)[&posterior=0.98,height_95%_HPD={4,6}]:3,1:8):0;
End;
""")

    def test_translated_summary_matches_ids_and_preserves_actual_distances(self):
        actual, inferred, states = load_trees(self.ancestry, self.summary)
        self.assertEqual([tip.name for tip in actual.get_terminals()], ["003", "004", "005"])
        self.assertEqual([tip.name for tip in inferred.get_terminals()], ["003", "004", "005"])
        self.assertEqual(states, {"003": "edge", "004": "center", "005": "edge"})
        self.assertEqual(actual.distance("003", "004"), 12)
        self.assertEqual(actual.distance("004", "005"), 8)
        self.assertEqual(inferred.distance("003", "004"), 16)
        self.assertEqual(max(actual.depths().values()), 6)
        self.assertTrue(all(len(clade.clades) != 1 for clade in actual.find_clades()))

    def test_rotations_preserve_conflicting_topology_and_branch_lengths(self):
        tree = Phylo.read(StringIO("((D:1,B:2):3,(C:4,A:5):6):0;"), "newick")
        original = copy.deepcopy(tree)
        align_tip_order(tree, ["A", "B", "C", "D"])
        clades = lambda value: {frozenset(tip.name for tip in clade.get_terminals())
                                for clade in value.find_clades()}
        self.assertEqual(clades(tree), clades(original))
        for first in "ABCD":
            for second in "ABCD":
                self.assertEqual(tree.distance(first, second), original.distance(first, second))

    def test_axes_share_time_scale_sampling_position_and_label_colors(self):
        actual, inferred, states = load_trees(self.ancestry, self.summary)
        fig, axes = plot_comparison(actual, inferred, states, model="sdevo")
        self.addCleanup(plt.close, fig)
        fig.canvas.draw()
        heights = [max(tree.depths().values()) for tree in (actual, inferred)]
        sampling_positions = []
        widths = []
        for ax, height in zip(axes, heights):
            left, right = ax.get_xlim()
            widths.append(right - left)
            sampling_positions.append((height - left) / (right - left))
        self.assertAlmostEqual(*widths)
        self.assertAlmostEqual(*sampling_positions)
        self.assertEqual([tick.get_text() for tick in axes[0].get_xticklabels()],
                         [tick.get_text() for tick in axes[1].get_xticklabels()])
        for name in states:
            colors = [next(text.get_color() for text in ax.texts if text.get_text().strip() == name)
                      for ax in axes]
            self.assertEqual(*colors)

    def test_cli_writes_png_and_svg(self):
        output = self.directory / "plots"
        main(["--ancestry-log", str(self.ancestry), "--summary-tree", str(self.summary),
              "--model", "strict_clock", "--output-dir", str(output)])
        self.assertTrue((output / "tree_comparison.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertIn("BEAST tree", (output / "tree_comparison.svg").read_text())

    def test_rejects_mismatched_cells_and_noncontemporaneous_tips(self):
        original = self.summary.read_text()
        for content, message in (
            (original.replace("edge_003_8", "edge_999_8"), "does not match a sampled survivor"),
            (original.replace("edge_003_8", "center_003_8"), "does not match a sampled survivor"),
            (original.replace("edge_003_8", "edge_003_9"), "does not match a sampled survivor"),
            (original.replace("1:8", "1:7"), "share one sampling time"),
        ):
            with self.subTest(message=message):
                self.summary.write_text(content)
                with self.assertRaisesRegex(ValueError, message):
                    load_trees(self.ancestry, self.summary)


if __name__ == "__main__":
    unittest.main()
