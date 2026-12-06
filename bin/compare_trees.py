#!/usr/bin/env python

"""Compare a BEAST summary tree with ancestry reconstructed from a simulation TSV."""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
import re

import dendropy
from dendropy.calculate import treecompare
from dendropy.utility.error import DataParseError
import numpy as np
from scipy.stats import spearmanr


# Default retained for existing notebook callers; the CLI always takes a file.
SDEVO_FILE = Path(__file__).resolve().parents[1] / "data" / "summary.tree"


@dataclass
class TreeComparison:
    metrics: dict[str, int | float]
    only_inferred: set[frozenset[str]]
    only_sim: set[frozenset[str]]


def load_beast_tree(path: str | Path, tns: dendropy.TaxonNamespace) -> dendropy.Tree:
    """Read exactly one NEXUS tree, removing comments and state/generation labels."""
    text = Path(path).read_text()
    text = re.sub(r"\[[^\]]*\]", "", text)
    try:
        trees = dendropy.TreeList.get(
            data=text, schema="nexus", rooting="force-rooted",
            taxon_namespace=tns, preserve_underscores=True,
        )
    except DataParseError as error:
        raise ValueError(f"Cannot read BEAST tree {path}: {error}") from error
    if len(trees) != 1:
        raise ValueError(
            f"Expected exactly one summary tree in {path}; found {len(trees)}. "
            "Use TreeAnnotator to summarize posterior .trees files first."
        )
    tree = trees[0]
    labels = set()
    for leaf in tree.leaf_node_iter():
        label = leaf.taxon.label if leaf.taxon is not None else None
        if label is None or not label.strip():
            raise ValueError("BEAST tree: a tip has no label.")
        match = re.fullmatch(r"(?:center|edge)_(\d+)_\d+", label)
        if match:
            label = match.group(1)
        if label in labels:
            raise ValueError(f"BEAST tree has duplicate cell ID {label} after normalizing tip labels.")
        labels.add(label)
        leaf.taxon = tns.require_taxon(label=label)
    return tree


def load_sdevo_tree(tns: dendropy.TaxonNamespace) -> dendropy.Tree:
    """Load the default summary tree for existing notebook callers."""
    return load_beast_tree(SDEVO_FILE, tns)


def keep_tips_and_branch_points(tree: dendropy.Tree, name: str) -> None:
    """Validate branch lengths and remove ancestors with only one child."""
    root = tree.seed_node
    if root is None:
        raise ValueError(f"{name}: tree has no root node.")

    for node in tree.preorder_node_iter():
        if node is not root:
            length = node.edge_length
            if length is None or not np.isfinite(length) or length < 0:
                raise ValueError(f"{name}: branch lengths must be finite and nonnegative.")
        if not node.is_leaf() and node.taxon is not None:
            raise ValueError(
                f"{name}: internal node {node.taxon.label} is a sampled cell "
                "with sampled descendants; it cannot be treated as a tip."
            )

    tree.suppress_unifurcations()
    root = tree.seed_node
    if root is None:
        raise ValueError(f"{name}: tree has no root node.")

    while len(root.child_nodes()) == 1:
        root = root.child_nodes()[0]
        root.parent_node = None

    tree.seed_node = root
    root.edge_length = None
    tree.encode_bipartitions()


def tip_labels(tree: dendropy.Tree) -> set[str]:
    return {leaf.taxon.label for leaf in tree.leaf_node_iter()}


def scaled_pairwise_distances(tree: dendropy.Tree, labels: list[str]) -> np.ndarray:
    """Sum branch lengths between each tip pair and divide by the maximum."""
    pdm = tree.phylogenetic_distance_matrix()
    taxa = {t.label: t for t in tree.taxon_namespace}
    values = np.array([
        pdm.distance(taxa[labels[i]], taxa[labels[j]])
        for i in range(len(labels))
        for j in range(i + 1, len(labels))
    ])
    if not np.isfinite(values).all() or values.max() <= 0:
        raise ValueError("Pairwise tip distances must be finite with a positive maximum.")
    return values / values.max()


def clade_sets(tree: dendropy.Tree) -> set[frozenset[str]]:
    """Return descendant tip labels for every internal clade except the root."""
    n_tips = len(tree.leaf_nodes())
    clades = set()
    for node in tree.preorder_node_iter():
        if node.is_leaf() or node is tree.seed_node:
            continue
        tips = frozenset(leaf.taxon.label for leaf in node.leaf_iter())
        if 1 < len(tips) < n_tips:
            clades.add(tips)
    return clades


def compare_trees(sim_tree_in: dendropy.Tree, inferred_tree_in: dendropy.Tree) -> TreeComparison:
    """Compare rooted topology and scaled pairwise distances without changing inputs."""
    tns = dendropy.TaxonNamespace()
    prepared = []
    for original, name in ((sim_tree_in, "sim"), (inferred_tree_in, "inferred")):
        tree = original.clone(depth=2)
        tree.is_rooted = True
        if name == "sim":
            for node in tree.internal_nodes():
                if node.label is not None:
                    raise ValueError(
                        f"sim: internal node {node.label} is labeled as a sampled cell "
                        "with sampled descendants; it cannot be treated as a tip."
                    )
        labels = set()
        for leaf in tree.leaf_node_iter():
            label = leaf.label if leaf.label is not None else (leaf.taxon.label if leaf.taxon else None)
            if label is None or not str(label).strip():
                raise ValueError(f"{name}: a tip has no label.")
            label = str(label)
            if label in labels:
                raise ValueError(f"{name}: duplicate tip label {label}.")
            labels.add(label)
            leaf.taxon = tree.taxon_namespace.require_taxon(label=label)
            leaf.label = None
        tree.migrate_taxon_namespace(tns)
        keep_tips_and_branch_points(tree, name)
        prepared.append(tree)
    sim_tree, inferred_tree = prepared

    sim_tips, inferred_tips = tip_labels(sim_tree), tip_labels(inferred_tree)
    if sim_tips != inferred_tips:
        raise ValueError(
            f"Tip labels differ. Only in sim: {sorted(sim_tips - inferred_tips)}; "
            f"only in inferred: {sorted(inferred_tips - sim_tips)}"
        )
    n_tips = len(sim_tips)
    if n_tips < 3:
        raise ValueError("At least 3 matching tips are required for tree comparison.")

    sim_clades, inferred_clades = clade_sets(sim_tree), clade_sets(inferred_tree)
    only_inferred, only_sim = inferred_clades - sim_clades, sim_clades - inferred_clades
    rf = treecompare.symmetric_difference(sim_tree, inferred_tree)
    sorted_labels = sorted(sim_tips)
    sim_d = scaled_pairwise_distances(sim_tree, sorted_labels)
    inferred_d = scaled_pairwise_distances(inferred_tree, sorted_labels)
    # Rank correlation is undefined when either distance vector is constant.
    rho, p_value = (float("nan"), float("nan"))
    if np.ptp(sim_d) > 0 and np.ptp(inferred_d) > 0:
        rho, p_value = np.asarray(spearmanr(sim_d, inferred_d), dtype=float)
    metrics = {
        "tips_compared": n_tips,
        "sim_branching_ancestors": len(sim_tree.internal_nodes()),
        "inferred_branching_ancestors": len(inferred_tree.internal_nodes()),
        "rf_distance": rf,
        "normalized_rf_distance": rf / (2 * (n_tips - 2)),
        "clades_only_in_inferred": len(only_inferred),
        "clades_in_sim_missed_by_inferred": len(only_sim),
        "pairwise_distance_spearman_rho": float(rho),
        "pairwise_distance_spearman_p_value": float(p_value),
        "pairwise_distance_mean_absolute_error_scaled": float(np.mean(np.abs(sim_d - inferred_d))),
    }
    return TreeComparison(metrics, only_inferred, only_sim)


def _print_clades(only_inferred, only_sim, inferred_name: str) -> None:
    print(f"Clades only in {inferred_name}: {len(only_inferred)}")
    for clade in sorted(only_inferred, key=lambda c: (len(c), sorted(c))):
        print(f"  size {len(clade)}: {sorted(clade)}")
    print(f"Clades in sim missed by {inferred_name}: {len(only_sim)}")
    for clade in sorted(only_sim, key=lambda c: (len(c), sorted(c))):
        print(f"  size {len(clade)}: {sorted(clade)}")


def report_clade_differences(sim_tree, sdevo_tree) -> None:
    """Print differing clades for existing notebook callers."""
    sim_clades, inferred_clades = clade_sets(sim_tree), clade_sets(sdevo_tree)
    _print_clades(inferred_clades - sim_clades, sim_clades - inferred_clades, "SDevo")


def print_comparison(result: TreeComparison, inferred_name: str = "inferred") -> None:
    metrics = result.metrics
    for name, key in (("sim", "sim_branching_ancestors"), (inferred_name, "inferred_branching_ancestors")):
        print(f"{name}: {metrics['tips_compared']} tips, {metrics[key]} branching ancestors")
    print(f"Tips compared: {metrics['tips_compared']}")
    print(f"RF distance: {metrics['rf_distance']}  (normalized: {metrics['normalized_rf_distance']:.3f})")
    _print_clades(result.only_inferred, result.only_sim, inferred_name)
    print(f"Pairwise-distance Spearman rho: {metrics['pairwise_distance_spearman_rho']:.3f} "
          f"(p = {metrics['pairwise_distance_spearman_p_value']:.2g})")
    print("Pairwise-distance mean abs error (scaled): "
          f"{metrics['pairwise_distance_mean_absolute_error_scaled']:.3f}")


def compare_to_sdevo(sim_tree_in: dendropy.Tree, sdevo_file: str | Path | None = None) -> None:
    """Print a comparison using an explicit summary file or the notebook default."""
    path = SDEVO_FILE if sdevo_file is None else sdevo_file
    inferred_tree = load_beast_tree(path, dendropy.TaxonNamespace())
    print_comparison(compare_trees(sim_tree_in, inferred_tree), inferred_name="SDevo")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--beast-tree", type=Path, required=True, help="single NEXUS summary tree from TreeAnnotator")
    parser.add_argument("--ancestry-log", type=Path, required=True, help="TSV of sampled cells and all their ancestors")
    parser.add_argument("--branch-length", choices=("time", "mutation"), default="time",
                        help="simulation branch lengths: logged lifetime or one unit per generation (default: time)")
    parser.add_argument("-o", "--output", type=Path, default=Path("tree_comparison.tsv"), help="metrics TSV (default: tree_comparison.tsv)")
    args = parser.parse_args(argv)

    if __package__:
        from .reconstruct_sim_tree import read_sim_log, build_dendropy_tree
    else:
        from reconstruct_sim_tree import read_sim_log, build_dendropy_tree

    try:
        if args.output.resolve() in {args.beast_tree.resolve(), args.ancestry_log.resolve()}:
            raise ValueError("Output must be a different file from both inputs.")
        inferred_tree = load_beast_tree(args.beast_tree, dendropy.TaxonNamespace())
        sim_tree = build_dendropy_tree(read_sim_log(args.ancestry_log), branch_length=args.branch_length)
        result = compare_trees(sim_tree, inferred_tree)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("metric", "value"))
            writer.writerow(("simulation_branch_length", args.branch_length))
            writer.writerows(result.metrics.items())
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print_comparison(result)


if __name__ == "__main__":
    main()

