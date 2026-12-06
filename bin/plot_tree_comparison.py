#!/usr/bin/env python

"""Plot sampled simulation ancestry beside a TreeAnnotator NEXUS summary."""

import argparse
from collections.abc import Callable
from collections import Counter
import math
from pathlib import Path
from typing import cast

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from Bio.Phylo.BaseTree import Tree
from Bio.Phylo._io import read as read_tree
from Bio.Phylo._utils import draw as draw_tree

from reconstruct_sim_tree import build_dendropy_tree, read_sim_log, to_biopython_tree


STATE_COLORS = {"edge": "#E69F00", "center": "#0072B2"}
MODEL_NAMES = {"sdevo": "SDevo", "strict_clock": "Strict clock"}


def remove_unary_nodes(tree: Tree) -> None:
    """Keep branching ancestors, summing lengths along single-child paths."""
    for clade in tree.find_clades(order="postorder"):
        children = []
        for child in clade.clades:
            while len(child.clades) == 1:
                descendant = child.clades[0]
                descendant.branch_length = (descendant.branch_length or 0) + (child.branch_length or 0)
                child = descendant
            children.append(child)
        clade.clades = children
    while len(tree.root.clades) == 1:
        tree.root = tree.root.clades[0]
    # Both trees start at the sampled MRCA; the founder's stem is not inferred.
    tree.root.branch_length = 0


def align_tip_order(tree: Tree, reference: list[str]) -> None:
    """Rotate children to reduce inversions relative to the actual tree.

    Binary splits use the orientation with the fewest inverted tip pairs.
    Multifurcations start in mean-rank order and improve via adjacent swaps.
    Only sibling order changes; clades and branch lengths are preserved.
    """
    rank = {name: index for index, name in enumerate(reference)}
    ranks = {}
    for clade in tree.find_clades(order="postorder"):
        if clade.is_terminal():
            ranks[clade] = [rank[clade.name]]
            continue
        clade.clades.sort(key=lambda child: sum(ranks[child]) / len(ranks[child]))
        changed = True
        while changed:
            changed = False
            for index in range(len(clade.clades) - 1):
                left, right = clade.clades[index:index + 2]
                inversions = sum(a > b for a in ranks[left] for b in ranks[right])
                if 2 * inversions > len(ranks[left]) * len(ranks[right]):
                    clade.clades[index:index + 2] = [right, left]
                    changed = True
        ranks[clade] = [value for child in clade.clades for value in ranks[child]]


def load_trees(ancestry_log: Path, summary_tree: Path) -> tuple[Tree, Tree, dict[str, str]]:
    """Reconstruct the actual tree and match translated BEAST taxa to cell IDs."""
    ancestry = read_sim_log(ancestry_log)
    actual = to_biopython_tree(build_dendropy_tree(ancestry))
    survivors = ancestry.loc[ancestry["death_date"].eq(ancestry["death_date"].max())]
    states = dict(zip(survivors["id"], survivors["states"]))
    taxa = {
        f"{row.states}_{row.id}_{row.death_date}": row.id
        for row in survivors.itertuples(index=False)
    }
    inferred = read_tree(summary_tree, "nexus")
    for tip in inferred.get_terminals():
        if tip.name in taxa:
            tip.name = taxa[tip.name]
        elif tip.name not in states:
            raise ValueError(f"BEAST taxon {tip.name!r} does not match a sampled survivor (state, ID, time).")

    labels = [tip.name for tip in inferred.get_terminals()]
    duplicates = sorted(name for name, count in Counter(labels).items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate BEAST cell IDs: {', '.join(duplicates)}.")
    if set(labels) != set(states):
        raise ValueError(
            f"Tree tips differ. Missing from BEAST: {sorted(set(states) - set(labels))}; "
            f"extra in BEAST: {sorted(set(labels) - set(states))}."
        )
    for name, tree in (("Actual", actual), ("BEAST", inferred)):
        for clade in tree.find_clades():
            length = clade.branch_length
            if clade is tree.root and length is None:
                continue
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError(f"{name} tree must have finite, nonnegative branch lengths.")
        remove_unary_nodes(tree)
        if max(tree.depths().values()) <= 0:
            raise ValueError(f"{name} tree must have a positive time span and at least two sampled tips.")
        depths = tree.depths()
        tip_depths = [depths[tip] for tip in tree.get_terminals()]
        if not math.isclose(min(tip_depths), max(tip_depths), rel_tol=1e-6, abs_tol=1e-7):
            raise ValueError(f"{name} tree tips must share one sampling time.")
    actual.ladderize()
    align_tip_order(inferred, [tip.name for tip in actual.get_terminals()])
    return actual, inferred, states


def plot_comparison(actual: Tree, inferred: Tree, states: dict[str, str], *, model: str = "BEAST"):
    """Draw two trees with an equal time scale and sampling aligned at zero."""
    n_tips = actual.count_terminals()
    fig, axes = plt.subplots(1, 2, figsize=(16, max(5, 0.25 * n_tips + 2)), sharey=True)
    heights = [max(tree.depths().values()) for tree in (actual, inferred)]
    span = max(heights)
    ticks = MaxNLocator(nbins=6, min_n_ticks=3).tick_values(0, span)
    ticks = [value for value in ticks if 0 <= value <= span]
    colors = {cell_id: STATE_COLORS[state] for cell_id, state in states.items()}
    model_name = MODEL_NAMES.get(model, model)
    with plt.rc_context({"font.size": 10, "lines.linewidth": 1.3}):
        for ax, tree, height, title in zip(
            axes, (actual, inferred), heights, ("Actual tree", f"BEAST tree — {model_name} (MCC)"),
        ):
            tree.root.color = "#344054"
            # Biopython's untyped str default incorrectly infers label_func as type[str].
            cast(Callable[..., None], draw_tree)(
                tree, axes=ax, do_show=False, show_confidence=False,
                label_func=lambda clade: clade.name if clade.is_terminal() else None,
                label_colors=colors,
            )
            tips = tree.get_terminals()
            depths = tree.depths()
            ax.scatter(
                [depths[tip] for tip in tips], range(1, len(tips) + 1),
                c=[colors[tip.name] for tip in tips], s=18, zorder=3,
            )
            # Bio.Phylo draws root-to-tip depths. Offset each view to put sampling
            # at zero without rescaling the measured or inferred branch lengths.
            ax.set_xlim(height - 1.04 * span, height + 0.20 * span)
            ax.set_xticks([height - value for value in ticks], [f"{value:g}" for value in ticks])
            ax.set_ylim(n_tips + 0.75, 0.25)
            ax.set_title(title, fontsize=13, pad=14)
            ax.set_xlabel("Time before sampling (ticks)", labelpad=10)
            ax.set_ylabel("")
            ax.set_yticks([])
            ax.grid(axis="x", color="#E4E7EC", linewidth=0.6)
            ax.set_axisbelow(True)
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
    fig.suptitle(f"Sampled ancestry comparison · {n_tips} cells", fontsize=16, y=0.985)
    handles = [
        Line2D([], [], marker="o", linestyle="", color=color, label=state)
        for state, color in STATE_COLORS.items() if state in states.values()
    ]
    fig.legend(handles=handles, title="Sampled cell state", loc="lower center", ncol=len(handles), frameon=False)
    fig.tight_layout(rect=(0.01, 0.08, 0.99, 0.95), w_pad=3)
    return fig, axes


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ancestry-log", type=Path, required=True, help="sampled ancestry TSV from SUBSAMPLE")
    parser.add_argument("--summary-tree", type=Path, required=True, help="TreeAnnotator NEXUS summary.tree")
    parser.add_argument("--model", default="BEAST", help="model name shown in the BEAST panel title")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        actual, inferred, states = load_trees(args.ancestry_log, args.summary_tree)
        fig, _ = plot_comparison(actual, inferred, states, model=args.model)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        try:
            for extension in ("png", "svg"):
                fig.savefig(args.output_dir / f"tree_comparison.{extension}", dpi=160, bbox_inches="tight")
        finally:
            plt.close(fig)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
