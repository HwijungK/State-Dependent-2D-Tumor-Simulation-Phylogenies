## Run

Use Nextflow 26.10 or later and an active Python environment with the packages
in `requirements.txt`. All executable Python scripts live in `bin/`, use
`#!/usr/bin/env python`, and are found through Nextflow's automatic `bin/` support.

```bash
python -m pip install -r requirements.txt
nextflow run main.nf
```

Put BEAST and TreeAnnotator on `PATH`, or pass `--beast /path/to/beast` and
`--treeannotator /path/to/treeannotator`. The supplied XML uses the
BEAST 2.6 API. The full workflow was tested with BEAST 2.6.7, BDMM-Prime 0.0.30,
SDevo 0.0.2, SA 2.0.2, and BEASTLabs 1.9.7. See
[BEAST's package instructions](https://www.beast2.org/managing-packages/) for package management.

The default configurations come from `assets/eden_runs.json`. Each JSON object
runs independently and supplies the simulation parameters, including its relative
`log_file` name. The update-log filename follows `sim.py`'s naming convention,
or the explicit `update_log_file` setting if provided. Extinct simulations restart;
only the successful attempt's logs are retained.

```bash
nextflow run main.nf --runs path/to/runs.json --n 100 --seed 42 --outdir results
nextflow run main.nf -resume
```

`-resume` reuses completed Nextflow tasks; it does not continue an interrupted
MCMC chain. A BEAST task that must execute again starts a fresh chain.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `--runs` | `assets/eden_runs.json` in the project | Simulation configurations |
| `--outdir` | `results/` in the launch directory | Published results |
| `--n` | `100` | Absolute number of final survivors to sample |
| `--seed` | `42` | Subsampling seed; `null` disables the fixed seed |
| `--sdevo_template` | `assets/SDEVO_template.xml` in the project | SDevo model template |
| `--strict_clock_template` | `assets/Strict_Clock_template.xml` in the project | Strict-clock model template |
| `--chain_length` | `100000` | MCMC steps per model |
| `--log_every` | `1000` | MCMC logging interval |
| `--beast` | `beast` | BEAST executable |
| `--treeannotator` | `treeannotator` | TreeAnnotator executable |
| `--comparison_branch_length` | `time` | Simulation branch lengths for tree comparison: `time` or `mutation` (one unit per generation) |
| `--beast_seed` | `42` | Base MCMC seed; the run index is added |
| `--burnin` | `0.1` | Fraction discarded before birth-probability calculations and tree summarization; use increments of `0.01` |

## Data flow

```mermaid
flowchart TD
    R[Run configuration] --> SIM[SIMULATE]
    SIM --> L[Full simulation TSV]
    SIM --> U[Update TSV]
    L --> LM[LINEAGE_MEAN_BIRTHRATE]
    LM --> RATE[Survivor lineage mean birthrate TSV]
    U --> GT[GROUND_TRUTH_BIRTHRATE]
    GT --> TRUTH[Ground-truth division frequencies TSV]
    L --> SUB[SUBSAMPLE]
    N[N and optional seed] --> SUB
    SUB --> A[Sampled ancestry TSV]
    SUB --> E[Sampled final survivors TSV]
    E --> FA[LOG_TO_FASTA]
    FA --> F[Sampled FASTA]
    F --> XML[CREATE_BEAST_XML]
    L --> XML
    TEMPLATE[SDevo and strict-clock templates] --> XML
    XML --> SX[SDevo XML]
    XML --> CX[Strict-clock XML]
    SX --> BEAST[RUN_BEAST: separate task per XML]
    CX --> BEAST
    BEAST --> LOG[Posterior logs and tree samples per model]
    LOG --> PRED[CALCULATE_PREDICTED_BIRTHRATE]
    PRED --> PROBS[Per-sample birth probabilities and mean summaries per model]
    LOG --> TA[SUMMARIZE_BEAST_TREES]
    TA --> MCC[Maximum clade credibility tree per model]
    MCC --> COMP[COMPARE_TREES]
    A --> COMP
    COMP --> METRICS[Tree comparison metrics and differing clades per model]
    MCC --> TC[PLOT_TREE_COMPARISON]
    A --> TC
    TC --> TP[Actual and BEAST tree comparison PNG/SVG per model]
    RATE --> VIS[VISUALIZE]
    A --> VIS
    L --> VIS
    VIS --> P[World plots and sampled ancestry tree]
```

All channels retain the numeric run index. Joins match on that index, so parallel
runs cannot pair one simulation's FASTA or rates with another simulation's log.
Tree comparison uses `combine(..., by: 0)` to pair both model summaries with the
same run's sampled ancestry, retaining the model name in each task and output.

## Results

Each JSON entry publishes to its own `results/run_<index>/` directory:

```text
simulation/       configured lifetime and update TSV files
rates/            survivor_lineage_mean_birthrate.tsv
                  ground_truth_birthrate.tsv
rates/sdevo/      predicted_birthrates.tsv, predicted_birthrate_summary.tsv
rates/strict_clock/ corresponding predicted-birthrate TSV files
subsample/        subsampled.tsv
                  subsampled_survivors.tsv
                  subsampled.fasta
visualizations/   world_states.png
                  world_lineage_mean_birthrate.png
                  sampled_tree.png, sampled_tree.svg, sampled_tree.nwk
visualizations/sdevo/ tree_comparison.png, tree_comparison.svg
visualizations/strict_clock/ tree_comparison.png, tree_comparison.svg
xml/              sdevo.xml, strict_clock.xml
beast/sdevo/      sdevo.log, sdevo.trees, sdevo.typed.trees,
                  sdevo.typed.node.trees, the MCMC state file,
                  summary.tree, treeannotator.log
beast/strict_clock/ corresponding strict_clock.* files,
                  summary.tree, treeannotator.log
comparison/sdevo/ tree_comparison.tsv, tree_comparison.txt
comparison/strict_clock/ corresponding tree comparison files
```

`subsampled.tsv` contains the N selected survivors and all their ancestors;
`subsampled_survivors.tsv` contains exactly those N survivors. Only the latter
is converted to FASTA, so extinct ancestors are not treated as sampled taxa.
Tree visualizations use the sampled ancestry; world plots use all final survivors.

`CALCULATE_PREDICTED_BIRTHRATE` consumes each completed BEAST posterior log,
retaining its run index and model. `predicted_birthrates.tsv` retains the posterior
columns and adds `birth_probability_center`, `birth_probability_edge`, and
`center_minus_edge`. `predicted_birthrate_summary.tsv` is a headerless two-column
metric/value TSV containing the two state means and mean center-minus-edge difference.
By default, the first 10% of posterior rows are discarded before either output
is calculated; use `--burnin 0` to retain every row. The conversion preserves the script's
assumptions of constant rates with no state changes within a tick and one model-time
unit per simulation tick.

`SUMMARIZE_BEAST_TREES` consumes each model's ordinary `.trees` file and runs
TreeAnnotator to select a maximum clade credibility tree with common ancestor
node heights (`-heights ca`). The default `--burnin 0.1` becomes TreeAnnotator's
`-burnin 10`; TreeAnnotator requires a whole-number percentage, so the fraction
must be between `0` and `0.99` in increments of `0.01`. Each model publishes one
NEXUS `summary.tree` and its `treeannotator.log`.

`COMPARE_TREES` takes each summary and its run's `subsample/subsampled.tsv`, then
calls `bin/compare_trees.py` to reconstruct the simulation tree and compare it
with the inferred tree. `tree_comparison.tsv` has `metric` and `value` columns,
recording the simulation branch-length mode, tip and branching-ancestor counts,
RF distance and its normalization, differing-clade counts, pairwise-distance
Spearman correlation and p-value, and scaled mean absolute error.
`tree_comparison.txt` contains the readable report and the cell IDs in every
differing clade. CLI reports call the BEAST tree "inferred" for either model.

`PLOT_TREE_COMPARISON` calls `bin/plot_tree_comparison.py` for each model's
`summary.tree` and the same run's sampled ancestry TSV. It uses Biopython
`Phylo.draw` with Matplotlib to save an actual-tree/BEAST-tree figure as PNG and
SVG under `visualizations/<model>/`. Both panels use matching cell IDs, cell-state
colors, spacing, and a shared time scale, with sampling aligned at zero. The
actual tree is ladderized; inferred branches are rotated to reduce tip-order
differences while preserving the inferred topology and branch lengths. Single-child
ancestry paths are collapsed with their lengths summed, and both trees begin at
the sampled cells' most recent common ancestor, excluding the founder's stem.
The time axis uses logged simulation ticks and assumes one BEAST time unit per
tick, as calibrated by the workflow. The plot always uses time, independently
of `--comparison_branch_length`, and rejects mismatched taxa or sampling times.
Conflicting topologies can still have different tip orders.

The CLIs can also run independently:

```bash
python bin/compare_trees.py \
    --beast-tree results/run_0/beast/sdevo/summary.tree \
    --ancestry-log results/run_0/subsample/subsampled.tsv \
    --branch-length time --output tree_comparison.tsv > tree_comparison.txt

python bin/plot_tree_comparison.py \
    --summary-tree results/run_0/beast/sdevo/summary.tree \
    --ancestry-log results/run_0/subsample/subsampled.tsv \
    --model sdevo --output-dir results/run_0/visualizations/sdevo
```