# Network Builder

Assembles the reaction network graph from finished GSM generations.

This is the step that turns a pile of per-generation product files into the
reaction network the rest of the project analyzes. It runs after
`scripts/Pick_GSM_products/` has selected the favored products for each
generation, and before anything in `scripts/Analysis/`.

## What it actually does

The builder does **not** parse GSM output, `.xyz` files or string files — that
happens upstream in `scripts/Pick_GSM_products/`. It starts from pickled
product `Molecule` objects and:

1. **Loads** `parent.pickle` and `iteration{N}_products.pickle` for each
   starting molecule, applying the activation-energy and mass filters
   (`load_molecules_from_pickle`).
2. **Deduplicates species by SMILES.** The same molecule formed by different
   routes, in different generations, or from different starting molecules
   becomes one node.
3. **Chooses each species' parent** by lowest activation barrier
   (`find_optimal_parent`). That edge is the species' primary formation
   pathway; alternate parents become additional edges.
4. **Assigns a generation number** to each species — the iteration it was first
   reached in.
5. **Builds a `networkx.DiGraph`** (`makeNetworkxGraph`), where nodes are
   unique species carrying `smile`, `molFormula`, `iteration`, `Ea`, `deltaE`
   and `source_name`, and edges are reactions.
6. **Writes** the graph as `.graphml` and `.gexf` (for Gephi), exports
   per-generation pickles, and reports species counts by carbon number.

Because all starting molecules are built into one combined graph before being
carved back into per-molecule subgraphs, species shared between molecules stay
consistent across the whole network.

## Files

| File | Role |
|---|---|
| `GraphMain.py` | Entry point. Reads config, drives the build, writes the log and summary CSVs. |
| `GraphFormation.py` | The build itself — loading, deduplication, parent selection, graph construction, subgraph extraction. |
| `ExportGraphasPickle.py` | Exports the built graph back to per-generation pickles, one `EnhancedMolecule` per formation event. |
| `compare_graphs.py` | Checks that two built graphs describe the same network (see below). |

## Configuring a run

Everything a run needs lives in `config.toml`'s `[network_builder]` table at
the repo root (copy `config.example.toml` and edit). No Python editing:

```toml
[network_builder]
output_dir = "CCSD(t)/OH-graph"   # relative to workspace_root
run_label  = "1"                  # suffix on output directories
ea_cutoff   = 30                  # kcal/mol; comment out to disable
mass_cutoff = 0                   # Da; comment out to disable
max_iterations = 3

[[network_builder.molecule]]
name         = "n-Pentane"
products_dir = "n-Pentane/OH_products"   # relative to workspace_root
```

Each `products_dir` must hold `parent.pickle` plus one products pickle per
generation, in either of two layouts:

```
products_dir/                         products_dir/
├── parent.pickle                     ├── parent.pickle
├── iteration1_products.pickle        ├── Iteration-1/AllProducts.pickle
├── iteration2_products.pickle   or   ├── Iteration-2/AllProducts.pickle
└── iteration3_products.pickle        └── Iteration-3/AllProducts.pickle
```

The right-hand layout is what the product-picking scripts write, so their
output directory can be used as `products_dir` directly.
Add one `[[network_builder.molecule]]` block per starting molecule; a
single-molecule network needs just one.

`run_label` is the suffix on every output directory, so bumping it keeps
successive runs side by side instead of overwriting.

## Running

```bash
cd scripts/Network_Builder
pixi run python GraphMain.py
```

Progress goes to `<output_dir>/logs/pathway_creation_<run_label>.log`; the
summary is printed to the terminal.

## Outputs

Everything lands under `<workspace_root>/<output_dir>/Results/`:

| Path | Contents |
|---|---|
| `combined_<label>/` | The full network across all starting molecules, as `.graphml` and `.gexf` |
| `<molecule>_extracted_<label>/` | That molecule's subgraph carved out of the combined network |
| `<molecule>_iteration_pickles/` | Per-generation pickles, one entry per formation event |
| `node_carbon_statistics_<label>.csv` | Species counts by carbon number |
| `molecules_by_carbon_<label>.csv` | Every species with its formula and generation |

The CSVs carry a header noting which cutoffs were applied, since the
statistics describe the *filtered* graph.

## Checking a rebuilt network against a reference

```bash
pixi run python compare_graphs.py rebuilt.graphml reference.graphml
```

Two builds of the same data are never byte-identical — each file records its
creation time and species can be added in a different order — so
`compare_graphs.py` compares content instead: the same species (matched by
chemical identity), the same generation and lowest-barrier parent for each, and
the same reactions with the same Ea and ΔE. It prints any differences and exits
non-zero if the networks differ.

## Next step

`scripts/Analysis/` consumes these graphs. Nothing here imports from there —
the dependency runs one way, so the builder can run without matplotlib or any
of the analysis machinery. See `scripts/Analysis/README.md`.
