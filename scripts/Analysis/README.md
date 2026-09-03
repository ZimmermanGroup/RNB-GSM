# Analysis

Analyses of a reaction network that has already been built.

Everything here consumes graphs written by `scripts/Network_Builder/` — most
scripts read a `.graphml` file, a couple read the per-generation pickles. The
dependency runs one way: nothing in this folder is imported by the builder.

## Start here

```bash
cd scripts/Analysis
pixi run python analyze_built_graphs.py
```

`analyze_built_graphs.py` reads the `Results/` tree named by `config.toml`'s
`[network_builder]` table and produces the standard artifact set for every
graph the run built: Laplacian matrices, centrality visualizations,
cross-metric analysis, degree and betweenness bar charts, cross-molecule
comparison charts, and the persistence analyses. It re-reads the `.graphml`
rather than rebuilding, so you can re-run it with different settings, on an
older `run_label`, without touching the builder.

## What the metrics mean

The network is **directed**: an edge runs from a reactant to a product, so
direction carries chemistry.

| Metric | Definition | Reading |
|---|---|---|
| **In-degree** | Incoming edges — reactions that *produce* this species | How many distinct pathways lead here. High = a common product or converged intermediate |
| **Out-degree** | Outgoing edges — reactions where this species is a *reactant* | How many products it forms. High = reactive, a branching point |
| **Degree centrality** | Normalized total connections, `(in + out) / (nodes − 1)` | Overall connectivity; high = a hub species |
| **Betweenness centrality** | Fraction of shortest paths passing through the node | Bottleneck species that pathways must route through |

**Persistence** asks which species stay important across *different* networks —
comparing, say, n-pentane against isopentane. A species' persistence score is
`frequency × (1 + 1/avg_rank)`, where frequency is the fraction of networks it
appears in and `avg_rank` its mean position, so it rewards species that are
both frequently present and highly ranked. Rank stability is
`1 / (1 + rank_variance)`.

**Node statistics** (produced by the builder, not here) bin species by carbon
count. They describe the *filtered* graph — the CSVs carry a header recording
which Ea and mass cutoffs were applied.

## The other scripts

These are Paras's single-purpose analysis scripts. Each is run directly, and
each still has its input paths set as constants near the top of the file —
edit those before running.

| Script | Purpose |
|---|---|
| `find_unique_species.py` | Species unique to one network vs. shared across several; functional-group breakdown with formation-pathway statistics |
| `findConnectedMolecules.py` | Connectivity between species across networks; `rnets`-based network rendering |
| `find_by_empirical_formula.py` | Locate species in a graph by empirical formula |
| `centrality_connections_bar.py` | Standalone centrality bar charts across several graphs, independent of `analyze_built_graphs.py` |
| `GraphVizualize.py` | Renders the network with RDKit molecule images at each node, from the builder's exported pickles (config-driven) |

### On functional-group counts

A single molecule can carry several functional groups — `CC(=O)C(O)C(=O)O` is
counted under carbonyl, hydroxyl *and* carboxylic. The per-group counts
therefore overlap, and their sum can exceed the total number of non-radical
species. They are not a partition; read each as "how many species contain this
group", not as a share of a whole.

## Supporting modules

| Module | Role |
|---|---|
| `GraphAnalysis.py` | Laplacian, centrality visualizations, cross-metric and persistence analyses |
| `Graph_analysis_Viz.py` | The bar charts, comparison charts and molecule grids |
| `molecule_renderer.py` | Shared RDKit molecule-image rendering used by the charts |
| `Visualizer.py` | The `Products` class behind `GraphVizualize.py` |

## Known rough edges

- The single-purpose scripts above still contain absolute paths from the
  original author's machine. They need editing before they will run anywhere
  else; converting them to `config.toml` the way the builder was converted is
  outstanding work.
- `findConnectedMolecules.py` and `Graph_analysis_Viz.py` are both over 2,000
  lines and mix several concerns.
- `GraphVizualize.py` needs the Graphviz `dot` binary on `PATH`, which
  `pyproject.toml` does not currently install — it declares the `graphviz`
  PyPI package, which is only the Python binding. Install Graphviz separately
  (e.g. `pixi global install graphviz`) before running that script; the other
  scripts here do not need it.
