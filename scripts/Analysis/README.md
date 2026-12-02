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

## Tracing one species: `findConnectedMolecules.py`

Answers "how does this species form, and what does it go on to form?" for any
species in a built network. It is a command-line tool, so nothing in the file
needs editing:

```bash
cd scripts/Analysis
# acetic acid, two reaction steps in each direction
pixi run python findConnectedMolecules.py /path/to/reaction_network_combined.graphml \
    --smiles "CC(=O)O" --depth 2
```

Pick the target with `--smiles` (any valid SMILES for the species; it does not
have to be written the way the graph stores it), `--formula C5H6O3` (every
isomer, one folder each) or `--top 3 --metric betweenness_centrality` (the
highest-ranked species). `--help` lists the rest.

The results are plain text, written to `connected_molecules/<species label>/`
(change with `--outdir`):

| File | Contents |
|---|---|
| `report.md` | Readable summary: one line per reaction, grouped by how many steps it is from the target |
| `pathway_edges.csv` | One row per reaction: reactant, product, generations, Ea (kcal/mol), optimal or alternative route |
| `routes.csv` | Every complete route from a starting molecule to the target, ranked by its highest barrier |
| `species.csv` | One row per species involved, with its role (target, precursor, product, starting molecule) |

A line of `report.md` looks like:

```
- `CCCC(C)=O` (C5H10O, gen 2) -> `CC(=O)O` (C2H4O2, gen 3) | Ea 20.0 kcal/mol | alternative
```

Reaction energies (ΔE) are stored in the graph but deliberately left out of
these files: they are not at the same level of theory as the barriers.

`report.md` opens with the complete routes, easiest first; the bracket is Ea for
each step in order:

```
1. highest Ea 12.0 kcal/mol, 3 step(s), all optimal: `CCCCC -> C[CH]CCC -> CCCC(C)O[O] -> CCCC(C)=O` [8.1 | 2.0 | 12.0]
2. highest Ea 25.0 kcal/mol, 2 step(s): `CCCCC -> C[CH]CCC -> CCCC(C)=O` [8.1 | 25.0]
```

Options worth knowing:

- `--direction forming` shows only the reactions leading to the target (and the
  complete routes); `--direction consuming` shows only the reactions coming
  from it. The default shows both.
- `--formula C5H6O3` treats each isomer as its own target and writes a separate
  folder for each (`C5H6O3/`, `C5H6O3_2/`, ...).
- `--max-route-steps N` sets the longest route listed (default 4 reactions).

- `--compare other.graphml` marks each reaction that also occurs in a second
  network — for example the Cl network against the OH network.
- `--draw` adds a left-to-right drawing (`pathway.png`, `pathway.pdf`) with
  the structures at the nodes and Ea on the arrows; solid arrows are optimal
  routes, dashed are alternatives. This needs the Graphviz `dot` program
  (`pixi global install graphviz`). Without it the tool still writes
  `pathway.dot` and all the text files.
- For depth 2 or more, every generation-1 species found upstream is also shown
  with its reaction from the starting molecule, so each route is drawn from its
  origin.

## The other scripts

These are Paras's single-purpose analysis scripts. Each is run directly, and
each still has its input paths set as constants near the top of the file —
edit those before running.

| Script | Purpose |
|---|---|
| `find_unique_species.py` | Species unique to one network vs. shared across several; functional-group breakdown with formation-pathway statistics |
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
- `Graph_analysis_Viz.py` is over 2,000 lines and mixes several concerns.
- `GraphVizualize.py` needs the Graphviz `dot` binary on `PATH`, which
  `pyproject.toml` does not currently install — it declares the `graphviz`
  PyPI package, which is only the Python binding. Install Graphviz separately
  (e.g. `pixi global install graphviz`) before running that script; the other
  scripts here do not need it.
