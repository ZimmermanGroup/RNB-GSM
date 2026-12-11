# RNB-GSM

**Reaction Network Builder via Growing String Method**

RNB-GSM automatically explores atmospheric oxidation reaction networks for
volatile organic compounds (VOCs). Starting from a single parent molecule, it
enumerates likely reactive sites, drives single-ended Growing String Method
(SE-GSM) transition-state searches for each candidate reaction, selects the
kinetically favored products, and iterates outward to build a multi-generation
reaction network that can be analyzed and visualized as a graph.

> **Note on naming:** The outward-facing project name is **RNB-GSM**. The
> Python package is still imported as `atmospheric_reactions` (its original
> placeholder name), and `pyproject.toml` currently declares
> `name = "Atmospheric-Reactions"`. Renaming the package is out of scope for
> now; use `import atmospheric_reactions` in code.

---

## Two ways to use this repository

| You want to... | You need | Environment |
|---|---|---|
| **Explore the published reaction networks**: look at the data in `Reaction Networks/`, reproduce the analysis, or run your own | [pixi](https://pixi.sh) on Linux or an Apple-silicon Mac. No cluster, no Q-Chem | the default environment: `pixi run ...` |
| **Run the GSM workflow on your own molecule** | pixi on a Linux cluster with [SLURM](https://slurm.schedmd.com/) and [Q-Chem](https://www.q-chem.com/) (developed with Q-Chem 6.2) | the `gsm` environment: `pixi run -e gsm ...` |

The default environment is deliberately small. The `gsm` environment adds what
the workflow needs on top of it: `ase`, `tblite`, `stk`, Open Babel, CREST, and
the toolchain that builds the C++ `gsm` program.

---

## Installation

1. **Install pixi** (if you don't already have it):

   ```bash
   curl -fsSL https://pixi.sh/install.sh | bash
   ```

   See the [pixi installation docs](https://pixi.sh/latest/#installation) for
   other methods.

2. **Clone the repository:**

   ```bash
   git clone https://github.com/ZimmermanGroup/RNB-GSM.git
   cd RNB-GSM
   ```

3. **Install the environment.** This reads `pyproject.toml` / `pixi.lock`,
   creates the default (analysis) environment, and installs the
   `atmospheric_reactions` package in editable mode:

   ```bash
   pixi install
   ```

   That is all the first kind of user needs. Go to
   [Exploring the published networks](#exploring-the-published-networks).

4. **Only for the GSM workflow:** install the `gsm` environment and build the
   `gsm` program into it (about a minute; Linux only):

   ```bash
   pixi install -e gsm
   pixi run -e gsm build-gsm
   ```

   `build-gsm` compiles [molecularGSM](https://github.com/ZimmermanGroup/molecularGSM)
   at a pinned commit with its Q-Chem interface, using the compiler and MKL
   from the environment, so no HPC modules are needed. Run it again if pixi
   ever recreates the environment (for example after `pixi clean`). Then
   continue with
   [Running the GSM workflow](#running-the-gsm-workflow).

Not using pixi? `pip install -e .` gives the analysis dependencies and
`pip install -e ".[gsm]"` adds the workflow's Python packages; you then have
to provide `crest` and a Q-Chem-enabled `gsm` yourself.

---

## Exploring the published networks

`Reaction Networks/` holds the networks from the paper as `.graphml` files:
n-pentane, isopentane and the two combined, for Cl- and OH-initiated oxidation.
Each node is a species (SMILES) and each edge a reaction with its activation
energy.

Trace how one species forms and what it goes on to form:

```bash
cd scripts/Analysis
pixi run python findConnectedMolecules.py \
    "../../Reaction Networks/Cl- initiated/reaction_network_combined.graphml" \
    --smiles "CC(=O)O" --depth 2
```

This writes a readable `report.md` and CSV files to
`connected_molecules/C2H4O2_2/`.

Compare two networks species by species and reaction by reaction:

```bash
cd scripts/Network_Builder
pixi run python compare_graphs.py \
    "../../Reaction Networks/Cl- initiated/reaction_network_n-Pentane.graphml" \
    "../../Reaction Networks/OH initiated/reaction_network_n-Pentane.graphml"
```

[scripts/Analysis/README.md](scripts/Analysis/README.md) describes the
centrality and persistence analyses and every option of the tracing tool. The
files load directly with `networkx.read_graphml` if you would rather write your
own analysis.

---

## Repository layout

```
RNB-GSM/
├── src/atmospheric_reactions/   # Core Python package
│   ├── MoleculeClass.py         # Molecule wrapper (finds reactive/attack sites)
│   ├── Reaction_Class_CPP.py    # Reaction driver (sets up + runs GSM)
│   ├── parseGSMstring.py        # Parse GSM string files into products
│   ├── getEnergies.py           # Extract Ea / ΔE from GSM output
│   └── ...
├── scripts/
│   ├── Setup_SEGSM/             # Build the reaction tree + submit GSM jobs
│   ├── Pick_GSM_products/       # Parse GSM output, pick favored products
│   ├── Setup_SP_freq/           # Single-point / frequency job setup
│   ├── Form_OH_Products/        # OH branching ratios (SAPRC MechGen scraper)
│   ├── Network_Builder/         # Assemble the reaction-network graph
│   ├── Analysis/                # Analyze + visualize a built graph
│   └── templates/               # SLURM job array + Q-Chem / SSM templates
├── Reactants_Directory/         # Logs of molecules already processed
└── Reaction Networks/           # Built networks (.graphml): n-pentane and isopentane, Cl- and OH-initiated
```

---

## Running the GSM workflow

The typical workflow builds a reaction network one generation at a time. A new
user running an existing workflow would follow these steps.

> ℹ️ Several scripts import sibling modules by name (e.g.
> `updateEaFromCCSD`), so **run each script from inside its own directory.**

### 0. Configure your setup

Scripts under `scripts/` no longer hardcode paths or a target molecule — they
read a `config.toml` at the repo root instead.

1. Copy the template and fill it in:

   ```bash
   cp config.example.toml config.toml
   ```

   Set your parent VOC (`parent_smiles`, `parent_name`) and a
   `workspace_root` directory for the output tree (this replaces the old,
   gitignored `/codes` directory). `config.toml` itself is gitignored —
   it's per-user/per-project.

2. Make sure `gsm` is built (`pixi run -e gsm build-gsm`, from
   [Installation](#installation)). The setup scripts look for `gsm` in the
   environment, write its full path into each SLURM script, and stop with an
   explanation before submitting anything if it is missing. To use a `gsm` you
   built yourself, set `gsm_executable` in `config.toml`; it must be built with
   Q-Chem support.

3. Copy the bundled SLURM template and edit it for your cluster:

   ```bash
   cp scripts/templates/ssm/scratch/slurm.sbatch /path/to/your/slurm.sbatch
   ```

   Fill in the `# EDIT:`-flagged lines (account, partition, walltime, job
   name, etc.). Then set `config.toml`'s `slurm_template` to the path of
   your edited copy, and `qchem_env_setup_script` to your Q-Chem environment
   setup script — the setup scripts render your copy (substituting that
   script path in) into each reaction directory's `scratch/slurm.sbatch`,
   replacing the repo's bundled default.

Every step below assumes `config.toml` is filled in and `gsm` is built. Steps
1 to 3 use the `gsm` environment; steps 4 and 5 run in the default one.

> ⚠️ Setting up each reaction includes a GFN2-xTB pre-optimization (through
> `tblite`) and a CREST conformer search. Both are still part of the workflow,
> and both can crash on some species. If a setup job dies at that stage, check
> `job.err` in the reaction's directory before assuming the GSM step failed.

### 1. Set up the first generation of reactions

`scripts/Setup_SEGSM/Initial_setup.py` reads the parent VOC from
`config.toml`, enumerates its reactive sites, creates an
`<workspace_root>/<parent_name>/iteration_1/Attack_index_<N>/Rxn_<type>/`
directory tree, copies the SSM template into each, and submits a SLURM job
array to run GSM for every reaction type.

Run it on the cluster login node:

```bash
cd scripts/Setup_SEGSM
pixi run -e gsm python Initial_setup.py
```

Each submitted job runs `templates/job_array_ver1.py`, which builds a
`Molecule`, constructs the `Reaction` for the given attack index + reaction
type, and calls `reaction.perform()` (this is the step that invokes Q-Chem via
GSM). The reaction types are:

| Type    | Reaction                          |
|---------|-----------------------------------|
| 1       | Cl attack                         |
| 2       | O₂ addition                       |
| 31 / 31s| NO₂ abstraction (triplet/singlet) |
| 41      | H-abstraction                     |
| 42      | Unimolecular dissociation         |
| 43      | 1,5 H-shift isomerization         |

### 2. Pick the favored products

Once the GSM jobs finish, `scripts/Pick_GSM_products/pickeProducts_latest.py`
walks the reaction tree, parses each GSM string file, computes activation
energies (Ea) and reaction energies (ΔE) — optionally corrected with CCSD(T)
single-point and frequency calculations — selects the rate-determining product
for each pathway, and writes `product.pickle` / product images into each
reaction directory.

It defaults to the most recently created `iteration_N` directory under
`config.toml`'s `workspace_root`; edit the `base_path` at the bottom of the
script if you need to target an older generation. Then:

```bash
cd scripts/Pick_GSM_products
pixi run -e gsm python pickeProducts_latest.py
```

### 3. Iterate to the next generation

`scripts/Setup_SEGSM/Iteration_setup.py` auto-detects the next unused
`iteration_N` directory, reads the unique products from the previous
generation (`iteration_<N-1>/Products_CCSD(T)/UniqueProducts.pickle`), skips
molecules already processed (tracked in `Reactants_Directory/Reactant_*.txt`),
and sets up and submits the next round of GSM jobs — the same tree-building
logic as step 1.

Run:

```bash
cd scripts/Setup_SEGSM
pixi run -e gsm python Iteration_setup.py
```

Repeat steps 2–3 for as many generations as desired.

### 4. Build the reaction network

`scripts/Network_Builder/GraphMain.py` assembles the collected products into a
reaction-network graph: it loads each generation's product pickles,
deduplicates species by SMILES, gives each species an edge from its
lowest-barrier parent, and writes the network as `.graphml` / `.gexf` plus
per-generation pickles and carbon-count statistics.

The molecule list, output directory, Ea / mass cutoffs and processing toggles
all come from `config.toml`'s `[network_builder]` table — no Python editing.
Fill that in, then:

```bash
cd scripts/Network_Builder
pixi run python GraphMain.py
```

See `scripts/Network_Builder/README.md` for the settings and outputs.

### 5. Analyze the network

`scripts/Analysis/analyze_built_graphs.py` reads the graphs the builder wrote
and produces the centrality, Laplacian, degree and persistence analyses:

```bash
cd scripts/Analysis
pixi run python analyze_built_graphs.py
```

The two steps are separate on purpose — the analysis re-reads the `.graphml`,
so it can be re-run with different parameters without rebuilding the network.
See `scripts/Analysis/README.md` for what the metrics mean and what the other
single-purpose analysis scripts do.

### Optional: OH branching ratios

`scripts/Form_OH_Products/` contains a scraper that extracts H-abstraction
branching ratios from the SAPRC MechGen web tool for a list of VOCs. See
`scripts/Form_OH_Products/README.md` for usage.
Its extra packages (`requests`, `beautifulsoup4`, `lxml`, `html5lib`) are in the
`gsm` environment, so run it with `pixi run -e gsm python ...`.

---

## Support

This is a research codebase serving one active project first and outside
users second. The steps above should get a new molecule running, but heavy
real-world use (new reaction types, unusual molecules, cluster quirks) will
likely need direct help — contact Paras Boruah.

---

## Known limitations

This is an early, research-oriented codebase. A few rough edges to be aware of:

- **Cluster-specific.** The network-building steps assume SLURM + Q-Chem and
  are not runnable on a standalone machine.
- **Package name.** The importable package is `atmospheric_reactions` and
  `pyproject.toml` still declares `name = "Atmospheric-Reactions"`, pending a
  future rename to match RNB-GSM.
- **GSM build.** `build-gsm` pins one molecularGSM commit and the Q-Chem
  interface. Other back ends (`GSM_BACKEND=ORCA pixi run -e gsm build-gsm`)
  compile, but the workflow's templates and parsers are written for Q-Chem.
