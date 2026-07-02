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

## Prerequisites

- **[pixi](https://pixi.sh)** for environment and dependency management.
- **An HPC cluster with [SLURM](https://slurm.schedmd.com/) and
  [Q-Chem](https://www.q-chem.com/)** for the GSM transition-state searches.
  The setup scripts submit SLURM job arrays and the GSM jobs call Q-Chem, so
  the core network-building steps are intended to run on a cluster, not a
  laptop. The lightweight steps (molecule setup, product parsing, graph
  analysis) can run anywhere the pixi environment is installed.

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
   creates the environment, and installs the `atmospheric_reactions` package in
   editable mode:

   ```bash
   pixi install
   ```

4. **Use the environment** either by opening a shell inside it:

   ```bash
   pixi shell
   python -c "import atmospheric_reactions; print('ok')"
   ```

   or by prefixing individual commands:

   ```bash
   pixi run python scripts/Setup_SEGSM/Initial_setup.py
   ```

Supported platforms are `linux-64` and `osx-arm64` (Python 3.12).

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
│   ├── Analysis/                # Build + visualize the reaction-network graph
│   └── templates/               # SLURM job array + Q-Chem / SSM templates
└── Reactants_Directory/         # Logs of molecules already processed
```

---

## Basic usage

The typical workflow builds a reaction network one generation at a time. A new
user running an existing workflow would follow these steps.

> ⚠️ **Before running, edit the scripts.** Most scripts in `scripts/` contain
> **hardcoded absolute paths** (e.g. `/home/paraspb/...`,
> `/export/zimmerman/...`) and hardcoded input molecules. You must update these
> to your own paths and target molecule before running. The paths below point
> out the main things to change in each step. Several scripts also import
> sibling modules by name (e.g. `updateEaFromCCSD`), so **run each script from
> inside its own directory.**

### 1. Set up the first generation of reactions

`scripts/Setup_SEGSM/Initial_setup.py` defines the parent VOC, enumerates its
reactive sites, creates an `Attack_index_<N>/Rxn_<type>/` directory tree,
copies the SSM template into each, and submits a SLURM job array to run GSM for
every reaction type.

Edit near the top of the script:

- `alkane = Chem.AddHs(Chem.MolFromSmiles("CCCC(C)C"))` — your parent SMILES
- `alkaneName` — a label used for the reactant log
- `arrayPath`, `ssmDir`, `reactDir` — absolute paths to the job-array template,
  the `ssm/` template directory, and your reactants directory

Then run it on the cluster login node:

```bash
cd scripts/Setup_SEGSM
pixi run python Initial_setup.py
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

Edit the `base_path` at the bottom of the script to point at your generation's
directory, then:

```bash
cd scripts/Pick_GSM_products
pixi run python pickeProducts_latest.py
```

### 3. Iterate to the next generation

`scripts/Setup_SEGSM/Iteration_setup.py` reads the unique products from the
previous generation (`UniqueProducts.pickle`), skips molecules already
processed (tracked in `Reactants_Directory/Reactant_*.txt`), and sets up and
submits the next round of GSM jobs — the same tree-building logic as step 1.

Edit its paths (`arrayPath`, `goreaction_path`, `ssmDir`, `prodDir`) and run:

```bash
cd scripts/Setup_SEGSM
pixi run python Iteration_setup.py
```

Repeat steps 2–3 for as many generations as desired.

### 4. Build and analyze the reaction network

`scripts/Analysis/GraphMain.py` assembles the collected products into a
reaction-network graph (`.graphml`), computes node statistics (e.g. products by
carbon count), and can apply Ea / mass cutoffs and persistence analysis.

Edit the `root_molecules`, `base_path`, and cutoff parameters in the
`__main__` block, then:

```bash
cd scripts/Analysis
pixi run python GraphMain.py
```

See the many `*.md` guides in `scripts/Analysis/` for details on the graph and
visualization options.

### Optional: OH branching ratios

`scripts/Form_OH_Products/` contains a scraper that extracts H-abstraction
branching ratios from the SAPRC MechGen web tool for a list of VOCs. See
`scripts/Form_OH_Products/README.md` for usage.

---

## Known limitations

This is an early, research-oriented codebase. A few rough edges to be aware of:

- **Hardcoded paths and inputs.** Scripts under `scripts/` embed absolute paths
  and target molecules; they must be edited before use (see the usage section).
- **Cluster-specific.** The network-building steps assume SLURM + Q-Chem and
  are not runnable on a standalone machine.
- **Package name.** The importable package is `atmospheric_reactions` and
  `pyproject.toml` still declares `name = "Atmospheric-Reactions"`, pending a
  future rename to match RNB-GSM.
- **Dependencies.** Several dependencies are commented out in `pyproject.toml`
  (e.g. `ase`, `xtb`, `pyGSM`), while some modules (e.g. `config.py`) still
  import them. Not every module will import cleanly in a fresh environment;
  install the extra packages you need for the specific step you're running.
</content>
</invoke>
