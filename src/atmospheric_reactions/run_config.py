"""Per-user run configuration, loaded from a `config.toml` at the repo root.

Replaces the hardcoded absolute paths that used to be scattered across
scripts/Setup_SEGSM, scripts/Pick_GSM_products, scripts/Setup_SP_freq, and
scripts/Analysis. Copy config.example.toml to config.toml and fill in your
own setup; config.toml itself is gitignored.
"""

from __future__ import annotations

import shutil
import subprocess
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = REPO_ROOT / "config.toml"


@dataclass
class RunConfig:
    parent_smiles: str
    parent_name: str
    workspace_root: Path
    slurm_template: Path
    qchem_env_setup_script: Path
    ssm_template_dir: Path = field(
        default=REPO_ROOT / "scripts" / "templates" / "ssm"
    )
    reactants_dir: Path = field(default=REPO_ROOT / "Reactants_Directory")
    job_array_script: Path = field(
        default=REPO_ROOT / "scripts" / "templates" / "job_array_ver1.py"
    )
    goreaction_script: Path = field(
        default=REPO_ROOT / "scripts" / "templates" / "goReactions.py"
    )
    # The C++ gsm program. None means "whichever gsm is on PATH", which is the
    # one `pixi run -e gsm build-gsm` installs when run inside that environment.
    gsm_executable: Path | None = None

    @property
    def molecule_root(self) -> Path:
        return self.workspace_root / self.parent_name


def load_config(config_path: Path | str | None = None) -> RunConfig:
    """Load RunConfig from config.toml (repo root by default)."""
    path = Path(config_path) if config_path is not None else DEFAULT_CONFIG_PATH
    if not path.exists():
        raise FileNotFoundError(
            f"No config file found at {path}. Copy config.example.toml to "
            "config.toml at the repo root and fill in your setup."
        )

    with open(path, "rb") as f:
        data = tomllib.load(f)

    kwargs = {
        "parent_smiles": data["parent_smiles"],
        "parent_name": data["parent_name"],
        "workspace_root": Path(data["workspace_root"]).expanduser(),
        "slurm_template": Path(data["slurm_template"]).expanduser(),
        "qchem_env_setup_script": Path(data["qchem_env_setup_script"]).expanduser(),
    }
    if "ssm_template_dir" in data:
        kwargs["ssm_template_dir"] = Path(data["ssm_template_dir"]).expanduser()
    if "reactants_dir" in data:
        kwargs["reactants_dir"] = Path(data["reactants_dir"]).expanduser()
    if "gsm_executable" in data:
        kwargs["gsm_executable"] = Path(data["gsm_executable"]).expanduser()

    return RunConfig(**kwargs)


def reactant_log_path(cfg: RunConfig) -> Path:
    return cfg.reactants_dir / f"Reactant_Log_{cfg.parent_name}.txt"


def iteration_dir(cfg: RunConfig, iteration: int) -> Path:
    return cfg.molecule_root / f"iteration_{iteration}"


def attack_dir(
    cfg: RunConfig,
    iteration: int,
    attack_index,
    reactant_index: int | None = None,
) -> Path:
    base = iteration_dir(cfg, iteration)
    if reactant_index is not None:
        base = base / f"Reactant_{reactant_index}"
    return base / f"Attack_index_{attack_index}"


def rxn_dir(
    cfg: RunConfig,
    iteration: int,
    attack_index,
    rxn_type,
    reactant_index: int | None = None,
) -> Path:
    return attack_dir(cfg, iteration, attack_index, reactant_index) / f"Rxn_{rxn_type}"


QCHEM_ENV_SETUP_SCRIPT_PLACEHOLDER = "__QCHEM_ENV_SETUP_SCRIPT__"


GSM_EXECUTABLE_PLACEHOLDER = "__GSM_EXECUTABLE__"

GSM_INSTALL_HINT = (
    "Build it once with `pixi run -e gsm build-gsm` and run the setup scripts "
    "through the same environment (`pixi run -e gsm python ...`), or set "
    "`gsm_executable` in config.toml to the full path of a gsm built with "
    "Q-Chem support. See the README section 'Running the GSM workflow'."
)


def resolve_gsm_executable(cfg: RunConfig) -> Path:
    """Absolute path of the C++ gsm program, or a clear error if there is none.

    Called before any job is submitted, so a missing gsm stops the run at
    setup time instead of inside every SLURM task.
    """
    if cfg.gsm_executable is not None:
        path = cfg.gsm_executable
        if not path.is_file():
            raise FileNotFoundError(
                f"config.toml sets gsm_executable = {path}, but there is no "
                f"such file. {GSM_INSTALL_HINT}"
            )
        return path.resolve()

    found = shutil.which("gsm")
    if found is None:
        raise FileNotFoundError(
            f"No `gsm` program found on PATH. {GSM_INSTALL_HINT}"
        )
    return Path(found).resolve()


def render_slurm_template(cfg: RunConfig) -> str:
    """Read cfg.slurm_template, filling in the Q-Chem env setup script and the
    full path of the gsm program.

    The full path matters because the SLURM job does not necessarily run with
    the pixi environment active. A template without the gsm placeholder (for
    example one that calls a bare `gsm`) is left as it is.
    """
    text = cfg.slurm_template.read_text()
    text = text.replace(
        QCHEM_ENV_SETUP_SCRIPT_PLACEHOLDER, str(cfg.qchem_env_setup_script)
    )
    if GSM_EXECUTABLE_PLACEHOLDER in text:
        text = text.replace(
            GSM_EXECUTABLE_PLACEHOLDER, str(resolve_gsm_executable(cfg))
        )
    return text


def setup_ssm_template(cfg: RunConfig, dest_dir: Path) -> None:
    """Copy the bundled SSM template into dest_dir, then overlay the user's
    edited SLURM script (config.toml's `slurm_template`, with the Q-Chem env
    placeholder rendered) over the bundled default."""
    dest_dir = Path(dest_dir)
    try:
        subprocess.run(
            ["cp", "-r", f"{cfg.ssm_template_dir}/.", str(dest_dir)], check=True
        )
    except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying {cfg.ssm_template_dir}: {e}")

    scratch_dir = dest_dir / "scratch"
    scratch_dir.mkdir(parents=True, exist_ok=True)
    (scratch_dir / "slurm.sbatch").write_text(render_slurm_template(cfg))


def next_iteration_number(cfg: RunConfig) -> int:
    """Next unused iteration_N under the molecule root (starts at 1)."""
    root = cfg.molecule_root
    existing = []
    if root.exists():
        for p in root.iterdir():
            if p.is_dir() and p.name.startswith("iteration_"):
                suffix = p.name[len("iteration_") :]
                if suffix.isdigit():
                    existing.append(int(suffix))
    return max(existing, default=0) + 1


@dataclass
class NetworkBuilderConfig:
    """Settings for the reaction-network builder (scripts/Network_Builder).

    These used to be hardcoded literals in GraphMain.py's __main__ block: the
    molecule list, the output subdirectory, the Ea/mass cutoffs and the
    processing toggles. They now live in config.toml's [network_builder]
    table so a run can be described without editing Python.
    """

    base_path: Path
    root_molecules: list[dict]
    run_label: str = "1"
    ea_cutoff: float | None = None
    mass_cutoff: float | None = None
    max_iterations: int = 3
    extract_from_combined: bool = True
    create_individual_graphs: bool = False
    create_integrated_graphs: bool = False


def _iteration_products_file(products_dir: Path, iteration: int) -> Path:
    """Locate one generation's products pickle inside a products directory.

    Two layouts are accepted, so the builder can read the pipeline's output
    in place without a manual copy/rename step:

    * ``iteration<N>_products.pickle``  -- flat, the builder's original input
    * ``Iteration-<N>/AllProducts.pickle``  -- what the product-picking
      scripts (e.g. ``Form_OH_Products/pickOHProd_BR.py``) write

    The flat name wins if both exist. If neither exists the flat name is
    returned, so the "file not found" message names the documented default.
    """
    flat = products_dir / f"iteration{iteration}_products.pickle"
    nested = products_dir / f"Iteration-{iteration}" / "AllProducts.pickle"
    if not flat.exists() and nested.exists():
        return nested
    return flat


def load_network_builder_config(
    cfg: RunConfig, config_path: Path | str | None = None
) -> NetworkBuilderConfig:
    """Load the [network_builder] table, resolved against cfg.workspace_root.

    Each [[network_builder.molecule]] entry names a products directory holding
    a parent.pickle plus one products pickle per generation (either layout
    accepted by _iteration_products_file); this expands them
    into the {"name", "root_file", "iteration_files"} dicts the build functions
    already expect, so no build code needs to know about config.toml.
    """
    path = Path(config_path) if config_path is not None else DEFAULT_CONFIG_PATH
    if not path.exists():
        raise FileNotFoundError(
            f"No config file found at {path}. Copy config.example.toml to "
            "config.toml at the repo root and fill in your setup."
        )

    with open(path, "rb") as f:
        data = tomllib.load(f)

    if "network_builder" not in data:
        raise KeyError(
            f"No [network_builder] table in {path}. See config.example.toml "
            "for the settings the network builder needs."
        )
    section = data["network_builder"]

    molecules = section.get("molecule", [])
    if not molecules:
        raise KeyError(
            "[network_builder] needs at least one [[network_builder.molecule]] "
            "entry naming the molecule and its products_dir."
        )

    max_iterations = section.get("max_iterations", 3)
    root_molecules = []
    for entry in molecules:
        products_dir = cfg.workspace_root / entry["products_dir"]
        root_molecules.append(
            {
                "name": entry["name"],
                "root_file": str(products_dir / "parent.pickle"),
                "iteration_files": [
                    str(_iteration_products_file(products_dir, i))
                    for i in range(1, max_iterations + 1)
                ],
            }
        )

    return NetworkBuilderConfig(
        base_path=cfg.workspace_root / section["output_dir"],
        root_molecules=root_molecules,
        run_label=str(section.get("run_label", "1")),
        ea_cutoff=section.get("ea_cutoff"),
        mass_cutoff=section.get("mass_cutoff"),
        max_iterations=max_iterations,
        extract_from_combined=section.get("extract_from_combined", True),
        create_individual_graphs=section.get("create_individual_graphs", False),
        create_integrated_graphs=section.get("create_integrated_graphs", False),
    )
