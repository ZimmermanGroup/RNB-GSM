"""Per-user run configuration, loaded from a `config.toml` at the repo root.

Replaces the hardcoded absolute paths that used to be scattered across
scripts/Setup_SEGSM, scripts/Pick_GSM_products, scripts/Setup_SP_freq, and
scripts/Analysis. Copy config.example.toml to config.toml and fill in your
own setup; config.toml itself is gitignored.
"""

from __future__ import annotations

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


def render_slurm_template(cfg: RunConfig) -> str:
    """Read cfg.slurm_template, substituting the Q-Chem env setup placeholder."""
    text = cfg.slurm_template.read_text()
    return text.replace(
        QCHEM_ENV_SETUP_SCRIPT_PLACEHOLDER, str(cfg.qchem_env_setup_script)
    )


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
