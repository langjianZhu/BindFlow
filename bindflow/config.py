"""Configuration loading, validation and legacy compatibility.

BindFlow accepts a small, explicit YAML schema.  The loader also understands the
flat configuration files used by the original scripts so that existing projects
can be migrated without hand-editing.

Design rules
------------
* Relative paths are resolved against the configuration file, never the current
  working directory.  This makes runs reproducible from any directory.
* Missing optional values get documented defaults.
* Invalid values fail before any expensive external tool is started.
"""

from __future__ import annotations

import copy
import os
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

import yaml

from .errors import ConfigError

MODES = ("p2p", "p2mol", "p2cyc")
ENGINES = ("none", "foldx", "smina", "rosetta")
STATISTICS = ("median", "mean")


# ---------------------------------------------------------------------------
# dataclasses
# ---------------------------------------------------------------------------
@dataclass
class ProjectConfig:
    name: str = "bindflow_run"
    mode: str = "p2p"
    out_dir: Path = Path("runs")
    seed: int = 0


@dataclass
class InputsConfig:
    complex_pdb: Path = Path("")
    ligand_pdb: Optional[Path] = None
    ligand_mol2: Optional[Path] = None
    ligand_resname: Optional[str] = None


@dataclass
class ToolsConfig:
    ligandmpnn_dir: Optional[Path] = None
    mpnn_python: str = "python"
    foldx_bin: Optional[Path] = None
    smina_bin: Optional[Path] = None
    rosetta_bin: Optional[Path] = None
    rosetta_python_scripts: Optional[Path] = None


@dataclass
class MPNNConfig:
    temperature: float = 0.1
    batch_size: int = 20
    num_batches: int = 100
    target_residues: List[str] = field(default_factory=list)
    symmetry_pairs: List[List[str]] = field(default_factory=list)
    symmetry_weights: List[List[float]] = field(default_factory=list)
    rank_by: str = "ligand_confidence"
    seed: Optional[int] = None
    top_n: int = 20
    extra_args: List[str] = field(default_factory=list)


@dataclass
class ConsensusConfig:
    threshold: float = 0.5
    min_count: int = 3
    max_sites: int = 10
    enforce_symmetry: bool = True
    max_combinations: int = 3
    max_mutants: int = 500
    custom_mutants: List[str] = field(default_factory=list)


@dataclass
class ScoringConfig:
    engine: str = "none"
    replicates: int = 5
    wt_replicates: int = 5
    workers: int = 8
    statistic: str = "median"
    foldx: Dict[str, Any] = field(default_factory=dict)
    smina: Dict[str, Any] = field(default_factory=dict)
    rosetta: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ReportConfig:
    write_legacy: bool = True
    # Pairs used for the legacy A-B+B-C style table; empty = use the scoring pairs.
    legacy_pairs: List[List[str]] = field(default_factory=list)
    legacy_methods: List[str] = field(default_factory=lambda: ["best"])


@dataclass
class Config:
    project: ProjectConfig
    inputs: InputsConfig
    tools: ToolsConfig
    mpnn: MPNNConfig
    consensus: ConsensusConfig
    scoring: ScoringConfig
    report: ReportConfig = field(default_factory=ReportConfig)
    source_path: Optional[Path] = None
    warnings: List[str] = field(default_factory=list)

    # -- serialisation -------------------------------------------------
    def to_dict(self) -> Dict[str, Any]:
        data = asdict(self)
        data.pop("source_path", None)
        warnings = data.pop("warnings", [])
        data["_warnings"] = warnings
        return _stringify_paths(data)

    def save(self, path: Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            yaml.safe_dump(self.to_dict(), fh, sort_keys=False, allow_unicode=True)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
DEFAULT_FOLDX = {
    # Empty list means: sum every chain pair reported by AnalyseComplex.
    "interaction_pairs": [],
    # FoldX removes non-standard residues; keep this false for p2p/p2cyc.
    "allow_ligand_stripping": False,
    "repair": True,
    # Reuse an existing BuildModel directory when individual_list.txt is
    # unchanged. Useful after a scoring/parser failure on a long build.
    "reuse_build": False,
}

DEFAULT_SMINA = {
    "local_only": True,
    "minimize": True,
    "exhaustiveness": 8,
    "flex_residues": True,
    "protonate": "auto",
    "keep_het": [],
}

DEFAULT_ROSETTA = {
    "chain": None,
    "interface": None,
    "frozen_positions": [],
    "score_function": "ref2015",
    "relax": True,
    "ignore_unrecognized_res": True,
    "pack_separated": True,
    "repeats": None,
    "extra_res_fa": None,
    "wt_relaxed_pdb": None,
}


def _stringify_paths(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {k: _stringify_paths(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_stringify_paths(v) for v in value]
    return value


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = copy.deepcopy(base)
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = value
    return out


_UNRESOLVED_ENV = re.compile(r"\$\{?[A-Za-z_][A-Za-z0-9_]*\}?")


def _expand_str(value: Any, label: str) -> str:
    text = os.path.expandvars(str(value))
    if _UNRESOLVED_ENV.search(text):
        raise ConfigError(
            f"Unset environment variable in {label}: {value!r}. "
            "Export it before running (see env.example.sh)."
        )
    return os.path.expanduser(text)


def _resolve_path(value: Any, base: Path) -> Optional[Path]:
    if value is None or str(value).strip() == "":
        return None
    expanded = _expand_str(value, "path")
    p = Path(expanded)
    if not p.is_absolute():
        p = (base / p).resolve()
    return p


def _as_int(value: Any, name: str) -> int:
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"{name} must be an integer, got {value!r}") from exc


def _as_float(value: Any, name: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"{name} must be a number, got {value!r}") from exc


def _as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "y", "on")
    return bool(value)


# ---------------------------------------------------------------------------
# legacy mapping
# ---------------------------------------------------------------------------
def _looks_legacy(raw: Dict[str, Any]) -> bool:
    return any(k in raw for k in ("project_name", "paths", "mpnn_params", "foldx_params", "rosetta_params"))


def _legacy_to_dict(raw: Dict[str, Any], base: Path) -> Dict[str, Any]:
    """Translate the original flat YAML into the current schema."""
    paths = raw.get("paths", {}) or {}
    mpnn = raw.get("mpnn_params", {}) or {}
    foldx = raw.get("foldx_params", {}) or {}
    rosetta = raw.get("rosetta_params", {}) or {}
    analysis = mpnn.get("analysis", {}) or {}

    warnings: List[str] = []
    mode = raw.get("mode")
    if not mode:
        if rosetta:
            mode = "p2cyc"
        elif paths.get("ligand_pdb"):
            mode = "p2mol"
        else:
            mode = "p2p"

    # The legacy P->molecule config put smina_bin under paths, while the code
    # read it from the top level.  Accept both locations here.
    smina_bin = paths.get("smina_bin") or raw.get("smina_bin")

    engine = {"p2p": "foldx", "p2mol": "smina", "p2cyc": "rosetta"}[mode]
    if mode == "p2p" and not _as_bool(foldx.get("enable_foldx", True)):
        engine = "none"
        warnings.append("Legacy enable_foldx is false: scoring engine set to 'none'.")
    if mode == "p2cyc" and not _as_bool(rosetta.get("enable_rosetta", True)):
        engine = "none"
        warnings.append("Legacy enable_rosetta is false: scoring engine set to 'none'.")

    if rosetta.get("enable_ddg_monomer"):
        warnings.append(
            "Legacy enable_ddg_monomer was dropped: ddg_monomer is a monomer stability "
            "protocol and was being applied to already-mutated structures. Use "
            "InterfaceAnalyzer (default) or a dedicated interface ddG protocol."
        )

    auto_sites = _as_bool(foldx.get("automatic_site_selection", True))
    custom = [] if auto_sites else list(foldx.get("custom_combinations") or [])

    return {
        "project": {
            "name": raw.get("project_name", "bindflow_run"),
            "mode": mode,
            "out_dir": paths.get("out_dir", "runs"),
            "seed": raw.get("seed", 0),
        },
        "inputs": {
            "complex_pdb": paths.get("input_pdb"),
            "ligand_pdb": paths.get("ligand_pdb"),
            "ligand_mol2": rosetta.get("mol2_file"),
            "ligand_resname": raw.get("ligand_resname"),
        },
        "tools": {
            "ligandmpnn_dir": paths.get("mpnn_dir"),
            "mpnn_python": raw.get("mpnn_python", "python"),
            "foldx_bin": foldx.get("foldx_binary"),
            "smina_bin": smina_bin,
            "rosetta_bin": rosetta.get("rosetta_bin"),
        },
        "mpnn": {
            "temperature": mpnn.get("temperature", 0.1),
            "batch_size": mpnn.get("batch_size", 20),
            "num_batches": mpnn.get("num_seqs", 100),
            "target_residues": mpnn.get("target_residues", []),
            "symmetry_pairs": mpnn.get("symmetry_pairs", []),
            "symmetry_weights": mpnn.get("symmetry_weights", []),
            "rank_by": "overall_confidence",
            "top_n": analysis.get("top_n", 20),
        },
        "consensus": {
            "threshold": 0.5,
            "max_sites": 10,
            "max_combinations": foldx.get("max_combinations_len", 3),
            "max_mutants": 500,
            "custom_mutants": custom,
        },
        "scoring": {
            "engine": engine,
            "replicates": foldx.get("number_of_runs", rosetta.get("repeats", 5)),
            "wt_replicates": rosetta.get("repeats", 5),
            "workers": foldx.get("mutant_workers", rosetta.get("workers", 8)),
            "statistic": "median",
            "foldx": {
                "interaction_pairs": foldx.get("interaction_pairs", []),
                "allow_ligand_stripping": mode == "p2mol",
            },
            "smina": {},
            "rosetta": {
                "chain": rosetta.get("chain_id"),
                "interface": rosetta.get("interface_pair"),
                "frozen_positions": rosetta.get("frozen_positions", []),
                "repeats": rosetta.get("repeats"),
            },
        },
        "report": {
            "write_legacy": True,
            "legacy_pairs": foldx.get("interaction_pairs", []),
            "legacy_methods": ["best"],
        },
        "_warnings": warnings,
    }


# ---------------------------------------------------------------------------
# public loader
# ---------------------------------------------------------------------------
def load_config(path: os.PathLike | str) -> Config:
    """Load, normalise and validate a BindFlow YAML configuration."""
    path = Path(path).expanduser().resolve()
    if not path.exists():
        raise ConfigError(f"Configuration file not found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as fh:
            raw = yaml.safe_load(fh) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"Invalid YAML in {path}: {exc}") from exc
    if not isinstance(raw, dict):
        raise ConfigError(f"Top-level YAML in {path} must be a mapping")

    base = path.parent
    warnings: List[str] = []
    if _looks_legacy(raw):
        data = _legacy_to_dict(raw, base)
        warnings.extend(data.pop("_warnings", []))
    else:
        data = copy.deepcopy(raw)
        warnings.extend(data.pop("_warnings", []))

    project = data.get("project", {}) or {}
    inputs = data.get("inputs", {}) or {}
    tools = data.get("tools", {}) or {}
    mpnn = data.get("mpnn", {}) or {}
    consensus = data.get("consensus", {}) or {}
    scoring = data.get("scoring", {}) or {}
    report = data.get("report", {}) or {}

    mode = str(project.get("mode", "p2p")).lower()
    if mode not in MODES:
        raise ConfigError(f"project.mode must be one of {MODES}, got {mode!r}")

    cfg = Config(
        project=ProjectConfig(
            name=str(project.get("name", "bindflow_run")),
            mode=mode,
            out_dir=_resolve_path(project.get("out_dir", "runs"), base),
            seed=_as_int(project.get("seed", 0), "project.seed"),
        ),
        inputs=InputsConfig(
            complex_pdb=_resolve_path(inputs.get("complex_pdb"), base),
            ligand_pdb=_resolve_path(inputs.get("ligand_pdb"), base),
            ligand_mol2=_resolve_path(inputs.get("ligand_mol2"), base),
            ligand_resname=inputs.get("ligand_resname"),
        ),
        tools=ToolsConfig(
            ligandmpnn_dir=_resolve_path(tools.get("ligandmpnn_dir"), base),
            mpnn_python=_expand_str(tools.get("mpnn_python", "python"), "tools.mpnn_python"),
            foldx_bin=_resolve_path(tools.get("foldx_bin"), base),
            smina_bin=_resolve_path(tools.get("smina_bin"), base),
            rosetta_bin=_resolve_path(tools.get("rosetta_bin"), base),
            rosetta_python_scripts=_resolve_path(tools.get("rosetta_python_scripts"), base),
        ),
        mpnn=MPNNConfig(
            temperature=_as_float(mpnn.get("temperature", 0.1), "mpnn.temperature"),
            batch_size=_as_int(mpnn.get("batch_size", 20), "mpnn.batch_size"),
            num_batches=_as_int(mpnn.get("num_batches", 100), "mpnn.num_batches"),
            target_residues=[str(x) for x in (mpnn.get("target_residues") or [])],
            symmetry_pairs=[list(x) for x in (mpnn.get("symmetry_pairs") or [])],
            symmetry_weights=[[float(v) for v in x] for x in (mpnn.get("symmetry_weights") or [])],
            rank_by=str(mpnn.get("rank_by", "ligand_confidence")),
            seed=(None if mpnn.get("seed") is None else _as_int(mpnn.get("seed"), "mpnn.seed")),
            top_n=_as_int(mpnn.get("top_n", 20), "mpnn.top_n"),
            extra_args=[str(x) for x in (mpnn.get("extra_args") or [])],
        ),
        consensus=ConsensusConfig(
            threshold=_as_float(consensus.get("threshold", 0.5), "consensus.threshold"),
            min_count=_as_int(consensus.get("min_count", 3), "consensus.min_count"),
            max_sites=_as_int(consensus.get("max_sites", 10), "consensus.max_sites"),
            enforce_symmetry=_as_bool(consensus.get("enforce_symmetry", True)),
            max_combinations=_as_int(consensus.get("max_combinations", 3), "consensus.max_combinations"),
            max_mutants=_as_int(consensus.get("max_mutants", 500), "consensus.max_mutants"),
            custom_mutants=[str(x) for x in (consensus.get("custom_mutants") or [])],
        ),
        scoring=ScoringConfig(
            engine=str(scoring.get("engine", "none")).lower(),
            replicates=_as_int(scoring.get("replicates", 5), "scoring.replicates"),
            wt_replicates=_as_int(scoring.get("wt_replicates", 5), "scoring.wt_replicates"),
            workers=_as_int(scoring.get("workers", 8), "scoring.workers"),
            statistic=str(scoring.get("statistic", "median")).lower(),
            foldx=_deep_merge(DEFAULT_FOLDX, scoring.get("foldx", {}) or {}),
            smina=_deep_merge(DEFAULT_SMINA, scoring.get("smina", {}) or {}),
            rosetta=_deep_merge(DEFAULT_ROSETTA, scoring.get("rosetta", {}) or {}),
        ),
        report=ReportConfig(
            write_legacy=_as_bool(report.get("write_legacy", True)),
            legacy_pairs=[list(x) for x in (report.get("legacy_pairs") or [])],
            legacy_methods=[str(x) for x in (report.get("legacy_methods") or ["best"])],
        ),
        source_path=path,
    )

    # Choose a sensible engine when the user omitted it.
    if "scoring" not in data or "engine" not in (data.get("scoring") or {}):
        cfg.scoring.engine = {"p2p": "foldx", "p2mol": "smina", "p2cyc": "rosetta"}[mode]

    # Engine option dictionaries may contain paths; resolve them like the rest.
    for key in ("extra_res_fa", "wt_relaxed_pdb"):
        if cfg.scoring.rosetta.get(key):
            cfg.scoring.rosetta[key] = _resolve_path(cfg.scoring.rosetta[key], base)

    cfg.warnings = warnings
    validate_config(cfg)
    return cfg


def validate_config(cfg: Config) -> None:
    """Raise ConfigError with every detected problem."""
    errors: List[str] = []
    if cfg.scoring.engine not in ENGINES:
        errors.append(f"scoring.engine must be one of {ENGINES}, got {cfg.scoring.engine!r}")
    if cfg.scoring.statistic not in STATISTICS:
        errors.append(f"scoring.statistic must be one of {STATISTICS}, got {cfg.scoring.statistic!r}")
    if not (0.0 < cfg.consensus.threshold <= 1.0):
        errors.append("consensus.threshold must be in (0, 1]")
    if cfg.consensus.min_count < 1:
        errors.append("consensus.min_count must be >= 1")
    if cfg.consensus.max_sites < 1:
        errors.append("consensus.max_sites must be >= 1")
    if cfg.consensus.max_combinations < 1:
        errors.append("consensus.max_combinations must be >= 1")
    if cfg.consensus.max_mutants < 1:
        errors.append("consensus.max_mutants must be >= 1")
    if cfg.scoring.replicates < 1:
        errors.append("scoring.replicates must be >= 1")
    if cfg.scoring.wt_replicates < 1:
        errors.append("scoring.wt_replicates must be >= 1")
    if cfg.scoring.workers < 1:
        errors.append("scoring.workers must be >= 1")
    if not cfg.inputs.complex_pdb:
        errors.append("inputs.complex_pdb is required")
    if not cfg.mpnn.target_residues:
        errors.append("mpnn.target_residues is required (e.g. ['C2', 'C3'])")
    if cfg.mpnn.batch_size < 1 or cfg.mpnn.num_batches < 1:
        errors.append("mpnn.batch_size and mpnn.num_batches must be >= 1")
    if cfg.mpnn.rank_by not in ("ligand_confidence", "overall_confidence"):
        errors.append("mpnn.rank_by must be 'ligand_confidence' or 'overall_confidence'")
    for method in cfg.report.legacy_methods:
        if method not in ("best", "median"):
            errors.append("report.legacy_methods entries must be 'best' or 'median'")
    for pair in cfg.report.legacy_pairs:
        if len(pair) != 2:
            errors.append(f"report.legacy_pairs entries must be two chain IDs, got {pair!r}")
    if cfg.mpnn.symmetry_pairs:
        if len(cfg.mpnn.symmetry_weights) not in (0, len(cfg.mpnn.symmetry_pairs)):
            errors.append(
                "mpnn.symmetry_weights must be empty (defaults to 0.5/0.5) or match "
                "the number of mpnn.symmetry_pairs"
            )
        for pair in cfg.mpnn.symmetry_pairs:
            if len(pair) != 2:
                errors.append(f"Each symmetry pair must contain two residues, got {pair!r}")
    if cfg.project.mode == "p2mol":
        if not cfg.inputs.ligand_pdb:
            errors.append("inputs.ligand_pdb is required for p2mol")
        if cfg.scoring.engine not in ("smina", "none"):
            errors.append("p2mol uses the smina engine (FoldX is used only for modelling)")
    if cfg.project.mode == "p2cyc":
        if cfg.scoring.engine not in ("rosetta", "none"):
            errors.append("p2cyc uses the rosetta engine")
        if not cfg.tools.rosetta_bin:
            errors.append("tools.rosetta_bin is required for p2cyc")
    if errors:
        raise ConfigError("Configuration errors:\n  - " + "\n  - ".join(errors))
