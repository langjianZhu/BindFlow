"""Command-line interface for BindFlow."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import yaml

from . import __version__
from .config import Config, load_config, validate_config
from .errors import BindFlowError, ConfigError, ExternalToolError, PreflightError
from .pipeline import Pipeline
from .provenance import make_run_dir, setup_logger
from .structure import Structure, find_ligand_resnames, resolve_targets


MODES = ("p2p", "p2mol", "p2cyc")


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------
def _apply_overrides(cfg: Config, overrides: List[str]) -> None:
    for item in overrides:
        if "=" not in item:
            raise ConfigError(f"--set expects key=value, got {item!r}")
        key, value = item.split("=", 1)
        parts = key.strip().split(".")
        target: Any = cfg
        for part in parts[:-1]:
            if isinstance(target, dict):
                if part not in target:
                    raise ConfigError(f"Unknown configuration key: {key}")
                target = target[part]
            else:
                if not hasattr(target, part):
                    raise ConfigError(f"Unknown configuration key: {key}")
                target = getattr(target, part)
        leaf = parts[-1]
        try:
            parsed = yaml.safe_load(value)
        except yaml.YAMLError as exc:
            raise ConfigError(f"Invalid value for {key}: {value!r}") from exc
        if isinstance(target, dict):
            if leaf not in target:
                raise ConfigError(f"Unknown configuration key: {key}")
            target[leaf] = parsed
        else:
            if not hasattr(target, leaf):
                raise ConfigError(f"Unknown configuration key: {key}")
            setattr(target, leaf, parsed)
    validate_config(cfg)


def _status(rows: List[Tuple[str, str, str]], status: str, check: str, detail: str = "") -> None:
    rows.append((status, check, detail))


def _check_executable(path: Optional[Path], label: str, rows: List[Tuple[str, str, str]]) -> bool:
    if path is None:
        _status(rows, "FAIL", label, "not configured")
        return False
    p = Path(path)
    if not p.exists():
        _status(rows, "FAIL", label, f"not found: {p}")
        return False
    if p.is_file() and not os.access(p, os.X_OK):
        _status(rows, "FAIL", label, f"not executable: {p}")
        return False
    _status(rows, "PASS", label, str(p))
    return True


def _print_table(rows: List[Tuple[str, str, str]]) -> None:
    width = max([len(r[1]) for r in rows] + [5])
    for status, check, detail in rows:
        print(f"[{status:4s}] {check:<{width}}  {detail}")
    counts = {s: sum(1 for r in rows if r[0] == s) for s in ("PASS", "WARN", "FAIL")}
    print(f"\nSummary: {counts['PASS']} pass, {counts['WARN']} warn, {counts['FAIL']} fail")


def doctor(cfg: Config, check_tools: bool = True) -> int:
    rows: List[Tuple[str, str, str]] = []
    _status(rows, "PASS", "configuration", str(cfg.source_path))
    if cfg.warnings:
        _status(rows, "WARN", "config migration", "; ".join(cfg.warnings))

    structure: Optional[Structure] = None
    try:
        structure = Structure.from_pdb(cfg.inputs.complex_pdb)
        _status(rows, "PASS", "input structure", structure.describe())
    except Exception as exc:  # noqa: BLE001
        _status(rows, "FAIL", "input structure", str(exc))
    if structure is not None:
        try:
            targets = resolve_targets(structure, cfg.mpnn.target_residues)
            _status(rows, "PASS", "target residues", f"{len(targets)} resolved")
        except Exception as exc:  # noqa: BLE001
            _status(rows, "FAIL", "target residues", str(exc))
        if cfg.project.mode == "p2mol":
            ligand = cfg.inputs.ligand_pdb
            if ligand is None or not Path(ligand).exists():
                _status(rows, "FAIL", "ligand file", f"missing: {ligand}")
            else:
                names = find_ligand_resnames(structure, Path(ligand))
                _status(rows, "PASS", "ligand file", str(ligand))
                if names:
                    _status(rows, "PASS", "ligand residue names", ", ".join(sorted(names)))
                else:
                    _status(rows, "WARN", "ligand residue names",
                            "no overlap between complex and ligand file")
                try:
                    from .structure import count_hydrogens
                    n_h = count_hydrogens(Path(ligand))
                    _status(rows, "PASS" if n_h else "WARN", "ligand hydrogens",
                            f"{n_h} H atoms" + ("" if n_h else "; smina may need protonation"))
                except Exception:
                    pass
        if cfg.project.mode == "p2cyc":
            if cfg.inputs.ligand_mol2:
                _status(rows, "PASS" if Path(cfg.inputs.ligand_mol2).exists() else "FAIL",
                        "ligand mol2", str(cfg.inputs.ligand_mol2))
            for key in ("extra_res_fa", "wt_relaxed_pdb"):
                value = cfg.scoring.rosetta.get(key)
                if value:
                    _status(rows, "PASS" if Path(value).exists() else "FAIL",
                            f"rosetta.{key}", str(value))

    if check_tools:
        # LigandMPNN
        mpnn_dir = cfg.tools.ligandmpnn_dir
        if mpnn_dir and (Path(mpnn_dir) / "run.py").exists():
            _status(rows, "PASS", "LigandMPNN", str(Path(mpnn_dir) / "run.py"))
        else:
            _status(rows, "FAIL", "LigandMPNN", f"run.py not found under {mpnn_dir}")
        py = cfg.tools.mpnn_python or "python"
        try:
            import shlex
            py_cmd = shlex.split(py)
            result = subprocess.run(
                py_cmd + ["-c", "import torch, prody, pkg_resources;"
                                 "print(torch.__version__, torch.cuda.is_available())"],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
            if result.returncode == 0:
                _status(rows, "PASS", "MPNN python / torch", result.stdout.strip())
                if "True" not in result.stdout:
                    _status(rows, "WARN", "MPNN GPU", "torch.cuda.is_available() is False")
            else:
                _status(rows, "FAIL", "MPNN python / torch", result.stdout.strip()[-500:])
        except Exception as exc:  # noqa: BLE001
            _status(rows, "FAIL", "MPNN python", str(exc))

        if cfg.scoring.engine in ("foldx", "smina"):
            _check_executable(cfg.tools.foldx_bin, "FoldX binary", rows)
        if cfg.scoring.engine == "smina":
            _check_executable(cfg.tools.smina_bin, "smina binary", rows)
            if shutil.which("obabel") is None:
                _status(rows, "WARN", "obabel", "not found; ligands must already contain hydrogens")
        if cfg.scoring.engine == "rosetta":
            ok = _check_executable(cfg.tools.rosetta_bin, "Rosetta bin", rows)
            if ok:
                needed = ["rosetta_scripts", "relax", "InterfaceAnalyzer"]
                missing = [n for n in needed
                           if not any((Path(cfg.tools.rosetta_bin) / f"{n}{s}").exists()
                                      for s in (".default.linuxgccrelease", ".linuxgccrelease", ""))]
                _status(rows, "PASS" if not missing else "FAIL", "Rosetta executables",
                        ", ".join(needed) if not missing else f"missing: {', '.join(missing)}")

    _print_table(rows)
    return 1 if any(r[0] == "FAIL" for r in rows) else 0


# ----------------------------------------------------------------------
# commands
# ----------------------------------------------------------------------
def cmd_doctor(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    if args.set:
        _apply_overrides(cfg, args.set)
    return doctor(cfg, check_tools=not args.no_tools)


def cmd_init(args: argparse.Namespace) -> int:
    out = Path(args.out).expanduser().resolve()
    if out.exists() and any(out.iterdir()) and not args.force:
        print(f"Refusing to overwrite non-empty directory: {out} (use --force)", file=sys.stderr)
        return 1
    out.mkdir(parents=True, exist_ok=True)
    template = Path(__file__).parent / "templates" / f"{args.mode}.yaml"
    if not template.exists():
        raise ConfigError(f"Template not found: {template}")
    text = template.read_text(encoding="utf-8")
    text = text.replace("__PROJECT_NAME__", args.name)
    (out / "config.yaml").write_text(text, encoding="utf-8")
    (out / "inputs").mkdir(exist_ok=True)
    (out / "runs").mkdir(exist_ok=True)
    print(f"Created {out / 'config.yaml'}")
    print("Next: edit the paths in config.yaml, then run:")
    print(f"  bindflow doctor --config {out / 'config.yaml'}")
    print(f"  bindflow run    --config {out / 'config.yaml'}")
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    if args.set:
        _apply_overrides(cfg, args.set)
    run_dir = make_run_dir(cfg, Path(args.run_dir) if args.run_dir else None)
    logger = setup_logger(run_dir / "logs" / "bindflow.log", verbose=args.verbose)
    logger.info("BindFlow %s | project=%s mode=%s engine=%s",
                __version__, cfg.project.name, cfg.project.mode, cfg.scoring.engine)
    logger.info("Run directory: %s", run_dir)
    stages = set()
    for token in args.stage.split(","):
        token = token.strip()
        if token == "all":
            stages.update({"mpnn", "score", "report"})
        elif token in ("mpnn", "score", "report"):
            stages.add(token)
        else:
            raise ConfigError(f"Unknown stage {token!r}; use mpnn, score, report or all")
    if args.dry_run:
        logger.info("[dry-run] No external engines will be executed.")
    pipeline = Pipeline(cfg, run_dir, logger, stages=stages, dry_run=args.dry_run,
                        resume=args.resume, top_n=args.top_n)
    pipeline.run()
    logger.info("Finished. Results: %s", run_dir)
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    run_dir = Path(args.run_dir).expanduser().resolve()
    config_path = run_dir / "00_config" / "config.yaml"
    if not config_path.exists():
        raise ConfigError(f"No saved config at {config_path}")
    cfg = load_config(config_path)
    logger = setup_logger(run_dir / "logs" / "bindflow.log", verbose=args.verbose)
    pipeline = Pipeline(cfg, run_dir, logger, stages={"report"}, resume=True, top_n=args.top_n)
    pipeline.run()
    return 0


def cmd_export(args: argparse.Namespace) -> int:
    import pandas as pd
    run_dir = Path(args.run_dir).expanduser().resolve()
    ranking = run_dir / "02_scoring" / "final_ranking.csv"
    if not ranking.exists():
        raise ConfigError(f"No final ranking at {ranking}")
    df = pd.read_csv(ranking)
    df = df.head(args.top_n)
    out = Path(args.out) if args.out else run_dir / "02_scoring" / "candidates_for_wetlab.csv"
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} candidates to {out}")
    return 0


def cmd_convert(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    cfg.save(Path(args.out))
    print(f"Wrote normalised config to {args.out}")
    for warning in cfg.warnings:
        print(f"WARN: {warning}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bindflow",
        description="Reproducible structure-guided binder affinity optimisation.",
    )
    parser.add_argument("--version", action="version", version=f"bindflow {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_init = sub.add_parser("init", help="Create a configuration template")
    p_init.add_argument("--mode", choices=MODES, default="p2cyc")
    p_init.add_argument("--out", default="bindflow_project")
    p_init.add_argument("--name", default="bindflow_run")
    p_init.add_argument("--force", action="store_true")
    p_init.set_defaults(func=cmd_init)

    p_doctor = sub.add_parser("doctor", help="Check config, structure, paths and engines")
    p_doctor.add_argument("--config", required=True)
    p_doctor.add_argument("--no-tools", action="store_true", help="Skip external tool checks")
    p_doctor.add_argument("--set", action="append", default=[])
    p_doctor.set_defaults(func=cmd_doctor)

    p_run = sub.add_parser("run", help="Run the pipeline")
    p_run.add_argument("--config", required=True)
    p_run.add_argument("--stage", default="all", help="all, mpnn, score, report or comma list")
    p_run.add_argument("--run-dir", default=None)
    p_run.add_argument("--dry-run", action="store_true")
    p_run.add_argument("--resume", action="store_true")
    p_run.add_argument("--top-n", type=int, default=None)
    p_run.add_argument("--set", action="append", default=[])
    p_run.add_argument("--verbose", action="store_true")
    p_run.set_defaults(func=cmd_run)

    p_report = sub.add_parser("report", help="Regenerate report from a run directory")
    p_report.add_argument("--run-dir", required=True)
    p_report.add_argument("--top-n", type=int, default=20)
    p_report.add_argument("--verbose", action="store_true")
    p_report.set_defaults(func=cmd_report)

    p_export = sub.add_parser("export-wetlab", help="Export a wet-lab candidate shortlist")
    p_export.add_argument("--run-dir", required=True)
    p_export.add_argument("--top-n", type=int, default=20)
    p_export.add_argument("--out", default=None)
    p_export.set_defaults(func=cmd_export)

    p_convert = sub.add_parser("convert-config", help="Normalise a legacy YAML config")
    p_convert.add_argument("--config", required=True)
    p_convert.add_argument("--out", required=True)
    p_convert.set_defaults(func=cmd_convert)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (BindFlowError, ConfigError, ExternalToolError, PreflightError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
