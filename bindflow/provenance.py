"""Run directories, logging, manifests and resumable stage state."""

from __future__ import annotations

import hashlib
import json
import logging
import os
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional

from . import __version__
from .config import Config


def setup_logger(log_path: Path, verbose: bool = False) -> logging.Logger:
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("bindflow")
    logger.setLevel(logging.DEBUG if verbose else logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(log_path, encoding="utf-8")
    fh.setFormatter(fmt)
    ch = logging.StreamHandler(sys.stdout)
    ch.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(ch)
    return logger


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def make_run_dir(cfg: Config, explicit: Optional[Path] = None) -> Path:
    if explicit is not None:
        run_dir = Path(explicit).expanduser().resolve()
    else:
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        run_dir = Path(cfg.project.out_dir) / f"{cfg.project.name}_{stamp}"
    run_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("00_config", "01_mpnn", "02_scoring", "03_reports", "logs"):
        (run_dir / sub).mkdir(exist_ok=True)
    return run_dir


def _file_info(path: Optional[Path]) -> Optional[Dict[str, Any]]:
    if path is None:
        return None
    p = Path(path)
    if not p.exists():
        return {"path": str(p), "exists": False}
    return {
        "path": str(p),
        "exists": True,
        "size": p.stat().st_size,
        "mtime": datetime.fromtimestamp(p.stat().st_mtime, timezone.utc).replace(microsecond=0).isoformat(),
        "sha256": sha256_file(p) if p.is_file() and p.stat().st_size < 256 * 1024 * 1024 else None,
    }


def _command_version(cmd: list[str], timeout: int = 15) -> Optional[str]:
    try:
        result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=timeout)
        text = (result.stdout or "").strip().splitlines()
        return text[0] if text else None
    except Exception:
        return None


def collect_manifest(cfg: Config, run_dir: Path, command: Optional[str] = None) -> Dict[str, Any]:
    manifest: Dict[str, Any] = {
        "bindflow_version": __version__,
        "created": utc_now(),
        "command": command or " ".join(sys.argv),
        "cwd": os.getcwd(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "project": cfg.project.name,
        "mode": cfg.project.mode,
        "config": _file_info(cfg.source_path),
        "inputs": {
            "complex_pdb": _file_info(cfg.inputs.complex_pdb),
            "ligand_pdb": _file_info(cfg.inputs.ligand_pdb),
            "ligand_mol2": _file_info(cfg.inputs.ligand_mol2),
        },
        "tools": {
            "ligandmpnn_dir": _file_info(cfg.tools.ligandmpnn_dir),
            "foldx_bin": _file_info(cfg.tools.foldx_bin),
            "smina_bin": _file_info(cfg.tools.smina_bin),
            "rosetta_bin": _file_info(cfg.tools.rosetta_bin),
            "mpnn_python": cfg.tools.mpnn_python,
        },
        "versions": {},
        "gpu": _command_version(["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"]),
    }
    if cfg.tools.smina_bin and Path(cfg.tools.smina_bin).exists():
        manifest["versions"]["smina"] = _command_version([str(cfg.tools.smina_bin), "--version"], timeout=10)
    if cfg.tools.foldx_bin and Path(cfg.tools.foldx_bin).exists():
        manifest["versions"]["foldx"] = _command_version([str(cfg.tools.foldx_bin), "--version"], timeout=15)
    if cfg.tools.mpnn_python:
        manifest["versions"]["mpnn_python"] = _command_version([cfg.tools.mpnn_python, "--version"], timeout=15)
    path = run_dir / "manifest.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=False)
    return manifest


def fingerprint(paths: list[Optional[Path]], extra: Optional[Dict[str, Any]] = None) -> str:
    digest = hashlib.sha256()
    for p in paths:
        if p is None:
            digest.update(b"<none>")
        elif Path(p).exists():
            digest.update(sha256_file(Path(p)).encode())
        else:
            digest.update(str(p).encode())
    if extra:
        digest.update(json.dumps(extra, sort_keys=True, default=str).encode())
    return digest.hexdigest()


class StateStore:
    """A tiny JSON state file used by ``--resume``."""

    def __init__(self, run_dir: Path):
        self.path = Path(run_dir) / "state.json"
        self.data: Dict[str, Any] = {}
        if self.path.exists():
            try:
                with open(self.path, "r", encoding="utf-8") as fh:
                    self.data = json.load(fh)
            except (OSError, json.JSONDecodeError):
                self.data = {}

    def get(self, stage: str) -> Dict[str, Any]:
        return self.data.get(stage, {})

    def is_done(self, stage: str, fp: str) -> bool:
        item = self.get(stage)
        return bool(item.get("done")) and item.get("fingerprint") == fp

    def mark(self, stage: str, fp: str, artifacts: Optional[Dict[str, str]] = None) -> None:
        self.data[stage] = {
            "done": True,
            "fingerprint": fp,
            "finished": utc_now(),
            "artifacts": artifacts or {},
        }
        self.save()

    def mark_failed(self, stage: str, fp: str, error: str) -> None:
        self.data[stage] = {
            "done": False,
            "fingerprint": fp,
            "failed": utc_now(),
            "error": error,
        }
        self.save()

    def save(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(self.data, fh, indent=2)
        tmp.replace(self.path)


def copy_config(cfg: Config, run_dir: Path) -> Path:
    target = Path(run_dir) / "00_config" / "config.yaml"
    cfg.save(target)
    return target
