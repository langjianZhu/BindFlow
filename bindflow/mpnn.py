"""LigandMPNN stage: generate designs, map mutations, rank sequences."""

from __future__ import annotations

import csv
import logging
import shlex
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from .config import Config
from .errors import ConfigError, ExternalToolError
from .sequences import DesignRecord, Mutation, find_mpnn_fasta, parse_designs
from .structure import Structure, Target
from .engines.common import run_command


@dataclass
class MPNNResult:
    fasta_path: Path
    designs: List[DesignRecord]
    mutation_sets: List[List[Mutation]]
    designs_csv: Path
    top_fasta: Path
    command: List[str] = field(default_factory=list)
    dry_run: bool = False


def _python_prefix(cfg: Config) -> List[str]:
    raw = str(cfg.tools.mpnn_python or "python")
    parts = shlex.split(raw)
    if not parts:
        raise ExternalToolError("tools.mpnn_python is empty")
    first = parts[0]
    if "/" in first:
        if not Path(first).exists():
            raise ExternalToolError(f"MPNN python not found: {first}")
    elif shutil.which(first) is None:
        raise ExternalToolError(
            f"MPNN python {first!r} not found in PATH. Set tools.mpnn_python to the "
            "interpreter of your LigandMPNN conda environment."
        )
    return parts


def format_symmetry(pairs: Sequence[Sequence[str]],
                    weights: Optional[Sequence[Sequence[float]]] = None) -> tuple:
    """Return LigandMPNN ``--symmetry_residues`` / ``--symmetry_weights`` strings."""
    residues = "|".join(f"{pair[0]},{pair[1]}" for pair in pairs)
    weight_values = weights or [[0.5, 0.5] for _ in pairs]
    weight_str = "|".join(",".join(str(w) for w in pair) for pair in weight_values)
    return residues, weight_str


def build_command(cfg: Config, targets: Sequence[Target], work_dir: Path) -> List[str]:
    if cfg.tools.ligandmpnn_dir is None or not Path(cfg.tools.ligandmpnn_dir).exists():
        raise ExternalToolError(f"LigandMPNN directory not found: {cfg.tools.ligandmpnn_dir}")
    run_py = Path(cfg.tools.ligandmpnn_dir) / "run.py"
    if not run_py.exists():
        raise ExternalToolError(f"LigandMPNN run.py not found: {run_py}")

    cmd = _python_prefix(cfg) + [
        str(run_py),
        "--pdb_path", str(cfg.inputs.complex_pdb),
        "--out_folder", str(work_dir),
        "--redesigned_residues", " ".join(t.label for t in targets),
        "--batch_size", str(cfg.mpnn.batch_size),
        "--number_of_batches", str(cfg.mpnn.num_batches),
        "--temperature", str(cfg.mpnn.temperature),
    ]
    if cfg.mpnn.seed is not None:
        cmd += ["--seed", str(cfg.mpnn.seed)]
    if cfg.mpnn.symmetry_pairs:
        sym_residues, sym_weights = format_symmetry(cfg.mpnn.symmetry_pairs,
                                                    cfg.mpnn.symmetry_weights or None)
        cmd += ["--symmetry_residues", sym_residues,
                "--symmetry_weights", sym_weights]
    cmd.extend(cfg.mpnn.extra_args)
    return cmd


def validate_symmetry(cfg: Config, targets: Sequence[Target]) -> None:
    if not cfg.mpnn.symmetry_pairs:
        return
    target_labels = {t.label for t in targets}
    missing = []
    for pair in cfg.mpnn.symmetry_pairs:
        for label in pair:
            if label not in target_labels:
                missing.append(label)
    if missing:
        raise ConfigError(
            "Every symmetry residue must also be a redesigned residue; missing: "
            + ", ".join(missing)
        )


def run_mpnn(cfg: Config, run_dir: Path, targets: Sequence[Target],
             logger: logging.Logger, dry_run: bool = False) -> MPNNResult:
    validate_symmetry(cfg, targets)
    stage_dir = Path(run_dir) / "01_mpnn"
    work_dir = stage_dir / "ligandmpnn"
    work_dir.mkdir(parents=True, exist_ok=True)
    cmd = build_command(cfg, targets, work_dir)
    command_file = stage_dir / "command.txt"
    command_file.write_text(" ".join(shlex.quote(x) for x in cmd) + "\n", encoding="utf-8")
    logger.info("LigandMPNN: %s", " ".join(shlex.quote(x) for x in cmd))

    if dry_run:
        logger.info("[dry-run] LigandMPNN command written to %s", command_file)
        return MPNNResult(Path(), [], [], stage_dir / "designs.csv", stage_dir / "top_sequences.fasta",
                          command=cmd, dry_run=True)

    run_command(cmd, cwd=Path(cfg.tools.ligandmpnn_dir), log_path=run_dir / "logs" / "ligandmpnn.log")
    seqs_dir = work_dir / "seqs"
    fasta = find_mpnn_fasta(seqs_dir)
    logger.info("LigandMPNN FASTA: %s", fasta)
    designs, wt_records, mutation_sets = parse_designs(fasta, Structure.from_pdb(cfg.inputs.complex_pdb),
                                                       cfg.mpnn.rank_by)
    logger.info("Parsed %d designs (%d WT records)", len(designs), len(wt_records))

    designs_csv = stage_dir / "designs.csv"
    with open(designs_csv, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["rank", "id", "overall_confidence", "ligand_confidence",
                         "n_mutations", "mutations", "sequence"])
        for rank, (rec, muts) in enumerate(zip(designs, mutation_sets), 1):
            writer.writerow([
                rank,
                rec.record_id,
                rec.overall_confidence if rec.overall_confidence is not None else "",
                rec.ligand_confidence if rec.ligand_confidence is not None else "",
                len(muts),
                ", ".join(m.label for m in muts),
                rec.sequence,
            ])

    top_fasta = stage_dir / "top_sequences.fasta"
    top_n = min(cfg.mpnn.top_n, len(designs))
    with open(top_fasta, "w", encoding="utf-8") as fh:
        for rec, muts in zip(designs[:top_n], mutation_sets[:top_n]):
            fh.write(f">{rec.header.lstrip('>')};mutations={','.join(m.label for m in muts)}\n")
            fh.write(rec.sequence + "\n")
    logger.info("Top %d sequences written to %s", top_n, top_fasta)
    return MPNNResult(fasta, designs, mutation_sets, designs_csv, top_fasta, command=cmd)
