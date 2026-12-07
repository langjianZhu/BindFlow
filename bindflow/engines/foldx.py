"""FoldX AnalyseComplex engine.

The Summary_*.fxout parser reads the header instead of assuming a fixed column
index, and the WT control is scored with the same protocol as the mutants.
"""

from __future__ import annotations

import concurrent.futures
import logging
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ..config import Config
from ..consensus import Combination
from ..structure import Structure
from .base import Engine, EngineOutput, RawScore
from .common import ensure_executable, run_command
from .foldx_model import FoldXModeler, ModelBuild

_RUN_RE = re.compile(r"Repair_(\d+)(?:_(\d+))?\.pdb$")


def parse_summary(path: Path, target_pairs: Optional[Sequence[Sequence[str]]] = None) -> Tuple[float, Dict[str, float]]:
    """Sum interaction energies for the requested chain pairs.

    Returns (total, per_pair) where per_pair keys look like ``'A:B'``.
    """
    header: Optional[List[str]] = None
    total = 0.0
    matched_wanted = False
    per_pair: Dict[str, float] = {}
    wanted = {tuple(pair) for pair in (target_pairs or [])}
    wanted |= {(b, a) for a, b in wanted}
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\n")
            if line.startswith("Pdb\t") or line.startswith("Pdb "):
                header = line.split("\t")
                continue
            if not line.startswith("./"):
                continue
            if header is None:
                raise ValueError(f"No column header found in {path}")
            parts = line.split("\t")
            if len(parts) < len(header):
                continue
            row = dict(zip(header, parts))
            try:
                energy = float(row["Interaction Energy"])
            except (KeyError, ValueError) as exc:
                raise ValueError(f"Missing/non-numeric 'Interaction Energy' in {path}") from exc
            group1 = row.get("Group1", "")
            group2 = row.get("Group2", "")
            key = f"{group1}:{group2}"
            # Always expose every pair for diagnostics; only the configured
            # pairs contribute to the score used for ranking.
            per_pair[key] = per_pair.get(key, 0.0) + energy
            if not wanted or (group1, group2) in wanted:
                total += energy
                matched_wanted = True
    if wanted and not matched_wanted:
        raise ValueError(
            f"No rows matched interaction pairs {sorted(wanted)} in {path}; "
            f"available pairs are not reported by this AnalyseComplex run."
        )
    return total, per_pair


class FoldXEngine(Engine):
    name = "foldx"

    def __init__(self, cfg: Config, run_dir: Path, structure: Structure,
                 logger: logging.Logger, dry_run: bool = False):
        super().__init__(cfg, run_dir, structure, logger, dry_run)
        if dry_run:
            self.foldx_bin = Path(cfg.tools.foldx_bin) if cfg.tools.foldx_bin else Path("foldx")
        else:
            self.foldx_bin = ensure_executable(cfg.tools.foldx_bin, "FoldX binary")
        self.modeler = FoldXModeler(cfg, self.work_dir, structure, logger, dry_run)
        self.ac_dir = self.work_dir / "AnalyseComplex"
        self.ac_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    def _score_pdb(self, pdb: Path) -> Tuple[Optional[float], str, str]:
        log = self.log_dir / f"foldx_analyse_{pdb.stem}.log"
        run_command(
            [self.foldx_bin, "--command=AnalyseComplex", f"--pdb={pdb.name}",
             f"--output-dir={self.ac_dir}"],
            cwd=pdb.parent,
            log_path=log,
        )
        summary = self.ac_dir / f"Summary_{pdb.stem}_AC.fxout"
        if not summary.exists():
            # FoldX occasionally prefixes the summary with the full PDB name.
            candidates = list(self.ac_dir.glob(f"Summary_*{pdb.stem}*_AC.fxout"))
            if not candidates:
                raise FileNotFoundError(f"AnalyseComplex summary not found for {pdb.name}")
            summary = max(candidates, key=lambda p: p.stat().st_mtime)
        target_pairs = self.cfg.scoring.foldx.get("interaction_pairs") or []
        score, per_pair = parse_summary(summary, target_pairs)
        detail = "; ".join(f"{k}={v:.3f}" for k, v in sorted(per_pair.items()))
        return score, detail, str(summary)

    # ------------------------------------------------------------------
    def run(self, combinations: Sequence[Combination]) -> EngineOutput:
        build: ModelBuild = self.modeler.prepare(combinations)
        if self.dry_run:
            self.logger.info("[dry-run] FoldX AnalyseComplex would score %d mutant models",
                             sum(len(v) for v in build.model_map.values()))
            return EngineOutput(metadata={"dry_run": True, "work_dir": str(self.work_dir)})

        if self.ac_dir.exists():
            import shutil
            shutil.rmtree(self.ac_dir)
        self.ac_dir.mkdir(parents=True, exist_ok=True)
        output = EngineOutput(metadata={
            "work_dir": str(self.work_dir),
            "analyse_dir": str(self.ac_dir),
            "repaired_pdb": str(build.repaired_pdb),
            "wt_models": len(build.wt_pdbs),
            "ligand_resnames": build.ligand_resnames,
        })
        output.failures.extend(build.failures)

        # WT control: use the WT models that BuildModel writes alongside mutants.
        wt_pdbs = build.wt_pdbs[: self.cfg.scoring.wt_replicates]
        if not wt_pdbs:
            wt_pdbs = [build.repaired_pdb]
            self.logger.warning(
                "FoldX produced no WT_* models; the WT baseline has a single replicate. "
                "Consider raising scoring.replicates."
            )
        for i, pdb in enumerate(wt_pdbs):
            try:
                score, detail, _ = self._score_pdb(pdb)
                output.wt.append(RawScore(self.name, 0, i, score, detail=detail, pdb=pdb.name))
            except Exception as exc:  # noqa: BLE001 - keep the whole run alive
                output.failures.append({"mutant_id": 0, "label": "WT", "stage": "AnalyseComplex",
                                        "pdb": pdb.name, "reason": str(exc)})
                self.logger.error("WT scoring failed (%s): %s", pdb.name, exc)

        tasks: List[Tuple[int, int, Path]] = []
        for model_id, pdbs in build.model_map.items():
            for pdb in pdbs:
                run_match = _RUN_RE.search(pdb.name)
                run_id = int(run_match.group(2)) if run_match and run_match.group(2) else 0
                tasks.append((model_id, run_id, pdb))

        def work(task: Tuple[int, int, Path]) -> RawScore:
            model_id, run_id, pdb = task
            score, detail, _ = self._score_pdb(pdb)
            return RawScore(self.name, model_id, run_id, score, detail=detail, pdb=pdb.name)

        workers = max(1, min(self.cfg.scoring.workers, len(tasks)))
        self.logger.info("FoldX: scoring %d mutant models on %d workers", len(tasks), workers)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(work, t): t for t in tasks}
            for future in concurrent.futures.as_completed(futures):
                model_id, run_id, pdb = futures[future]
                try:
                    output.raw.append(future.result())
                except Exception as exc:  # noqa: BLE001
                    output.failures.append({
                        "mutant_id": model_id,
                        "label": build.combos.get(model_id).label if model_id in build.combos else "?",
                        "stage": "AnalyseComplex",
                        "pdb": pdb.name,
                        "reason": str(exc),
                    })
                    self.logger.error("AnalyseComplex failed for %s: %s", pdb.name, exc)
        return output
