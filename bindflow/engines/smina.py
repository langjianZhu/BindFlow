"""FoldX-modelled mutants scored with smina.

FoldX strips non-standard residues.  That is acceptable here only because the
mutant side chains are rebuilt from the apo structure and the ligand is then
re-docked/re-minimised into each mutant with flexible mutated side chains
(``--flexres``).  The limitation is logged and should be stated in any methods
section.
"""

from __future__ import annotations

import concurrent.futures
import logging
import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ..config import Config
from ..consensus import Combination
from ..errors import ExternalToolError
from ..structure import Structure, count_hydrogens, mutations_applied, strip_hetatm
from .base import Engine, EngineOutput, RawScore
from .common import ensure_executable, run_command
from .foldx_model import FoldXModeler, ModelBuild

_RUN_RE = re.compile(r"Repair_(\d+)(?:_(\d+))?\.pdb$")


def parse_affinity(stdout: str) -> Optional[float]:
    """Read smina's minimised affinity (preferred) or the initial affinity."""
    minimized: Optional[float] = None
    initial: Optional[float] = None
    for line in stdout.splitlines():
        if "minimizedAffinity:" in line:
            m = re.search(r"minimizedAffinity:\s*(-?\d+(?:\.\d+)?)", line)
            if m:
                minimized = float(m.group(1))
        elif "Affinity:" in line:
            m = re.search(r"Affinity:\s*(-?\d+(?:\.\d+)?)", line)
            if m:
                initial = float(m.group(1))
    return minimized if minimized is not None else initial


class SminaEngine(Engine):
    name = "smina"

    def __init__(self, cfg: Config, run_dir: Path, structure: Structure,
                 logger: logging.Logger, dry_run: bool = False):
        super().__init__(cfg, run_dir, structure, logger, dry_run)
        if dry_run:
            self.smina_bin = Path(cfg.tools.smina_bin) if cfg.tools.smina_bin else Path("smina")
        else:
            self.smina_bin = ensure_executable(cfg.tools.smina_bin, "smina binary")
        self.modeler = FoldXModeler(cfg, self.work_dir, structure, logger, dry_run)
        self.ligand_pdb = Path(cfg.inputs.ligand_pdb) if cfg.inputs.ligand_pdb else None
        if self.ligand_pdb is None or not self.ligand_pdb.exists():
            raise ExternalToolError(f"Ligand file not found: {self.ligand_pdb}")
        self.receptors = self.work_dir / "receptors"
        self.receptors.mkdir(exist_ok=True)
        self.smina_cfg = cfg.scoring.smina

    # ------------------------------------------------------------------
    def _prepare_ligand(self) -> Path:
        """Return a ligand PDB; add hydrogens with obabel when available."""
        ligand = self.ligand_pdb
        n_h = count_hydrogens(ligand)
        if n_h > 0:
            return ligand
        if self.dry_run:
            self.logger.info("[dry-run] would protonate ligand %s with obabel", ligand)
            return ligand
        mode = str(self.smina_cfg.get("protonate", "auto")).lower()
        if mode == "off":
            self.logger.warning("Ligand has no hydrogens and protonation is off; smina scores may be poor.")
            return ligand
        obabel = shutil.which("obabel")
        if obabel is None:
            self.logger.warning(
                "Ligand %s has no hydrogens and obabel is not available; "
                "smina will score an unprotonated ligand.", ligand
            )
            return ligand
        protonated = self.work_dir / f"{ligand.stem}_protonated.pdb"
        if not protonated.exists():
            run_command([obabel, str(ligand), "-O", str(protonated), "-h"],
                        cwd=self.work_dir, log_path=self.log_dir / "obabel.log")
        return protonated

    def _prepare_receptor(self, pdb: Path, label: str) -> Path:
        keep = self.smina_cfg.get("keep_het") or []
        out = self.receptors / f"{label}.pdb"
        if keep:
            strip_hetatm(pdb, out, remove_resnames=self.structure.het_resnames,
                         remove_all=False, keep_resnames=keep)
        else:
            strip_hetatm(pdb, out, remove_all=True)
        return out

    def _score(self, receptor: Path, ligand: Path, flex_residues: Sequence[Tuple[str, int, str]],
               seed: int) -> float:
        cmd = [
            self.smina_bin,
            "-r", str(receptor),
            "-l", str(ligand),
            "--local_only",
            "--seed", str(seed),
            "--cpu", "1",
            "--exhaustiveness", str(self.smina_cfg.get("exhaustiveness", 8)),
        ]
        if bool(self.smina_cfg.get("minimize", True)):
            cmd.append("--minimize")
        if flex_residues:
            flex = ",".join(f"{c}:{p}:{i}" if i else f"{c}:{p}" for c, p, i in flex_residues)
            cmd.extend(["--flexres", flex])
        log = self.log_dir / f"smina_{receptor.stem}_seed{seed}.log"
        result = run_command(cmd, cwd=self.work_dir, log_path=log,
                             env={"OMP_NUM_THREADS": "1"})
        affinity = parse_affinity(result.stdout)
        if affinity is None:
            raise ExternalToolError(
                f"smina did not report an affinity for {receptor.name}; see {log}"
            )
        return affinity

    # ------------------------------------------------------------------
    def run(self, combinations: Sequence[Combination]) -> EngineOutput:
        build: ModelBuild = self.modeler.prepare(combinations)
        ligand = self._prepare_ligand()
        if self.dry_run:
            self.logger.info("[dry-run] smina would score %d mutant receptors with %s",
                             sum(len(v) for v in build.model_map.values()), ligand)
            return EngineOutput(metadata={"dry_run": True, "work_dir": str(self.work_dir)})

        output = EngineOutput(metadata={
            "work_dir": str(self.work_dir),
            "ligand": str(ligand),
            "repaired_pdb": str(build.repaired_pdb),
            "foldx_ligand_warning": (
                "FoldX removes non-standard residues; mutant side chains are modelled "
                "apo and the ligand is re-minimised into each mutant."
                if build.ligand_resnames else None
            ),
        })
        output.failures.extend(build.failures)
        n_seeds = max(self.cfg.scoring.replicates, self.cfg.scoring.wt_replicates)
        all_seeds = [int(self.cfg.project.seed) + i for i in range(n_seeds)]
        seeds = all_seeds[: self.cfg.scoring.replicates]

        # WT control -----------------------------------------------------
        wt_receptor = self._prepare_receptor(build.repaired_pdb, "WT")
        for i, seed in enumerate(all_seeds[: self.cfg.scoring.wt_replicates]):
            try:
                score = self._score(wt_receptor, ligand, [], seed)
                output.wt.append(RawScore(self.name, 0, i, score, seed=seed, pdb=wt_receptor.name))
            except Exception as exc:  # noqa: BLE001
                output.failures.append({"mutant_id": 0, "label": "WT", "stage": "smina",
                                        "reason": str(exc)})
                self.logger.error("WT smina scoring failed: %s", exc)

        # Mutants --------------------------------------------------------
        tasks: List[Tuple[int, int, Path, Combination]] = []
        for model_id, pdbs in build.model_map.items():
            combo = build.combos[model_id]
            for pdb in pdbs:
                run_match = _RUN_RE.search(pdb.name)
                run_id = int(run_match.group(2)) if run_match and run_match.group(2) else 0
                tasks.append((model_id, run_id, pdb, combo))

        def work(task: Tuple[int, int, Path, Combination]) -> Tuple[List[RawScore], List[dict]]:
            model_id, run_id, pdb, combo = task
            rows: List[RawScore] = []
            failures: List[dict] = []
            # Glycine has no side chain; smina rejects it in --flexres.
            flex = [(c, p, i) for c, p, i, _, new in combo.mutations if new != "G"]
            receptor = self._prepare_receptor(pdb, f"mutant_{model_id}_{run_id}")
            for seed in seeds:
                try:
                    score = self._score(receptor, ligand, flex, seed)
                    rows.append(RawScore(self.name, model_id, run_id, score, seed=seed,
                                         pdb=receptor.name))
                except Exception as exc:  # noqa: BLE001
                    failures.append({"mutant_id": model_id, "label": combo.label,
                                     "stage": "smina", "pdb": pdb.name,
                                     "seed": seed, "reason": str(exc)})
            return rows, failures

        workers = max(1, min(self.cfg.scoring.workers, len(tasks)))
        self.logger.info("smina: scoring %d mutant models x %d seeds on %d workers",
                         len(tasks), len(seeds), workers)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(work, t): t for t in tasks}
            for future in concurrent.futures.as_completed(futures):
                task = futures[future]
                try:
                    rows, failures = future.result()
                    output.raw.extend(rows)
                    output.failures.extend(failures)
                except Exception as exc:  # noqa: BLE001
                    model_id, run_id, pdb, combo = task
                    output.failures.append({"mutant_id": model_id, "label": combo.label,
                                            "stage": "smina", "pdb": pdb.name,
                                            "reason": str(exc)})
                    self.logger.error("smina task failed for %s: %s", pdb.name, exc)
        return output
