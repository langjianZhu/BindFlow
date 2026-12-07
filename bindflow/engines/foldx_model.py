"""FoldX RepairPDB + BuildModel front-end shared by FoldX and smina scoring."""

from __future__ import annotations

import logging
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ..config import Config
from ..consensus import Combination
from ..errors import ConfigError, ExternalToolError
from ..structure import Structure, mutations_applied
from .common import ensure_executable, run_command

def classify_build_models(pdbs: Sequence[Path], repaired_stem: str) -> Tuple[Dict[int, List[Path]], List[Path]]:
    """Split FoldX BuildModel outputs into mutants and WT models.

    FoldX 5.1 names mutant models ``<input>_Repair_<model>_<run>.pdb`` and the
    true WT models ``WT_<input>_Repair_<model>_<run>.pdb``.  When the input is
    itself called ``WT.pdb`` both names start with ``WT_``, so the WT prefix must
    be exact; a broad ``WT_`` check silently discards every mutant.
    """
    wt_prefix = f"WT_{repaired_stem}"
    mutant_re = re.compile(rf"^{re.escape(repaired_stem)}_(\d+)(?:_(\d+))?\.pdb$")
    model_map: Dict[int, List[Path]] = {}
    wt_pdbs: List[Path] = []
    for pdb in pdbs:
        if pdb.name.startswith(wt_prefix):
            wt_pdbs.append(pdb)
            continue
        match = mutant_re.match(pdb.name)
        if match:
            model_map.setdefault(int(match.group(1)), []).append(pdb)
    return model_map, wt_pdbs


@dataclass
class ModelBuild:
    work_dir: Path
    repaired_pdb: Path
    mutants_dir: Path
    list_path: Path
    model_map: Dict[int, List[Path]] = field(default_factory=dict)
    wt_pdbs: List[Path] = field(default_factory=list)
    combos: Dict[int, Combination] = field(default_factory=dict)
    failures: List[Dict[str, object]] = field(default_factory=list)
    ligand_resnames: List[str] = field(default_factory=list)
    skipped: bool = False


class FoldXModeler:
    name = "foldx_model"

    def __init__(self, cfg: Config, work_dir: Path, structure: Structure,
                 logger: logging.Logger, dry_run: bool = False):
        self.cfg = cfg
        self.work_dir = Path(work_dir)
        self.structure = structure
        self.logger = logger
        self.dry_run = dry_run
        if dry_run:
            self.foldx_bin = Path(cfg.tools.foldx_bin) if cfg.tools.foldx_bin else Path("foldx")
        else:
            self.foldx_bin = ensure_executable(cfg.tools.foldx_bin, "FoldX binary")
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.log_path = self.work_dir.parent.parent / "logs" / "foldx_model.log"
        self.replicates = int(cfg.scoring.replicates)
        self.number_of_runs = int(cfg.scoring.foldx.get("number_of_runs") or self.replicates)

    # ------------------------------------------------------------------
    def prepare(self, combinations: Sequence[Combination]) -> ModelBuild:
        for combo in combinations:
            for chain, pos, icode, wt, mut in combo.mutations:
                if icode:
                    raise ConfigError(
                        f"FoldX cannot express insertion code {chain}{pos}{icode}; "
                        "choose another target or use the Rosetta engine."
                    )
        source = Path(self.cfg.inputs.complex_pdb)
        if source.suffix.lower() != ".pdb":
            raise ConfigError(f"FoldX requires a .pdb input, got {source}")

        # FoldX resolves --pdb relative to its working directory; keep the copy
        # next to individual_list.txt so RepairPDB and BuildModel see it.
        local_pdb = self.work_dir / source.name
        if not self.dry_run:
            shutil.copy2(source, local_pdb)
        base = local_pdb.stem
        repaired = self.work_dir / f"{base}_Repair.pdb"
        mutants_dir = self.work_dir / "mutants"
        list_path = self.work_dir / "individual_list.txt"
        expected_list = "".join(combo.foldx_line + "\n" for combo in combinations)
        previous_list = list_path.read_text(encoding="utf-8") if list_path.exists() else None
        with open(list_path, "w", encoding="utf-8") as fh:
            fh.write(expected_list)

        # BuildModel on a 500-residue complex can take hours.  Allow an explicit
        # reuse of an existing, identical BuildModel output (e.g. after a parser
        # fix or a crashed AnalyseComplex step).
        reuse_build = bool(self.cfg.scoring.foldx.get("reuse_build", False))
        existing_pdbs = sorted(mutants_dir.glob("*.pdb")) if mutants_dir.exists() else []
        can_reuse = (reuse_build and previous_list == expected_list and bool(existing_pdbs))

        if not self.dry_run and not can_reuse and mutants_dir.exists():
            # A fresh BuildModel must not mix models from an earlier list.
            shutil.rmtree(mutants_dir)
        mutants_dir.mkdir(parents=True, exist_ok=True)

        if self.dry_run:
            self.logger.info("[dry-run] FoldX RepairPDB %s", local_pdb.name)
            self.logger.info("[dry-run] FoldX BuildModel %s with %d mutants",
                             repaired.name, len(combinations))
            return ModelBuild(self.work_dir, repaired, mutants_dir, list_path,
                              combos={c.mutant_id: c for c in combinations}, skipped=True)

        # -- RepairPDB (reuse a previous repair if present) -------------
        if bool(self.cfg.scoring.foldx.get("repair", True)) and not repaired.exists():
            self.logger.info("FoldX: RepairPDB %s (this can take several minutes)", local_pdb.name)
            run_command([self.foldx_bin, "--command=RepairPDB", f"--pdb={local_pdb.name}"],
                        cwd=self.work_dir, log_path=self.log_path, timeout=None)
        if not repaired.exists():
            raise ExternalToolError(f"FoldX RepairPDB did not produce {repaired}")
        unrecognized = self.work_dir / "Unrecognized_molecules.txt"
        if unrecognized.exists():
            text = unrecognized.read_text(encoding="utf-8", errors="replace").strip()
            if text:
                unique = list(dict.fromkeys(line for line in text.splitlines() if line.strip()))
                preview = "; ".join(unique[:6])
                more = f" (+{len(unique) - 6} more)" if len(unique) > 6 else ""
                self.logger.warning(
                    "FoldX did not recognise %d hetero atom(s); non-standard residues may "
                    "be absent from the mutant models: %s%s",
                    len(unique), preview, more,
                )

        # -- BuildModel -------------------------------------------------
        if can_reuse:
            self.logger.info("FoldX: reusing %d existing BuildModel PDBs (individual_list unchanged)",
                             len(existing_pdbs))
        else:
            self.logger.info("FoldX: BuildModel %d combinations x %d run(s)",
                             len(combinations), self.number_of_runs)
            run_command([
                self.foldx_bin,
                "--command=BuildModel",
                f"--pdb={repaired.name}",
                "--mutant-file=individual_list.txt",
                f"--numberOfRuns={self.number_of_runs}",
                f"--output-dir={mutants_dir}",
            ], cwd=self.work_dir, log_path=self.log_path, timeout=None)

        build = ModelBuild(self.work_dir, repaired, mutants_dir, list_path,
                           combos={c.mutant_id: c for c in combinations})
        build.ligand_resnames = sorted(self.structure.het_resnames)
        model_map, wt_pdbs = classify_build_models(sorted(mutants_dir.glob("*.pdb")),
                                                   repaired.stem)
        build.wt_pdbs = wt_pdbs

        # Only score models whose mutated residue really carries the requested
        # substitution.  A failed BuildModel line must not enter the ranking
        # under a different model ID.
        valid_map: Dict[int, List[Path]] = {}
        for combo in combinations:
            pdbs = model_map.get(combo.mutant_id, [])
            if not pdbs:
                build.failures.append({
                    "mutant_id": combo.mutant_id,
                    "label": combo.label,
                    "stage": "BuildModel",
                    "reason": "no model PDB produced",
                })
                continue
            valid: List[Path] = []
            for pdb in pdbs:
                problems = mutations_applied(pdb, combo.mutations)
                if problems:
                    build.failures.append({
                        "mutant_id": combo.mutant_id,
                        "label": combo.label,
                        "stage": "mutation_validation",
                        "pdb": pdb.name,
                        "reason": "; ".join(problems),
                    })
                    self.logger.warning("Mutation validation failed for %s (%s): %s",
                                        combo.label, pdb.name, "; ".join(problems))
                else:
                    valid.append(pdb)
            if valid:
                valid_map[combo.mutant_id] = valid
        build.model_map = valid_map
        if not valid_map:
            raise ExternalToolError(
                f"FoldX BuildModel produced no valid mutant PDBs under {mutants_dir}. "
                f"See {self.log_path} and the validation failures."
            )
        self.logger.info("FoldX: %d valid mutant models for %d combinations; %d WT models",
                         sum(len(v) for v in valid_map.values()), len(valid_map), len(wt_pdbs))
        return build
