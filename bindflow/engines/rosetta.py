"""Rosetta interface ΔΔG engine.

Only InterfaceAnalyzer is used for the reported score.  The original
``ddg_monomer`` path was removed because it is a monomer-stability protocol and
was being run on an already-mutated structure (which makes ΔΔG ≈ 0 by
construction).  Mutants are built with RosettaScripts (MutateResidue +
PackRotamersMover) and relaxed before scoring.
"""

from __future__ import annotations

import concurrent.futures
import glob
import logging
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from ..config import Config
from ..consensus import Combination
from ..errors import ConfigError, ExternalToolError
from ..structure import Structure, mutations_applied
from .base import Engine, EngineOutput, RawScore
from .common import ensure_executable, run_command

AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}

_SCORE_HEADER = "SCORE:"


def parse_interface_score(path: Path) -> float:
    """Extract dG_separated from an InterfaceAnalyzer scorefile."""
    header: Optional[List[str]] = None
    data: Optional[List[str]] = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(_SCORE_HEADER):
                continue
            tokens = line.split()[1:]
            if header is None:
                header = tokens
            else:
                data = tokens
                break
    if header is None or data is None:
        raise ValueError(f"No SCORE header/data pair in {path}")
    if len(header) != len(data):
        raise ValueError(f"SCORE header/data length mismatch in {path}")
    row = dict(zip(header, data))
    for key in ("dG_separated", "dG_separated/dSASAx100", "dG"):
        if key in row:
            return float(row[key])
    raise ValueError(f"dG_separated not found in {path}; columns: {header}")


class RosettaEngine(Engine):
    name = "rosetta"

    def __init__(self, cfg: Config, run_dir: Path, structure: Structure,
                 logger: logging.Logger, dry_run: bool = False):
        super().__init__(cfg, run_dir, structure, logger, dry_run)
        if dry_run:
            self.rosetta_bin = Path(cfg.tools.rosetta_bin) if cfg.tools.rosetta_bin else Path("rosetta")
        else:
            self.rosetta_bin = ensure_executable(cfg.tools.rosetta_bin, "Rosetta bin directory")
        self.repeats = int(cfg.scoring.rosetta.get("repeats") or cfg.scoring.replicates)
        self.chain = cfg.scoring.rosetta.get("chain")
        self.frozen = set(int(x) for x in (cfg.scoring.rosetta.get("frozen_positions") or []))
        self.params: Optional[Path] = None
        self.wt_pdb: Optional[Path] = None
        self.extra_res_fa: Optional[Path] = None
        self.prep_dir = self.work_dir / "prep"
        self.prep_dir.mkdir(parents=True, exist_ok=True)
        self.log_path = self.run_dir / "logs" / "rosetta.log"
        self._interface: Optional[str] = None
        self.wt_structure = None

    # ------------------------------------------------------------------
    def _exe(self, base: str) -> Path:
        candidates = [
            Path(self.rosetta_bin) / f"{base}.default.linuxgccrelease",
            Path(self.rosetta_bin) / f"{base}.linuxgccrelease",
            Path(self.rosetta_bin) / base,
        ]
        for p in candidates:
            if p.exists():
                return p
        raise ExternalToolError(f"Rosetta executable {base} not found under {self.rosetta_bin}")

    def _molfile_script(self) -> Path:
        configured = self.cfg.tools.rosetta_python_scripts
        candidates = []
        if configured:
            candidates.append(Path(configured) / "molfile_to_params.py")
        candidates.extend([
            Path(self.rosetta_bin).parent / "scripts" / "python" / "public" / "molfile_to_params.py",
            Path(self.rosetta_bin).parent.parent / "scripts" / "python" / "public" / "molfile_to_params.py",
        ])
        for p in candidates:
            if p.exists():
                return p
        raise ExternalToolError(
            "molfile_to_params.py not found. Set tools.rosetta_python_scripts or "
            "tools.rosetta_bin correctly."
        )

    def _prepare_params(self) -> Optional[Path]:
        explicit = self.cfg.scoring.rosetta.get("extra_res_fa")
        if explicit:
            p = Path(explicit)
            if p.exists():
                return p
            raise ExternalToolError(f"rosetta.extra_res_fa not found: {p}")
        mol2 = self.cfg.inputs.ligand_mol2
        if mol2 is None:
            if self.structure.has_het:
                self.logger.warning(
                    "Structure contains hetero residues but no ligand_mol2/extra_res_fa was "
                    "provided; Rosetta may drop them."
                )
            return None
        mol2 = Path(mol2)
        if not mol2.exists():
            raise ExternalToolError(f"ligand_mol2 not found: {mol2}")
        params_dir = self.prep_dir / "params"
        params_dir.mkdir(exist_ok=True)
        name = mol2.stem
        existing = list(params_dir.glob(f"{name}*.params"))
        if existing:
            return existing[0]
        if self.dry_run:
            self.logger.info("[dry-run] molfile_to_params.py %s", mol2)
            return params_dir / f"{name}.params"
        script = self._molfile_script()
        run_command(["python3", str(script), str(mol2), f"--name={name}"],
                    cwd=params_dir, log_path=self.log_dir / "molfile_to_params.log")
        generated = list(params_dir.glob(f"{name}*.params")) or list(params_dir.glob("*.params"))
        if not generated:
            raise ExternalToolError(f"molfile_to_params.py produced no params under {params_dir}")
        return generated[0]

    def _prepare_wt(self) -> Path:
        explicit = self.cfg.scoring.rosetta.get("wt_relaxed_pdb")
        if explicit:
            p = Path(explicit)
            if not p.exists():
                raise ExternalToolError(f"rosetta.wt_relaxed_pdb not found: {p}")
            return p
        relaxed_dir = self.prep_dir / "relaxed"
        relaxed_dir.mkdir(exist_ok=True)
        raw = Path(self.cfg.inputs.complex_pdb)
        base = raw.stem
        expected = relaxed_dir / f"{base}_relaxed_0001.pdb"
        if expected.exists():
            return expected
        if self.dry_run:
            self.logger.info("[dry-run] Rosetta relax %s", raw)
            return expected
        cmd = [
            self._exe("relax"), "-s", str(raw),
            "-out:path:all", str(relaxed_dir),
            "-out:suffix", "_relaxed", "-nstruct", "1", "-overwrite",
        ]
        if self.extra_res_fa:
            cmd += ["-extra_res_fa", str(self.extra_res_fa)]
        if bool(self.cfg.scoring.rosetta.get("ignore_unrecognized_res", True)):
            cmd += ["-ignore_unrecognized_res", "true"]
        run_command(cmd, cwd=self.prep_dir, log_path=self.log_dir / "rosetta_relax_wt.log",
                    env={"OMP_NUM_THREADS": "1"})
        found = sorted(glob.glob(str(relaxed_dir / "*_relaxed_0001.pdb")))
        if not found:
            raise ExternalToolError(f"Rosetta relax did not produce a PDB under {relaxed_dir}")
        return Path(found[0])

    # ------------------------------------------------------------------
    def _target_chain(self, combinations: Sequence[Combination]) -> str:
        chains = set()
        for combo in combinations:
            for chain, _, _, _, _ in combo.mutations:
                chains.add(chain)
        if self.chain:
            return str(self.chain)
        if len(chains) == 1:
            return next(iter(chains))
        raise ConfigError(
            f"Rosetta mutations span chains {sorted(chains)}; set scoring.rosetta.chain "
            "to a single target chain."
        )

    def _infer_interface(self, target_chain: str) -> str:
        if self.cfg.scoring.rosetta.get("interface"):
            return str(self.cfg.scoring.rosetta["interface"])
        others = [c for c in self.structure.chains if c != target_chain]
        if len(others) == 1:
            return f"{others[0]}_{target_chain}"
        if len(others) > 1:
            self.logger.warning(
                "Multiple partner chains %s; defaulting interface to %s_%s. "
                "Set scoring.rosetta.interface explicitly.", others, others[0], target_chain
            )
            return f"{others[0]}_{target_chain}"
        raise ConfigError("Cannot infer a two-chain interface; set scoring.rosetta.interface.")

    def _mutant_xml(self, combo: Combination, mut_dir: Path) -> Path:
        movers = []
        adds = []
        for i, (chain, pos, icode, wt, mut) in enumerate(combo.mutations, 1):
            name = f"mut_{i}"
            if chain not in AA3 or mut not in AA3:
                raise ConfigError(f"Unsupported mutation {wt}{chain}{pos}{mut}")
            movers.append(f'    <MutateResidue name="{name}" target="{pos}{chain}" new_res="{AA3[mut]}" />')
            adds.append(f'    <Add mover="{name}" />')
        xml = f"""<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref2015" weights="{self.cfg.scoring.rosetta.get('score_function', 'ref2015')}" />
  </SCOREFXNS>
  <TASKOPERATIONS>
    <ReadResfile filename="resfile.txt" name="resfile" />
  </TASKOPERATIONS>
  <MOVERS>
{chr(10).join(movers)}
    <PackRotamersMover name="pack" scorefxn="ref2015" task_operations="resfile" />
  </MOVERS>
  <PROTOCOLS>
{chr(10).join(adds)}
    <Add mover="pack" />
  </PROTOCOLS>
  <OUTPUT scorefxn="ref2015" />
</ROSETTASCRIPTS>
"""
        path = mut_dir / "mutate.xml"
        path.write_text(xml, encoding="utf-8")
        resfile = mut_dir / "resfile.txt"
        lines = ["start"]
        mutated = {(chain, pos, icode) for chain, pos, icode, _, _ in combo.mutations}
        for chain, pos, icode, wt, mut in combo.mutations:
            lines.append(f"{pos}{icode} {chain} PIKAA {mut}")
        # Rosetta's PackerTask repacks every residue by default; explicitly fix
        # everything else so the reported ΔΔG isolates the designed mutation
        # instead of a global repack that also differs between reruns.
        for chain in self.structure.chains:
            for res in self.structure.residues[chain]:
                if (chain, res.resseq, res.icode) not in mutated:
                    lines.append(f"{res.resseq}{res.icode} {chain} NATRO")
        resfile.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def _build_mutant(self, combo: Combination) -> Tuple[Path, List[str]]:
        mut_dir = self.work_dir / "mutants" / f"mut_{combo.mutant_id:04d}"
        mut_dir.mkdir(parents=True, exist_ok=True)
        xml = self._mutant_xml(combo, mut_dir)
        cmd = [
            self._exe("rosetta_scripts"), "-s", str(self.wt_pdb),
            "-parser:protocol", str(xml),
            "-out:path:all", str(mut_dir), "-nstruct", "1", "-overwrite",
            "-ex1", "-ex2",
        ]
        if self.extra_res_fa:
            cmd += ["-extra_res_fa", str(self.extra_res_fa)]
        if bool(self.cfg.scoring.rosetta.get("ignore_unrecognized_res", True)):
            cmd += ["-ignore_unrecognized_res", "true"]
        run_command(cmd, cwd=mut_dir, log_path=self.log_dir / f"rosetta_mut_{combo.mutant_id:04d}.log",
                    env={"OMP_NUM_THREADS": "1"})
        pdbs = sorted(glob.glob(str(mut_dir / "*_0001.pdb")))
        if not pdbs:
            raise ExternalToolError(f"RosettaScripts produced no PDB for {combo.label}")
        mutant = Path(pdbs[0])
        problems = mutations_applied(mutant, combo.mutations)
        if problems:
            raise ExternalToolError(f"Mutation not applied for {combo.label}: {'; '.join(problems)}")

        if not bool(self.cfg.scoring.rosetta.get("relax", True)):
            return mutant, []
        relax_cmd = [
            self._exe("relax"), "-s", str(mutant),
            "-out:path:all", str(mut_dir), "-out:suffix", "_relaxed",
            "-nstruct", "1", "-overwrite",
        ]
        if self.extra_res_fa:
            relax_cmd += ["-extra_res_fa", str(self.extra_res_fa)]
        if bool(self.cfg.scoring.rosetta.get("ignore_unrecognized_res", True)):
            relax_cmd += ["-ignore_unrecognized_res", "true"]
        try:
            run_command(relax_cmd, cwd=mut_dir,
                        log_path=self.log_dir / f"rosetta_relax_{combo.mutant_id:04d}.log",
                        env={"OMP_NUM_THREADS": "1"})
        except ExternalToolError as exc:
            self.logger.warning("Relax failed for %s; using the packed model: %s", combo.label, exc)
            return mutant, [f"relax failed: {exc}"]
        relaxed = sorted(glob.glob(str(mut_dir / "*_relaxed_0001.pdb")))
        return (Path(relaxed[0]) if relaxed else mutant), ([] if relaxed else ["relaxed PDB missing"])

    def _score_interface(self, pdb: Path, label: str) -> float:
        score_file = self.work_dir / "scores" / f"{label}_{os.getpid()}.sc"
        score_file.parent.mkdir(exist_ok=True)
        cmd = [
            self._exe("InterfaceAnalyzer"), "-s", str(pdb),
            "-interface", self._interface,
            "-out:file:scorefile", str(score_file),
            "-pack_separated", "true" if self.cfg.scoring.rosetta.get("pack_separated", True) else "false",
            "-ex1", "-ex2", "-ignore_waters", "-overwrite",
        ]
        if self.extra_res_fa:
            cmd += ["-extra_res_fa", str(self.extra_res_fa)]
        if bool(self.cfg.scoring.rosetta.get("ignore_unrecognized_res", True)):
            cmd += ["-ignore_unrecognized_res", "true"]
        run_command(cmd, cwd=self.work_dir, log_path=self.log_dir / f"rosetta_ia_{label}.log",
                    env={"OMP_NUM_THREADS": "1"})
        if not score_file.exists():
            raise ExternalToolError(f"InterfaceAnalyzer produced no scorefile for {pdb.name}")
        return parse_interface_score(score_file)

    # ------------------------------------------------------------------
    def run(self, combinations: Sequence[Combination]) -> EngineOutput:
        target_chain = self._target_chain(combinations)
        self.extra_res_fa = self._prepare_params()
        self.wt_pdb = self._prepare_wt()
        self._interface = self._infer_interface(target_chain)
        try:
            self.wt_structure = Structure.from_pdb(self.wt_pdb)
            for chain in self.wt_structure.chains:
                if chain in self.structure.chains and \
                        self.wt_structure.sequence(chain) != self.structure.sequence(chain):
                    self.logger.warning(
                        "WT relaxed structure chain %s differs from the input structure; "
                        "ΔΔG uses the relaxed structure, so check that the numbering still matches.",
                        chain,
                    )
        except Exception as exc:  # noqa: BLE001
            self.wt_structure = None
            self.logger.warning("Could not parse WT structure %s: %s", self.wt_pdb, exc)
        if self.dry_run:
            self.logger.info("[dry-run] Rosetta would build %d mutants and score interface %s",
                             len(combinations), self._interface)
            return EngineOutput(metadata={"dry_run": True, "interface": self._interface,
                                          "wt_pdb": str(self.wt_pdb)})

        output = EngineOutput(metadata={
            "interface": self._interface,
            "target_chain": target_chain,
            "wt_pdb": str(self.wt_pdb),
            "extra_res_fa": str(self.extra_res_fa) if self.extra_res_fa else None,
            "protocol": "InterfaceAnalyzer",
        })
        if not bool(self.cfg.scoring.rosetta.get("relax", True)):
            self.logger.warning(
                "scoring.rosetta.relax=false: mutants are packed but not relaxed while the "
                "WT baseline is relaxed. Use this mode for screening only; enable relax for "
                "publication-grade ΔΔG values."
            )

        for i in range(self.cfg.scoring.wt_replicates):
            try:
                score = self._score_interface(self.wt_pdb, f"WT_{i}")
                output.wt.append(RawScore(self.name, 0, i, score, pdb=self.wt_pdb.name))
            except Exception as exc:  # noqa: BLE001
                output.failures.append({"mutant_id": 0, "label": "WT", "stage": "InterfaceAnalyzer",
                                        "reason": str(exc)})
                self.logger.error("WT InterfaceAnalyzer failed: %s", exc)

        def work(combo: Combination) -> Tuple[List[RawScore], List[dict]]:
            rows: List[RawScore] = []
            failures: List[dict] = []
            if any(pos in self.frozen for _, pos, _, _, _ in combo.mutations):
                failures.append({"mutant_id": combo.mutant_id, "label": combo.label,
                                 "stage": "target_check", "reason": "mutation hits a frozen position"})
                return rows, failures
            if self.wt_structure is not None:
                for chain, pos, icode, wt, _ in combo.mutations:
                    res = self.wt_structure.residue_at(chain, pos, icode)
                    if res is None or res.one_letter != wt:
                        found = "missing" if res is None else res.one_letter
                        failures.append({
                            "mutant_id": combo.mutant_id, "label": combo.label,
                            "stage": "wt_validation",
                            "reason": f"{chain}{pos}{icode}: WT relaxed structure has {found}, expected {wt}",
                        })
                        return rows, failures
            try:
                pdb, warnings = self._build_mutant(combo)
            except Exception as exc:  # noqa: BLE001
                failures.append({"mutant_id": combo.mutant_id, "label": combo.label,
                                 "stage": "build_mutant", "reason": str(exc)})
                return rows, failures
            for warn in warnings:
                self.logger.warning("%s: %s", combo.label, warn)
            for i in range(self.repeats):
                try:
                    score = self._score_interface(pdb, f"mut_{combo.mutant_id:04d}_{i}")
                    rows.append(RawScore(self.name, combo.mutant_id, i, score, pdb=pdb.name))
                except Exception as exc:  # noqa: BLE001
                    failures.append({"mutant_id": combo.mutant_id, "label": combo.label,
                                     "stage": "InterfaceAnalyzer", "reason": str(exc)})
            return rows, failures

        workers = max(1, min(self.cfg.scoring.workers, len(combinations)))
        self.logger.info("Rosetta: building/scoring %d mutants on %d workers (repeats=%d)",
                         len(combinations), workers, self.repeats)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(work, c): c for c in combinations}
            for future in concurrent.futures.as_completed(futures):
                combo = futures[future]
                try:
                    rows, failures = future.result()
                    output.raw.extend(rows)
                    output.failures.extend(failures)
                except Exception as exc:  # noqa: BLE001
                    output.failures.append({"mutant_id": combo.mutant_id, "label": combo.label,
                                            "stage": "rosetta", "reason": str(exc)})
                    self.logger.error("Rosetta task failed for %s: %s", combo.label, exc)
        return output
