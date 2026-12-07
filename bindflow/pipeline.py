"""End-to-end orchestration for the three BindFlow modes."""

from __future__ import annotations

import csv
import json
import logging
import math
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set

from .config import Config
from .consensus import (
    Combination,
    ConsensusSite,
    build_consensus_sites,
    generate_combinations,
    validate_combinations,
)
from .engines.base import EngineOutput, RawScore
from .engines.foldx import FoldXEngine
from .engines.rosetta import RosettaEngine
from .engines.smina import SminaEngine
from .errors import ConfigError, ExternalToolError, PreflightError
from .mpnn import MPNNResult, run_mpnn
from .provenance import StateStore, collect_manifest, copy_config, fingerprint
from .sequences import DesignRecord, Mutation, find_mpnn_fasta, parse_designs
from .stats import difference_summary, summarize
from .structure import Structure, Target, find_ligand_resnames, resolve_targets


def _write_csv(path: Path, rows: Sequence[Dict[str, object]], fieldnames: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _site_row(site: ConsensusSite) -> Dict[str, object]:
    return {
        "id": site.id,
        "symmetric": site.symmetric,
        "chains": "/".join(site.chains),
        "positions": "/".join(f"{c}{p}{i}" for c, p, i in site.positions),
        "label": site.display,
        "codes": ",".join(site.codes),
        "count": site.count,
        "frequency": round(site.frequency, 4),
    }


def _designed_chains(combo: Combination) -> List[str]:
    return list(dict.fromkeys(chain for chain, _, _, _, _ in combo.mutations))


def _mutant_sequence(structure: Structure, combo: Combination,
                     chains: Optional[Sequence[str]] = None) -> str:
    chains = list(chains) if chains else list(structure.chains)
    seqs = {chain: list(structure.sequence(chain)) for chain in chains}
    for chain, pos, icode, wt, mut in combo.mutations:
        if chain not in seqs:
            continue
        residues = structure.residues.get(chain, [])
        idx = next((i for i, r in enumerate(residues)
                    if r.resseq == pos and r.icode == icode), None)
        if idx is None:
            continue
        seqs[chain][idx] = mut
    return ":".join("".join(seqs[c]) for c in chains)


def _parse_pair_detail(detail: str) -> Dict[str, float]:
    """Parse a FoldX detail string such as ``'A:B=-23.200; A:C=-13.276'``."""
    pairs: Dict[str, float] = {}
    for part in (detail or "").split(";"):
        part = part.strip()
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        try:
            pairs[key.strip()] = float(value)
        except ValueError:
            continue
    return pairs


def _pair_values(rows: Sequence[RawScore]) -> Dict[str, List[float]]:
    out: Dict[str, List[float]] = {}
    for row in rows:
        for pair, value in _parse_pair_detail(row.detail).items():
            out.setdefault(pair, []).append(value)
    return out


def _pair_field(pair: str) -> str:
    return "pair_" + pair.replace(":", "_") + "_median"


class Pipeline:
    def __init__(
        self,
        cfg: Config,
        run_dir: Path,
        logger: logging.Logger,
        stages: Optional[Set[str]] = None,
        dry_run: bool = False,
        resume: bool = False,
        top_n: Optional[int] = None,
    ):
        self.cfg = cfg
        self.run_dir = Path(run_dir)
        self.logger = logger
        self.stages = stages or {"mpnn", "score", "report"}
        self.dry_run = dry_run
        self.resume = resume
        self.top_n = top_n or cfg.mpnn.top_n
        self.state = StateStore(self.run_dir)
        self.structure: Optional[Structure] = None
        self.targets: List[Target] = []
        self.designs: List[DesignRecord] = []
        self.mutation_sets: List[List[Mutation]] = []
        self.sites: List[ConsensusSite] = []
        self.combinations: List[Combination] = []
        self.warnings: List[str] = list(cfg.warnings)
        self.mpnn_result: Optional[MPNNResult] = None

    # ------------------------------------------------------------------
    def preflight(self) -> None:
        self.structure = Structure.from_pdb(self.cfg.inputs.complex_pdb)
        self.logger.info("Structure: %s | %s", self.cfg.inputs.complex_pdb, self.structure.describe())
        self.targets = resolve_targets(self.structure, self.cfg.mpnn.target_residues)
        self.logger.info("Targets (%d): %s", len(self.targets),
                         ", ".join(t.label for t in self.targets))
        if self.cfg.project.mode == "p2mol":
            ligand = self.cfg.inputs.ligand_pdb
            if ligand is None or not Path(ligand).exists():
                raise PreflightError(f"p2mol requires inputs.ligand_pdb; got {ligand}")
            names = find_ligand_resnames(self.structure, Path(ligand))
            if not names:
                self.warnings.append(
                    "No matching hetero residue name was found between the complex and the "
                    "ligand file; check inputs.ligand_pdb."
                )
            else:
                self.logger.info("Ligand hetero residues: %s", ", ".join(sorted(names)))
            if any(t.chain not in self.structure.chains for t in self.targets):
                raise PreflightError("A target chain is not present in the structure")
        if self.cfg.project.mode == "p2cyc":
            if self.cfg.inputs.ligand_mol2 and not Path(self.cfg.inputs.ligand_mol2).exists():
                raise PreflightError(f"ligand_mol2 not found: {self.cfg.inputs.ligand_mol2}")
            if self.cfg.scoring.engine == "rosetta" and self.cfg.tools.rosetta_bin is None:
                raise PreflightError("Rosetta bin directory is not configured")
        for warning in self.warnings:
            self.logger.warning(warning)

    # ------------------------------------------------------------------
    def _mpnn_fingerprint(self) -> str:
        return fingerprint([self.cfg.inputs.complex_pdb], {
            "mpnn": {
                "temperature": self.cfg.mpnn.temperature,
                "batch_size": self.cfg.mpnn.batch_size,
                "num_batches": self.cfg.mpnn.num_batches,
                "targets": [t.label for t in self.targets],
                "symmetry_pairs": self.cfg.mpnn.symmetry_pairs,
                "symmetry_weights": self.cfg.mpnn.symmetry_weights,
                "rank_by": self.cfg.mpnn.rank_by,
                "seed": self.cfg.mpnn.seed,
                "extra_args": self.cfg.mpnn.extra_args,
            }
        })

    def run_mpnn_stage(self) -> None:
        fp = self._mpnn_fingerprint()
        if self.resume and self.state.is_done("mpnn", fp):
            self.logger.info("MPNN stage already complete; reusing outputs.")
        else:
            self.mpnn_result = run_mpnn(self.cfg, self.run_dir, self.targets,
                                        self.logger, self.dry_run)
            if self.dry_run:
                return
            self.state.mark("mpnn", fp, {"fasta": str(self.mpnn_result.fasta_path)})
        self._load_designs()

    def _load_designs(self) -> None:
        assert self.structure is not None
        seqs_dir = self.run_dir / "01_mpnn" / "ligandmpnn" / "seqs"
        fasta = find_mpnn_fasta(seqs_dir)
        self.designs, _, self.mutation_sets = parse_designs(
            fasta, self.structure, self.cfg.mpnn.rank_by
        )
        self.logger.info("Loaded %d designs", len(self.designs))

    # ------------------------------------------------------------------
    def build_plan(self) -> None:
        assert self.structure is not None
        self.sites, warnings = build_consensus_sites(
            self.mutation_sets,
            threshold=self.cfg.consensus.threshold,
            min_count=self.cfg.consensus.min_count,
            max_sites=self.cfg.consensus.max_sites,
            symmetry_pairs=self.cfg.mpnn.symmetry_pairs,
            enforce_symmetry=self.cfg.consensus.enforce_symmetry,
        )
        self.warnings.extend(warnings)
        for warning in warnings:
            self.logger.warning(warning)
        site_csv = self.run_dir / "01_mpnn" / "consensus.csv"
        _write_csv(site_csv, [_site_row(s) for s in self.sites],
                   ["id", "symmetric", "chains", "positions", "label", "codes", "count", "frequency"])
        self.logger.info("Consensus sites: %d (saved to %s)", len(self.sites), site_csv)
        plan_csv = self.run_dir / "02_scoring" / "mutants_plan.csv"
        plan_fields = ["mutant_id", "label", "n_sites", "codes", "residues",
                       "designed_chains", "designed_sequence", "full_sequence"]
        if not self.sites and not self.cfg.consensus.custom_mutants:
            self.combinations = []
            _write_csv(plan_csv, [], plan_fields)
            self.logger.warning(
                "No consensus sites passed the filters. Inspect %s, then lower "
                "consensus.threshold/min_count, raise MPNN diversity, or set "
                "consensus.enforce_symmetry=false; scoring is skipped until then.",
                site_csv,
            )
            return
        self.combinations, combo_warnings = generate_combinations(
            self.sites,
            max_length=self.cfg.consensus.max_combinations,
            max_mutants=self.cfg.consensus.max_mutants,
            custom_mutants=self.cfg.consensus.custom_mutants,
        )
        self.warnings.extend(combo_warnings)
        problems = validate_combinations(self.combinations, self.structure)
        if problems:
            raise ConfigError("Mutation/structure mismatch:\n  - " + "\n  - ".join(problems[:50]))
        _write_csv(plan_csv, [
            {
                "mutant_id": c.mutant_id,
                "label": c.label,
                "n_sites": len(c.codes),
                "codes": ",".join(c.codes),
                "residues": ";".join(f"{ch}{p}{i}" for ch, p, i, _, _ in c.mutations),
                "designed_chains": "".join(_designed_chains(c)),
                "designed_sequence": _mutant_sequence(self.structure, c, _designed_chains(c)),
                "full_sequence": _mutant_sequence(self.structure, c),
            }
            for c in self.combinations
        ], plan_fields)
        self.logger.info("Mutant combinations: %d (saved to %s)", len(self.combinations), plan_csv)

    # ------------------------------------------------------------------
    def _score_fingerprint(self) -> str:
        return fingerprint([self.cfg.inputs.complex_pdb, self.cfg.inputs.ligand_pdb,
                            self.cfg.inputs.ligand_mol2], {
            "engine": self.cfg.scoring.engine,
            "mutants": [c.label for c in self.combinations],
            "replicates": self.cfg.scoring.replicates,
            "wt_replicates": self.cfg.scoring.wt_replicates,
            "statistic": self.cfg.scoring.statistic,
            "foldx": self.cfg.scoring.foldx,
            "smina": self.cfg.scoring.smina,
            "rosetta": self.cfg.scoring.rosetta,
        })

    def _make_engine(self):
        assert self.structure is not None
        engines = {"foldx": FoldXEngine, "smina": SminaEngine, "rosetta": RosettaEngine}
        if self.cfg.scoring.engine not in engines:
            raise ConfigError(f"Unsupported scoring engine: {self.cfg.scoring.engine}")
        return engines[self.cfg.scoring.engine](
            self.cfg, self.run_dir, self.structure, self.logger, self.dry_run
        )

    def run_scoring_stage(self) -> None:
        if self.cfg.scoring.engine == "none":
            self.logger.info("Scoring engine is 'none'; MPNN results are the final output.")
            return
        if not self.combinations:
            raise ConfigError(
                "No mutant combinations to score. Inspect 01_mpnn/consensus.csv, then "
                "lower consensus.threshold/min_count, raise MPNN diversity, set "
                "consensus.enforce_symmetry=false, or provide consensus.custom_mutants."
            )
        fp = self._score_fingerprint()
        if self.resume and self.state.is_done("score", fp):
            self.logger.info("Scoring stage already complete; reusing outputs.")
            return
        engine = self._make_engine()
        self.logger.info("Scoring with %s (%d mutants, %d replicates)",
                         engine.name, len(self.combinations), self.cfg.scoring.replicates)
        result = engine.run(self.combinations)
        if self.dry_run:
            return
        self._write_engine_output(result)
        self._aggregate(result)
        self.state.mark("score", fp, {
            "raw_scores": str(self.run_dir / "02_scoring" / "raw_scores.csv"),
            "final_ranking": str(self.run_dir / "02_scoring" / "final_ranking.csv"),
        })

    def _write_engine_output(self, result: EngineOutput) -> None:
        scoring = self.run_dir / "02_scoring"
        _write_csv(scoring / "raw_scores.csv",
                   [r.to_dict() for r in result.raw],
                   ["engine", "mutant_id", "run_id", "score", "status", "detail", "seed", "pdb"])
        _write_csv(scoring / "wt_scores.csv",
                   [r.to_dict() for r in result.wt],
                   ["engine", "mutant_id", "run_id", "score", "status", "detail", "seed", "pdb"])
        _write_csv(scoring / "failures.csv",
                   [dict(f) for f in result.failures],
                   ["mutant_id", "label", "stage", "pdb", "seed", "reason"])
        with open(scoring / "engine_metadata.json", "w", encoding="utf-8") as fh:
            json.dump(result.metadata, fh, indent=2)
        self.engine_output = result

    def _aggregate(self, result: EngineOutput) -> None:
        scoring = self.run_dir / "02_scoring"
        wt_values = [r.score for r in result.wt if r.score is not None]
        wt_summary = summarize(wt_values)
        all_pairs = sorted(set(_pair_values(result.wt)) | set(_pair_values(result.raw)))
        pair_fields = [_pair_field(pair) for pair in all_pairs]
        wt_pairs = _pair_values(result.wt)
        for pair, field in zip(all_pairs, pair_fields):
            pair_summary = summarize(wt_pairs.get(pair, []))
            wt_summary[field] = pair_summary["median"]
        wt_summary.update({
            "engine": result.raw[0].engine if result.raw else self.cfg.scoring.engine,
            "values": ";".join(f"{v:.4f}" for v in wt_values),
        })
        _write_csv(scoring / "wt_summary.csv", [wt_summary],
                   ["engine", "n", "median", "mean", "sd", "min", "max", "values"] + pair_fields)
        if not wt_values:
            self.warnings.append(
                "No WT control score was produced; ddG values cannot be computed."
            )

        by_mutant: Dict[int, List[RawScore]] = {}
        for row in result.raw:
            if row.score is not None:
                by_mutant.setdefault(row.mutant_id, []).append(row)

        rows: List[Dict[str, object]] = []
        for combo in self.combinations:
            values = [r.score for r in by_mutant.get(combo.mutant_id, []) if r.score is not None]
            summary = summarize(values)
            diff = difference_summary(values, wt_values, self.cfg.scoring.statistic,
                                      seed=self.cfg.project.seed)
            row = {
                "mutant_id": combo.mutant_id,
                "mutations": combo.label,
                "n_runs": summary["n"],
                "score_median": summary["median"],
                "score_mean": summary["mean"],
                "score_sd": summary["sd"],
                "score_min": summary["min"],
                "score_max": summary["max"],
                "mut_stat": diff["mut_stat"],
                "wt_stat": diff["wt_stat"],
                "ddg": diff["ddg"],
                "ddg_ci_low": diff["ddg_ci_low"],
                "ddg_ci_high": diff["ddg_ci_high"],
                "n_wt": diff["n_wt"],
                "engine": self.cfg.scoring.engine,
                "designed_chains": "".join(_designed_chains(combo)),
                "designed_sequence": (_mutant_sequence(self.structure, combo, _designed_chains(combo))
                                      if self.structure else ""),
                "full_sequence": _mutant_sequence(self.structure, combo) if self.structure else "",
            }
            mut_pair_values = _pair_values(by_mutant.get(combo.mutant_id, []))
            for pair, field in zip(all_pairs, pair_fields):
                row[field] = summarize(mut_pair_values.get(pair, []))["median"]
            rows.append(row)

        rows.sort(key=lambda r: (r["ddg"] is None, r["ddg"] if r["ddg"] is not None else math.inf))
        for rank, row in enumerate(rows, 1):
            row["rank"] = rank
        fields = ["rank", "mutant_id", "mutations", "n_runs", "score_median", "score_mean",
                  "score_sd", "score_min", "score_max", "mut_stat", "wt_stat", "ddg",
                  "ddg_ci_low", "ddg_ci_high", "n_wt", "engine",
                  "designed_chains", "designed_sequence", "full_sequence"] + pair_fields
        _write_csv(scoring / "final_ranking.csv", rows, fields)

        top = rows[: self.top_n]
        _write_csv(scoring / "candidates_for_wetlab.csv", top, fields)
        summary = {
            "engine": self.cfg.scoring.engine,
            "n_mutants_planned": len(self.combinations),
            "n_mutants_scored": len(rows),
            "n_failures": len(result.failures),
            "wt": wt_summary,
            "statistic": self.cfg.scoring.statistic,
            "top_mutant": rows[0]["mutations"] if rows else None,
            "top_ddg": rows[0]["ddg"] if rows else None,
            "warnings": self.warnings,
        }
        with open(scoring / "run_summary.json", "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2)
        if rows:
            self.logger.info("Top candidate: %s (ddG=%s, n=%s)",
                             rows[0]["mutations"], rows[0]["ddg"], rows[0]["n_runs"])
        else:
            self.warnings.append("No mutant was scored successfully.")
            self.logger.error("No mutant was scored successfully; see failures.csv")

    # ------------------------------------------------------------------
    def run(self) -> None:
        copy_config(self.cfg, self.run_dir)
        collect_manifest(self.cfg, self.run_dir)
        self.preflight()
        if "mpnn" in self.stages:
            self.run_mpnn_stage()
        if self.dry_run and self.mpnn_result is not None and self.mpnn_result.dry_run:
            self.logger.info("[dry-run] Stopping after MPNN command generation.")
            return
        if not self.designs and (self.run_dir / "01_mpnn" / "ligandmpnn" / "seqs").exists():
            self._load_designs()
        need_plan = bool(self.designs) or bool(self.cfg.consensus.custom_mutants)
        if need_plan:
            # Also runs for --stage mpnn, so consensus.csv and mutants_plan.csv
            # are available before any expensive physics engine.
            self.build_plan()
        if self.cfg.scoring.engine == "none" or "score" not in self.stages:
            ranking_exists = (self.run_dir / "02_scoring" / "final_ranking.csv").exists()
            if "report" in self.stages and (self.designs or ranking_exists):
                self._write_report()
            return
        self.run_scoring_stage()
        if "report" in self.stages and not self.dry_run:
            self._write_report()

    def _write_report(self) -> None:
        from .report import generate_report
        generate_report(self.cfg, self.run_dir, self.structure, self.sites,
                        self.combinations, self.top_n, self.logger)
