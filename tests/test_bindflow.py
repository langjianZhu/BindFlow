"""Unit tests for BindFlow.  Run with: python -m unittest discover -s tests -v"""

from __future__ import annotations

import csv
import logging
import os
import shutil
import tempfile
import unittest
from pathlib import Path

from bindflow.consensus import (
    MutationKey,
    build_consensus_sites,
    generate_combinations,
    validate_combinations,
)
from bindflow.config import ConfigError, load_config
from bindflow.engines.foldx import parse_summary
from bindflow.engines.rosetta import parse_interface_score
from bindflow.engines.smina import parse_affinity
from bindflow.pipeline import Pipeline
from bindflow.sequences import Mutation, parse_designs, read_fasta
from bindflow.stats import difference_summary, summarize
from bindflow.structure import Structure, resolve_targets

DATA = Path(__file__).parent / "data"


class StructureTests(unittest.TestCase):
    def setUp(self):
        self.structure = Structure.from_pdb(DATA / "mini_complex.pdb")

    def test_chains_and_sequences(self):
        self.assertEqual(self.structure.chains, ["A", "C"])
        self.assertEqual(self.structure.sequence("A"), "AGS")
        self.assertEqual(self.structure.sequence("C"), "YPC")

    def test_hetero_residues(self):
        self.assertIn("LIG", self.structure.het_resnames)

    def test_targets_use_pdb_numbering(self):
        targets = resolve_targets(self.structure, ["C6"])
        self.assertEqual(targets[0].chain, "C")
        self.assertEqual(targets[0].resseq, 6)
        self.assertEqual(targets[0].wildtype, "P")

    def test_missing_target_raises(self):
        with self.assertRaises(ConfigError):
            resolve_targets(self.structure, ["C99"])


class SequenceTests(unittest.TestCase):
    def setUp(self):
        self.structure = Structure.from_pdb(DATA / "mini_complex.pdb")

    def test_read_fasta(self):
        records = read_fasta(DATA / "mini.fa")
        self.assertEqual(len(records), 5)
        self.assertTrue(records[0].is_wildtype)
        self.assertEqual(records[1].record_id, "1")

    def test_positions_are_pdb_resseq_not_index(self):
        designs, wt, mutation_sets = parse_designs(DATA / "mini.fa", self.structure)
        self.assertEqual(len(designs), 4)
        self.assertEqual(len(wt), 1)
        first = mutation_sets[0]
        self.assertEqual(len(first), 1)
        self.assertEqual(first[0].chain, "C")
        self.assertEqual(first[0].resseq, 6)
        self.assertEqual(first[0].wildtype, "P")
        self.assertEqual(first[0].mutant, "S")
        self.assertEqual(first[0].label, "PC6S")

    def test_rank_by_ligand_confidence(self):
        designs, _, _ = parse_designs(DATA / "mini.fa", self.structure, rank_by="ligand_confidence")
        self.assertEqual([d.record_id for d in designs], ["1", "2", "3", "4"])


class ConsensusTests(unittest.TestCase):
    def setUp(self):
        self.structure = Structure.from_pdb(DATA / "mini_complex.pdb")
        _, _, self.mutation_sets = parse_designs(DATA / "mini.fa", self.structure)

    def test_consensus_site(self):
        sites, warnings = build_consensus_sites(self.mutation_sets, threshold=0.5,
                                                min_count=1, max_sites=5)
        self.assertEqual(len(sites), 1)
        self.assertEqual(sites[0].label, "PC6S")
        self.assertAlmostEqual(sites[0].frequency, 0.75)
        self.assertTrue(any("Multiple substitutions" in w for w in warnings))

    def test_combinations_and_validation(self):
        sites, _ = build_consensus_sites(self.mutation_sets, threshold=0.5,
                                         min_count=1, max_sites=5)
        combos, _ = generate_combinations(sites, max_length=2, max_mutants=10)
        self.assertEqual(len(combos), 1)
        self.assertEqual(combos[0].label, "PC6S")
        self.assertEqual(validate_combinations(combos, self.structure), [])

    def test_combination_cap(self):
        sites = []
        from bindflow.consensus import ConsensusSite
        for i in range(1, 21):
            sites.append(ConsensusSite(f"s{i}", "C", i, "", "P", "S", 10, 0.9,
                                       [f"PC{i}S"], ["C"], [("C", i, "")]))
        with self.assertRaises(ConfigError):
            generate_combinations(sites, max_length=3, max_mutants=500)

    def test_symmetric_pair_merges(self):
        muts = [
            [Mutation("A", 74, "", "I", "V"), Mutation("B", 74, "", "I", "V")],
            [Mutation("A", 74, "", "I", "V"), Mutation("B", 74, "", "I", "V")],
            [Mutation("A", 74, "", "I", "V"), Mutation("B", 74, "", "I", "V")],
            [Mutation("A", 74, "", "I", "V"), Mutation("B", 74, "", "I", "V")],
        ]
        # Use a structure-free call; positions are checked later by validate_combinations.
        sites, _ = build_consensus_sites(muts, threshold=0.5, min_count=1, max_sites=5,
                                         symmetry_pairs=[["A74", "B74"]])
        self.assertEqual(len(sites), 1)
        self.assertTrue(sites[0].symmetric)
        self.assertEqual(sorted(sites[0].codes), ["IA74V", "IB74V"])
        self.assertAlmostEqual(sites[0].frequency, 1.0)


class MpnnCommandTests(unittest.TestCase):
    def test_symmetry_format(self):
        from bindflow.mpnn import format_symmetry
        residues, weights = format_symmetry([["A74", "B74"], ["A105", "B105"]],
                                            [[0.7, 0.3], [0.5, 0.5]])
        self.assertEqual(residues, "A74,B74|A105,B105")
        self.assertEqual(weights, "0.7,0.3|0.5,0.5")


class FoldXNamingTests(unittest.TestCase):
    def test_wt_input_name_collision(self):
        from bindflow.engines.foldx_model import classify_build_models
        names = [
            "WT_Repair_1_0.pdb",       # mutant, model 1, run 0
            "WT_Repair_1_1.pdb",       # mutant, model 1, run 1
            "WT_WT_Repair_1_0.pdb",    # true WT
            "WT_WT_Repair_1_1.pdb",    # true WT
        ]
        model_map, wt_pdbs = classify_build_models([Path(n) for n in names], "WT_Repair")
        self.assertEqual(sorted(model_map), [1])
        self.assertEqual(len(model_map[1]), 2)
        self.assertEqual(len(wt_pdbs), 2)

    def test_non_wt_input_name(self):
        from bindflow.engines.foldx_model import classify_build_models
        names = [
            "complex_Repair_2_0.pdb",
            "WT_complex_Repair_2_0.pdb",
        ]
        model_map, wt_pdbs = classify_build_models([Path(n) for n in names], "complex_Repair")
        self.assertEqual(sorted(model_map), [2])
        self.assertEqual(len(wt_pdbs), 1)


class LegacyExportTests(unittest.TestCase):
    def test_best_and_median_tables(self):
        import pandas as pd
        from bindflow.legacy_export import export_legacy_ranking
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            scoring = run / "02_scoring"
            scoring.mkdir(parents=True)
            pd.DataFrame([
                {"engine": "foldx", "mutant_id": 1, "run_id": 0, "score": -25,
                 "detail": "A:B=-20; A:C=-10; B:C=-5"},
                {"engine": "foldx", "mutant_id": 1, "run_id": 1, "score": -28,
                 "detail": "A:B=-22; A:C=-11; B:C=-6"},
                {"engine": "foldx", "mutant_id": 2, "run_id": 0, "score": -25,
                 "detail": "A:B=-21; A:C=-9; B:C=-4"},
            ]).to_csv(scoring / "raw_scores.csv", index=False)
            pd.DataFrame([
                {"engine": "foldx", "mutant_id": 0, "run_id": 0, "score": -22,
                 "detail": "A:B=-18; A:C=-8; B:C=-4"},
                {"engine": "foldx", "mutant_id": 0, "run_id": 1, "score": -24,
                 "detail": "A:B=-19; A:C=-9; B:C=-5"},
            ]).to_csv(scoring / "wt_scores.csv", index=False)
            pd.DataFrame([
                {"mutant_id": 1, "label": "A1V"},
                {"mutant_id": 2, "label": "A2V"},
            ]).to_csv(scoring / "mutants_plan.csv", index=False)

            out = export_legacy_ranking(run, [["A", "B"], ["B", "C"]], "best")
            self.assertIsNotNone(out)
            self.assertEqual(Path(out).parent, run / "03_reports")
            table = pd.read_csv(out).set_index("Mutations")
            self.assertAlmostEqual(table.loc["A1V", "Total_Energy"], -28.0)
            self.assertAlmostEqual(table.loc["A1V", "ddG"], -4.0)
            self.assertAlmostEqual(table.loc["A2V", "ddG"], -1.0)


class ConfigTests(unittest.TestCase):
    def test_new_schema(self):
        cfg = load_config(DATA / "mini.yaml")
        self.assertEqual(cfg.project.mode, "p2p")
        self.assertEqual(cfg.scoring.engine, "none")
        self.assertTrue(cfg.inputs.complex_pdb.is_absolute())
        self.assertEqual(cfg.inputs.complex_pdb.name, "mini_complex.pdb")

    def test_legacy_mapping_and_smina_nesting(self):
        cfg = load_config(DATA / "legacy.yaml")
        self.assertEqual(cfg.project.mode, "p2mol")
        self.assertEqual(cfg.scoring.engine, "smina")
        self.assertEqual(cfg.scoring.replicates, 3)
        self.assertEqual(cfg.scoring.workers, 2)
        self.assertEqual(cfg.consensus.max_combinations, 2)
        self.assertTrue(str(cfg.tools.smina_bin).endswith("smina"))
        self.assertTrue(cfg.scoring.foldx["allow_ligand_stripping"])

    def test_environment_variables(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "env.yaml"
            os.environ["BINDFLOW_TEST_PDB"] = str(DATA / "mini_complex.pdb")
            os.environ["BINDFLOW_TEST_PY"] = "python"
            path.write_text(
                "project: {name: envtest, mode: p2p}\n"
                "inputs:\n  complex_pdb: ${BINDFLOW_TEST_PDB}\n"
                "tools:\n  mpnn_python: ${BINDFLOW_TEST_PY}\n"
                "mpnn:\n  target_residues: ['C6']\n"
                "scoring: {engine: none}\n"
            )
            cfg = load_config(path)
            self.assertEqual(cfg.inputs.complex_pdb, DATA / "mini_complex.pdb")
            self.assertEqual(cfg.tools.mpnn_python, "python")

    def test_unset_environment_variable(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad_env.yaml"
            path.write_text(
                "project: {name: envtest, mode: p2p}\n"
                "inputs:\n  complex_pdb: ${BINDFLOW_MISSING_VAR}/x.pdb\n"
                "mpnn:\n  target_residues: ['C6']\n"
                "scoring: {engine: none}\n"
            )
            with self.assertRaises(ConfigError):
                load_config(path)

    def test_missing_required_field(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.yaml"
            path.write_text("project: {mode: p2p}\n")
            with self.assertRaises(ConfigError):
                load_config(path)


class StructureSurgeryTests(unittest.TestCase):
    def test_strip_hetatm(self):
        from bindflow.structure import strip_hetatm
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "receptor.pdb"
            strip_hetatm(DATA / "mini_complex.pdb", out, remove_all=True)
            text = out.read_text(encoding="utf-8")
            self.assertNotIn("LIG", text)
            self.assertIn("ATOM", text)


class StatsTests(unittest.TestCase):
    def test_summarize(self):
        s = summarize([1.0, 2.0, 3.0, 4.0])
        self.assertEqual(s["n"], 4)
        self.assertAlmostEqual(s["median"], 2.5)
        self.assertAlmostEqual(s["mean"], 2.5)

    def test_difference(self):
        d = difference_summary([-5.0, -6.0, -5.5], [-4.0, -4.5, -4.2], statistic="median")
        self.assertAlmostEqual(d["mut_stat"], -5.5)
        self.assertAlmostEqual(d["wt_stat"], -4.2)
        self.assertAlmostEqual(d["ddg"], -1.3)


class EngineParserTests(unittest.TestCase):
    def test_foldx_summary(self):
        total, pairs = parse_summary(DATA / "mini.fxout", [["A", "C"]])
        self.assertAlmostEqual(total, -3.17523)
        self.assertIn("A:C", pairs)

    def test_foldx_summary_wrong_pair(self):
        with self.assertRaises(ValueError):
            parse_summary(DATA / "mini.fxout", [["A", "B"]])

    def test_foldx_summary_reports_all_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "s.fxout"
            path.write_text(
                "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\t"
                "Interaction Energy\tStabilityGroup1\tStabilityGroup2\n"
                "./x.pdb\tA\tB\t1\t1\t-20.0\t0\t0\n"
                "./x.pdb\tA\tC\t1\t1\t-10.0\t0\t0\n"
            )
            total, pairs = parse_summary(path, [["A", "C"]])
            self.assertAlmostEqual(total, -10.0)
            self.assertAlmostEqual(pairs["A:B"], -20.0)
            self.assertAlmostEqual(pairs["A:C"], -10.0)

    def test_smina_affinity(self):
        text = "Affinity: -5.0 (kcal/mol)\nminimizedAffinity: -6.2 (kcal/mol)\n"
        self.assertAlmostEqual(parse_affinity(text), -6.2)

    def test_interface_score(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "score.sc"
            path.write_text("SCORE: total_score dG_separated dG_separated/dSASAx100\n"
                            "SCORE: -100.0 -8.5 0.1\n")
            self.assertAlmostEqual(parse_interface_score(path), -8.5)


class PipelinePlanTests(unittest.TestCase):
    def test_build_plan(self):
        cfg = load_config(DATA / "mini.yaml")
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp) / "run"
            seqs = run_dir / "01_mpnn" / "ligandmpnn" / "seqs"
            seqs.mkdir(parents=True)
            shutil.copy(DATA / "mini.fa", seqs / "mini.fa")
            logger = logging.getLogger("test")
            pipeline = Pipeline(cfg, run_dir, logger, stages={"report"})
            pipeline.preflight()
            pipeline._load_designs()
            pipeline.build_plan()
            self.assertEqual(len(pipeline.sites), 1)
            self.assertEqual(len(pipeline.combinations), 1)
            with open(run_dir / "02_scoring" / "mutants_plan.csv", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(rows[0]["label"], "PC6S")
            self.assertEqual(rows[0]["full_sequence"], "AGS:YSC")
            self.assertEqual(rows[0]["designed_sequence"], "YSC")

    def test_custom_mutants_without_designs(self):
        cfg = load_config(DATA / "mini.yaml")
        cfg.consensus.custom_mutants = ["PC6S;"]
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp) / "run"
            pipeline = Pipeline(cfg, run_dir, logging.getLogger("test"), stages={"score"})
            pipeline.preflight()
            pipeline.build_plan()
            self.assertEqual(len(pipeline.sites), 0)
            self.assertEqual(len(pipeline.combinations), 1)
            self.assertEqual(pipeline.combinations[0].label, "PC6S")


class CliTests(unittest.TestCase):
    def test_doctor_no_tools(self):
        from bindflow.cli import main
        code = main(["doctor", "--config", str(DATA / "mini.yaml"), "--no-tools"])
        self.assertEqual(code, 0)

    def test_init(self):
        from bindflow.cli import main
        for key in ("LIGANDMPNN_DIR", "MPNN_PYTHON", "FOLDX_BIN", "ROSETTA_BIN", "SMINA_BIN"):
            os.environ.setdefault(key, "/tmp/bindflow_test_tool")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "proj"
            code = main(["init", "--mode", "p2cyc", "--out", str(out), "--name", "demo"])
            self.assertEqual(code, 0)
            cfg = load_config(out / "config.yaml")
            self.assertEqual(cfg.project.mode, "p2cyc")


if __name__ == "__main__":
    unittest.main()
