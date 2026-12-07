# Deployment guide

BindFlow is a Python package with **no private Python dependencies**. All
structural-biology engines are external executables configured by path, so the
same installation works on a laptop, a GPU workstation or an HPC cluster.

## 1. Environment strategy

Two patterns are supported.

### A. Install into the existing `ligandmpnn` environment (simplest)

```bash
conda activate ligandmpnn
cd /path/to/03_BindFlow
python -m pip install -e .
bindflow --version
```

This machine's `ligandmpnn` environment provides:

| Component | Version |
|---|---|
| Python | 3.10.20 |
| PyTorch | 2.5.1+cu121 |
| CUDA | 12.1 |
| GPU | NVIDIA RTX 4080 SUPER (32 GB) |
| pandas | 2.3.3 |
| NumPy | 1.23.5 |
| Matplotlib | 3.10.9 |
| PyYAML | 6.0.3 |
| FoldX | 5.1 |
| Rosetta | 2026.30.post.dev+1 (`a19f074e01`) |
| smina | Oct 15 2019 (AutoDock Vina 1.1.2) |

### B. Lightweight BindFlow environment + separate MPNN environment

Useful when the scoring/reporting machine has no GPU:

```bash
conda env create -f environment.yml
conda activate bindflow
python -m pip install -e .
```

Then point the MPNN stage at the GPU environment:

```yaml
tools:
  mpnn_python: /path/to/miniconda3/envs/ligandmpnn/bin/python
```

`bindflow doctor` verifies that this interpreter can import `torch` and reports
CUDA availability.

### C. One-click LigandMPNN environment on a fresh Linux server

```bash
cd /path/to/03_BindFlow
bash scripts/setup_ligandmpnn_env.sh
```

The script creates/reuses the `ligandmpnn` conda env, installs LigandMPNN's
pinned requirements, clones LigandMPNN, downloads the ~118 MB model weights,
installs BindFlow, and writes `env.sh`. It needs `conda`, `git`, `wget`,
internet access and a CUDA driver compatible with the PyTorch wheel. For an
offline or pre-staged installation:

```bash
bash scripts/setup_ligandmpnn_env.sh \
  --skip-clone --skip-weights \
  --ligandmpnn-dir /opt/LigandMPNN \
  --foldx-bin /opt/Foldx/foldx \
  --rosetta-bin /opt/rosetta/source/bin
```

FoldX and Rosetta are never installed automatically (licences and binaries are
site-specific). The script writes placeholders if their paths are not supplied.

## 2. External tools

| Tool | Mode | Configuration | Licence |
|---|---|---|---|
| LigandMPNN | all | `tools.ligandmpnn_dir` (contains `run.py`) | MIT-style; check upstream |
| FoldX | `p2p`, `p2mol` | `tools.foldx_bin` | FoldX licence required |
| smina | `p2mol` | `tools.smina_bin` | Apache-2.0 |
| Rosetta | `p2cyc` | `tools.rosetta_bin` (directory) | Rosetta licence required |
| Open Babel | optional | `obabel` on `PATH` | GPL; optional |

Do **not** commit FoldX or Rosetta binaries or licence files to a public
repository. BindFlow calls them by path.

## 3. Environment variables (recommended for moving servers)

All example configs use environment variables for external tool paths:

```bash
cp env.example.sh env.sh
# edit the five paths
source env.sh
```

| Variable | Meaning |
|---|---|
| `LIGANDMPNN_DIR` | directory containing `run.py` and `model_params/` |
| `MPNN_PYTHON` | interpreter that can `import torch` |
| `FOLDX_BIN` | FoldX executable |
| `ROSETTA_BIN` | Rosetta `source/bin` directory |
| `SMINA_BIN` | smina executable (only `p2mol`) |

`bindflow` expands `${VAR}` in every path field and fails immediately with a
clear message if a variable is unset. `env.sh` is gitignored; commit only
`env.example.sh`. Relative paths such as `inputs/complex.pdb` and
`../tools/smina` are resolved against the YAML file.

## 4. Configuration reference

| Key | Default | Notes |
|---|---|---|
| `project.name` | `bindflow_run` | run directory prefix |
| `project.mode` | `p2p` | `p2p`, `p2mol`, `p2cyc` |
| `project.out_dir` | `runs` | resolved relative to the YAML |
| `project.seed` | `0` | base seed for engines |
| `inputs.complex_pdb` | — | required |
| `inputs.ligand_pdb` | — | required for `p2mol` |
| `inputs.ligand_mol2` | — | used for Rosetta params |
| `inputs.ligand_resname` | auto | optional HETATM name override |
| `tools.ligandmpnn_dir` | — | required for MPNN |
| `tools.mpnn_python` | `python` | interpreter that imports torch |
| `tools.foldx_bin` | — | required for `p2p`/`p2mol` |
| `tools.smina_bin` | — | required for `p2mol` |
| `tools.rosetta_bin` | — | required for `p2cyc` |
| `tools.rosetta_python_scripts` | auto | directory containing `molfile_to_params.py` |
| `mpnn.temperature` | `0.1` | LigandMPNN temperature |
| `mpnn.batch_size` | `20` | designs per batch |
| `mpnn.num_batches` | `100` | total designs = batch × batches |
| `mpnn.target_residues` | — | e.g. `["C2", "C3"]` or `["C:2"]` |
| `mpnn.symmetry_pairs` | `[]` | e.g. `[["A74", "B74"]]` |
| `mpnn.symmetry_weights` | auto `0.5/0.5` | must match pair count |
| `mpnn.rank_by` | `ligand_confidence` | or `overall_confidence` |
| `mpnn.seed` | null | passed to `run.py` |
| `mpnn.top_n` | `20` | top sequences/report rows |
| `mpnn.extra_args` | `[]` | escape hatch for new LigandMPNN flags |
| `consensus.threshold` | `0.5` | frequency cutoff |
| `consensus.min_count` | `3` | absolute design count |
| `consensus.max_sites` | `10` | cap before combination enumeration |
| `consensus.enforce_symmetry` | `true` | drop disagreeing symmetric pairs |
| `consensus.max_combinations` | `3` | 1 = singles, 2 = singles+doubles |
| `consensus.max_mutants` | `500` | hard cap; fails before running engines |
| `consensus.custom_mutants` | `[]` | legacy strings, e.g. `["EA106D,EB106D;"]` |
| `scoring.engine` | inferred | `none`, `foldx`, `smina`, `rosetta` |
| `scoring.replicates` | `5` | engine runs per mutant |
| `scoring.wt_replicates` | `5` | WT control runs |
| `scoring.workers` | `8` | parallel mutant tasks |
| `scoring.statistic` | `median` | or `mean` |
| `scoring.foldx.interaction_pairs` | `[]` | chain pairs to sum; empty = all |
| `scoring.foldx.number_of_runs` | = replicates | FoldX BuildModel sampling |
| `scoring.foldx.repair` | `true` | reuse `*_Repair.pdb` if present |
| `scoring.foldx.reuse_build` | `false` | reuse an identical existing `mutants/` BuildModel output (useful after a scoring/parser failure; a changed `individual_list.txt` still rebuilds) |
| `report.write_legacy` | `true` | write legacy-format FoldX table(s) to `03_reports/` |
| `report.legacy_pairs` | `[]` | chain pairs for the legacy table; empty = use `scoring.foldx.interaction_pairs` |
| `report.legacy_methods` | `["best"]` | `best` (old best-of-runs) and/or `median` |
| `scoring.smina.local_only` | `true` | use the input ligand pose |
| `scoring.smina.minimize` | `true` | local minimisation |
| `scoring.smina.exhaustiveness` | `8` | smina search effort |
| `scoring.smina.flex_residues` | `true` | flex mutated side chains |
| `scoring.smina.protonate` | `auto` | `obabel -h` when no H |
| `scoring.smina.keep_het` | `[]` | hetero residues to keep in receptor |
| `scoring.rosetta.chain` | inferred | target chain for mutations |
| `scoring.rosetta.interface` | inferred | e.g. `A_C` |
| `scoring.rosetta.frozen_positions` | `[]` | PDB residue numbers |
| `scoring.rosetta.relax` | `true` | relax mutant before IA |
| `scoring.rosetta.repeats` | = replicates | InterfaceAnalyzer repeats |
| `scoring.rosetta.extra_res_fa` | null | existing ligand params |
| `scoring.rosetta.wt_relaxed_pdb` | null | reuse a relaxed WT |

Any value can be overridden on the command line without editing the file:

```bash
bindflow run --config project.yaml \
  --set mpnn.num_batches=50 \
  --set scoring.replicates=3 \
  --set 'consensus.custom_mutants=["IC6S;","YC9P;"]'
```

## 5. HPC / SLURM example

```bash
#!/usr/bin/env bash
#SBATCH --job-name=bindflow
#SBATCH --cpus-per-task=16
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00

source ~/miniconda3/etc/profile.d/conda.sh
conda activate ligandmpnn
cd /path/to/03_BindFlow

bindflow doctor --config my_project/config.yaml
bindflow run --config my_project/config.yaml --resume
```

Notes:

* `scoring.workers` should not exceed the allocated CPU count.
* Each Rosetta subprocess is pinned to `OMP_NUM_THREADS=1`; the parallelism is
  across mutants, not inside one Rosetta call.
* FoldX `AnalyseComplex` is run in a thread pool; each call writes uniquely
  named output files.
* The run directory is self-contained; copy it off the scratch filesystem when
  the job ends.

## 6. Container caveats

A container can include BindFlow, LigandMPNN, smina and Open Babel. FoldX and
Rosetta may be included only if their licences permit it for the intended users.
The recommended pattern is a base image plus read-only mounts:

```
-v /licences/foldx:/opt/foldx:ro
-v /licences/rosetta:/opt/rosetta:ro
```

Then set `tools.foldx_bin` and `tools.rosetta_bin` to the mounted paths.

## 7. Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `FoldX: No pdbs for the run found at "./"` | `--pdb` not in FoldX's working directory | BindFlow copies the PDB next to `individual_list.txt`; if you call FoldX manually, run it from that directory |
| `FoldX BuildModel produced no valid mutant PDBs` although `mutants/` is full | FoldX 5.1 names mutant models `WT_Repair_<model>_<run>.pdb` when the input is `WT.pdb`; the true WT models are `WT_WT_Repair_...`. A broad `WT_` prefix filter misclassifies every mutant as WT | Fixed in 0.1.0 (exact `WT_<input>_Repair` prefix). Re-score with `scoring.foldx.reuse_build=true` instead of rebuilding |
| `target ...: chain 'B' not in structure` | target list written for the wrong chain | Read the chain IDs from `bindflow doctor`; use real IDs |
| `FASTA length ... != structure length` | LigandMPNN dropped non-standard residues or the chain order differs | Clean the PDB (standard residues only) or use `--parse_these_chains_only`; do not guess |
| `FoldX did not recognise ... hetero atom(s)` | ligand/cofactor stripped by FoldX | Expected for `p2mol`; for `p2p`, check whether the cofactor is functionally required |
| smina `Unrecognised atom` / poor affinity | ligand lacks hydrogens or atom types | install Open Babel or supply a protonated ligand |
| smina `Removing non-flexible residue GLY` | glycine has no side chain | BindFlow filters glycine from `--flexres`; harmless |
| Rosetta `Cannot open file resfile.txt` | old shared-directory race | BindFlow writes XML/resfile inside each mutant directory and runs with that as cwd |
| `Cannot determine a usable interface` | wrong `interface` or chain IDs | set `scoring.rosetta.interface` explicitly (e.g. `A_C`) |
| `molfile_to_params.py not found` | Rosetta build layout differs | set `tools.rosetta_python_scripts` |
| `No consensus sites` | threshold too strict for the temperature | lower `consensus.threshold`, increase designs, or use `custom_mutants` |
| `Combination explosion` | too many sites × combination length | lower `consensus.max_sites` / `max_combinations`, or raise `max_mutants` deliberately |

## 8. Portability checklist

1. Use relative paths in the YAML; BindFlow resolves them against the YAML file.
2. Keep the PDB free of non-standard residues where possible; document any that
   remain (FoldX will remove them).
3. Pin engine versions in `manifest.json` and in the methods section.
4. Run `bindflow doctor` before a long job.
5. Keep `00_config/config.yaml`, `manifest.json`, `final_ranking.csv` and
   `failures.csv` with any published result.
