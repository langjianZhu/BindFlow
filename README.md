# BindFlow
**Reproducible, structure-guided binder affinity optimisation for proteins,
peptides and small molecules.**


<img width="716" height="358" alt="BindFlow_workflow" src="https://github.com/user-attachments/assets/092f0018-d4bb-4738-bf47-c920656797e7" />


BindFlow couples [LigandMPNN](https://github.com/dauparas/LigandMPNN) sequence
design to physics-based rescoring. It extracts consensus mutations, enumerates
mutant combinations under explicit caps, scores them with FoldX, smina or
Rosetta, and produces a ranked, auditable candidate table.

## Modes

| Mode | Design target | Default scoring engine |
|---|---|---|
| `p2p` | protein–protein interface | FoldX `AnalyseComplex` |
| `p2mol` | protein–small-molecule pocket | FoldX modelling + smina |
| `p2cyc` | cyclic-peptide / peptide interface | Rosetta `InterfaceAnalyzer` |

## Why BindFlow

Generative protein design produces many sequences; ranking them reliably is
bottlenecked by inconsistent mutation mapping, ligand handling and replicate
statistics. BindFlow addresses these explicitly:

- Chain IDs, PDB residue numbers and insertion codes are read from the
  structure — never inferred from FASTA order.
- Consensus mutations are extracted with frequency/count thresholds;
  symmetric sites are merged only when both chains select the same
  substitution.
- Combination counts are estimated before any engine starts and capped.
- WT controls are scored with the same protocol as mutants.
- Results are reported as median/mean over replicates with bootstrap 95%
  confidence intervals, not as the minimum of several runs.
- Every run is a self-contained directory with config, input hashes, tool
  versions, per-command logs and a resumable state file.

## Installation

### One-click (Linux, NVIDIA GPU recommended)

clone BindFlow:

```bash
git clone https://github.com/langjianZhu/BindFlow.git
```

Requirements: conda, git, wget, and a CUDA driver compatible with the PyTorch wheel. **(Note: A GPU is not strictly required; the pipeline can run on CPU, but it will be significantly slower for designing thousands to tens of thousands of sequences.)**

```bash
cd BindFlow
bash scripts/setup_ligandmpnn_env.sh
```

The script creates or reuses a conda env `ligandmpnn`, installs LigandMPNN's
requirements, clones LigandMPNN, downloads its ~118 MB model weights, installs
BindFlow, installs smina from conda-forge if missing, and writes `env.sh`.

For offline/pre-staged installation:

```bash
bash scripts/setup_ligandmpnn_env.sh \
  --skip-clone --skip-weights --skip-deps \
  --ligandmpnn-dir /opt/LigandMPNN \
  --foldx-bin /opt/Foldx/foldx \
  --rosetta-bin /opt/rosetta/source/bin
```

### Manual

```bash
conda create -n ligandmpnn python=3.10 -y
conda activate ligandmpnn
python -m pip install -e .

cp env.example.sh env.sh
# edit LIGANDMPNN_DIR, MPNN_PYTHON, FOLDX_BIN, ROSETTA_BIN, SMINA_BIN
source env.sh
bindflow --version
```

### External engines (not distributed)

| Tool                       | Required for               | How to obtain                 | Licence                               |
| -------------------------- | -------------------------- | ----------------------------- | ------------------------------------- |
| LigandMPNN                 | all modes                  | cloned by the setup script    | MIT                                   |
| FoldX 5.1                  | `p2p`, `p2mol`             | FoldX website / Register      | **licence required**                  |
| smina                      | `p2mol`                    | conda-forge or upstream build | see upstream                          |
| Rosetta 2026.30.post.dev+1 | `p2cyc`                    | RosettaCommons / Register     | **licence required**                  |
| Open Babel (optional)      | `p2mol` ligand protonation | conda-forge / apt             | GPL (called as a separate executable) |

BindFlow calls FoldX and Rosetta by path; it does not bundle or redistribute their binaries or licence files. Users must obtain their own licences.

**Additional Notes for FoldX and Rosetta:**
* **Rosetta Disk Space:** The full Rosetta suite is quite large (~ 8G). If you do not require the `p2cyc` functionality, you can safely skip the Rosetta deployment entirely without affecting other features.
* **Version Compatibility:** We strongly recommend using the suggested/recommended versions for both FoldX and Rosetta. Compatibility with other versions has not been tested and is currently unknown.

## Quick start
**If you just want to run the pipeline with default settings, use the following command:**
One-click Run All 

```bash
conda activate ligandmpnn
source env.sh

# scaffold a project
bindflow init --mode p2p --out my_project --name my_target

# put inputs/complex.pdb in place, edit config.yaml, then:
bindflow doctor --config my_project/config.yaml
bindflow run    --config my_project/config.yaml --dry-run
bindflow run    --config my_project/config.yaml
```

Or run stages separately:

```bash
# MPNN also writes 01_mpnn/consensus.csv and 02_scoring/mutants_plan.csv
bindflow run --config my_project/config.yaml --stage mpnn
bindflow run --config my_project/config.yaml --stage score,report

bindflow report --run-dir runs/my_target_YYYYMMDD_HHMMSS
bindflow export-wetlab --run-dir runs/my_target_YYYYMMDD_HHMMSS --top-n 10
```


## Detailed Guide
(Optional: You can put the detailed guide inside a collapsible block to keep the README clean)

<details> <summary>Click to expand the detailed walkthrough</summary>

This walkthrough uses a protein–protein (`p2p`) project. The `p2mol` and
`p2cyc` variants differ only in the input files and scoring engine; the
differences are listed at the end.

### 0. Check the environment

```bash
conda activate ligandmpnn
source env.sh
bindflow --version
```

If `bindflow` is not found, run `python -m pip install -e .` in this directory,
or use `python -m bindflow.cli` instead of `bindflow`.

### 1. Create a project

```bash
bindflow init --mode p2p --out my_project --name my_target
```

In this command, `p2p` specifies the protein complex mode, `my_project` sets the output directory, and `my_target` assigns a custom name to this design run. This will create a working directory:

```
my_project/
├── config.yaml
├── inputs/
└── runs/
```

Then put your complex (ligand-target) structure file (PDB file) at `my_project/inputs/complex.pdb`.

### 2. Edit `config.yaml`

The generated file is commented. The fields you will normally change are:

```yaml
project:
  name: my_target
  mode: p2p                 # p2p | p2mol | p2cyc
  out_dir: runs

inputs:
  complex_pdb: inputs/complex.pdb

mpnn:
  batch_size: 20            # designs per batch
  num_batches: 100          # total designs = batch_size * num_batches
  target_residues: ["B17", "B18", "B19"]   # chain + PDB residue number

consensus:
  threshold: 0.5            # keep substitutions present in >= 50% of designs
  min_count: 3
  max_sites: 10             # keep at most this many consensus sites
  max_combinations: 2       # 1 = singles, 2 = singles + doubles
  max_mutants: 200

scoring:
  engine: foldx
  replicates: 5             # engine runs per mutant
  wt_replicates: 5
  workers: 8
  statistic: median
  foldx:
    interaction_pairs:
      - ["A", "B"]          # sum the A-B interface energy
```

Notes:

- `target_residues` use **PDB numbering and real chain IDs**. Run
  `bindflow doctor` to see the available chains and validate each residue.
  The example `1YCR` has an MDM2 chain A and a p53 peptide chain B; use
  residues that `doctor` confirms actually exist.
- The generated `p2p` template also contains `symmetry_pairs` /
  `symmetry_weights` for a homodimer. If your structure is not a homomer
  (for example `1YCR`), delete those two blocks.
- `batch_size * num_batches` is the number of designed sequences. Start small
  (`5 × 20 = 100`) while testing.
- `max_sites` and `max_combinations` control the number of mutants:
  \( M = \sum_{r=1}^{L} \binom{S}{r} \). `max_mutants` is a hard cap and
  aborts before any engine starts if the calculation is too large.
- `scoring.foldx.interaction_pairs` only affects which interface energies are
  summed. The report also shows every pair separately.
- For `p2mol`, set `inputs.ligand_pdb` and use `scoring.engine: smina`.
- For `p2cyc`, set `inputs.ligand_mol2` and use `scoring.engine: rosetta`;
  also set `scoring.rosetta.chain` and `interface`.

### 3. Check before spending compute

```bash
bindflow doctor --config my_project/config.yaml
```

Expected output is a table of `PASS` lines for the structure, target residues,
ligand (if any), LigandMPNN, PyTorch/CUDA, FoldX, smina and/or Rosetta.

Typical failures:

| Message | Fix |
|---|---|
| `chain 'X' not in structure` | read the chain list printed by `doctor`; fix `target_residues` |
| `ligand file not found` | set `inputs.ligand_pdb` / `inputs.ligand_mol2` |
| `FoldX binary not configured` | set `FOLDX_BIN` in `env.sh` |
| `torch.cuda.is_available() is False` | GPU/CUDA environment issue; MPNN will be very slow on CPU |
| `Unset environment variable` | `source env.sh` and fill in the missing path |

### 4. Dry run

**Tip:** To check for configuration errors without running the heavy computations, use the `--dry-run` flag for a lightweight test run:
```bash
bindflow run --config my_project/config.yaml --stage mpnn --dry-run
```


### 5. Run the pipeline

The recommended path is two steps, so you can inspect the consensus before
spending FoldX/Rosetta time:

```bash
# 5a. generate designs and the mutant plan
bindflow run --config my_project/config.yaml \
  --run-dir runs/my_target --stage mpnn

cat runs/my_target/01_mpnn/consensus.csv
head runs/my_target/02_scoring/mutants_plan.csv

# 5b. score the planned mutants and generate the report
bindflow run --config my_project/config.yaml \
  --run-dir runs/my_target --stage score,report
```

Or run everything in one command:

```bash
bindflow run --config my_project/config.yaml \
  --run-dir runs/my_target --stage all
```

Stages:

| `--stage` | What it does |
|---|---|
| `mpnn` | LigandMPNN design + FASTA parsing + consensus + `mutants_plan.csv` |
| `score` | FoldX/smina/Rosetta modelling and scoring |
| `report` | statistics, `final_ranking.csv`, figures, `report.md` |
| `all` | all three |
| `mpnn,score` | design + scoring, no report |

If `--run-dir` is omitted, BindFlow creates
`<project.out_dir>/<project>_<YYYYMMDD_HHMMSS>` and prints the path.
When `--run-dir` is given, it is resolved from the current working directory.

### 6. Read the results

```
runs/my_target/03_reports/final_ranking.csv
runs/my_target/03_reports/candidates_for_wetlab.csv
runs/my_target/03_reports/report.md
runs/my_target/02_scoring/failures.csv
```

`final_ranking.csv` is sorted by predicted ΔΔG (more negative = tighter
binding). Key columns:

| Column | Meaning |
|---|---|
| `rank` | rank by ΔΔG |
| `mutations` | mutation string, e.g. `SA74G,SB74G` |
| `n_runs` | number of engine scores behind the summary |
| `score_median` | median engine score over replicates |
| `ddg` | `score(mutant) - score(WT)` |
| `ddg_ci_low/high` | bootstrap 95% confidence interval |
| `designed_sequence` | sequence of only the designed chain(s) |
| `pair_*_median` | per-chain-pair energy (FoldX) |

Treat `n_runs < 3` and confidence intervals that cross zero as indicative.
`failures.csv` lists models that could not be built or scored; do not silently
drop them from a report.

### 7. Resume, report again, or export

```bash
# continue after an interruption; skips completed stages
bindflow run --config my_project/config.yaml --run-dir runs/my_target --resume

# regenerate the report from existing scores
bindflow report --run-dir runs/my_target

# export the top candidates for the wet lab
bindflow export-wetlab --run-dir runs/my_target --top-n 10
```

Changing only `consensus.*` does not require re-running MPNN:

```bash
bindflow run --config my_project/config.yaml --run-dir runs/my_target \
  --stage score,report --set consensus.threshold=0.3
```

If the change alters `individual_list.txt` (the mutation combinations), FoldX
will rebuild the mutant models; otherwise it can reuse them when
`scoring.foldx.reuse_build: true`.

### 8. p2mol and p2cyc in one minute

| Mode | Required inputs | Engine | Extra settings |
|---|---|---|---|
| `p2mol` | `complex.pdb` + `ligand.pdb` | `smina` | FoldX is still required for apo modelling; protonate the ligand or install Open Babel |
| `p2cyc` | `complex.pdb` + `ligand.mol2` | `rosetta` | `scoring.rosetta.chain`, `interface`, `frozen_positions` |

Start from the mode-specific template:

```bash
bindflow init --mode p2mol --out my_project
bindflow init --mode p2cyc --out my_project
```
</details> ```



### Configuration

Tool paths use environment variables, so the same YAML works on another
server:

```yaml
tools:
  ligandmpnn_dir: ${LIGANDMPNN_DIR}
  mpnn_python: ${MPNN_PYTHON}
  foldx_bin: ${FOLDX_BIN}
  rosetta_bin: ${ROSETTA_BIN}
```

Inputs are resolved relative to the YAML file. See `docs/deployment.md` for the
full configuration reference and `bindflow/templates/` for mode-specific
templates.

### Outputs

```
runs/<project>_<timestamp>/
├── 00_config/config.yaml
├── manifest.json               # input hashes, tool versions, GPU
├── state.json                  # --resume fingerprints
├── logs/
├── 01_mpnn/
│   ├── designs.csv
│   ├── consensus.csv
│   └── top_sequences.fasta
├── 02_scoring/
│   ├── mutants_plan.csv
│   ├── raw_scores.csv
│   ├── wt_scores.csv
│   ├── final_ranking.csv
│   ├── candidates_for_wetlab.csv
│   └── failures.csv
└── 03_reports/
    ├── report.md
    ├── final_ranking.csv
    ├── candidates_for_wetlab.csv
    └── figures/
```

For FoldX runs, `03_reports/final_ranking_legacy_best.csv` is also written: it
re-aggregates the stored per-run/per-chain-pair energies in the old
`Model_ID, Mutations, Run_ID, Total_Energy, ddG` format for comparison with
legacy outputs.

## Statistical protocol

- `scoring.replicates` independent engine runs per mutant.
- WT control scored with the same protocol and `scoring.wt_replicates` runs.
- ΔΔG = statistic(mutant) − statistic(WT), with `median` (default) or `mean`.
- 95% bootstrap confidence intervals over the available runs.
- `n_runs` is reported for every candidate; `n < 3` is indicative only.
- The minimum across runs is deliberately not used.

## Validation and limitations

The repository includes 32 unit tests covering chain/residue mapping, FASTA
parsing, consensus/symmetry logic, FoldX parsing, statistics, configuration
and CLI behaviour. GitHub Actions runs them on every push.

Known limitations:

- FoldX removes non-standard residues. The `p2mol` path therefore models
  mutant side chains apo and re-minimises the ligand with flexible mutated side
  chains; this is a screening approximation, not a free-energy calculation.
- smina/Vina scores are empirical docking scores; differences below
  ~0.5 kcal/mol should not be over-interpreted.
- Rosetta `InterfaceAnalyzer` reports a packed-interface ΔG, not an
  experimental ΔΔG.
- No experimental validation is included in this repository; the wet-lab
  shortlist is a prioritisation aid.

## Repository layout

```
bindflow/          Python package and CLI
bindflow/templates/ YAML templates for bindflow init
tests/             unit tests and synthetic fixtures
scripts/           environment setup, correlation and legacy export helpers
docs/              methods, architecture, deployment, wet-lab hand-off
```

## Licence

BindFlow is released under the MIT Licence (see `LICENSE`). Third-party tools
keep their own licences; see `THIRD_PARTY_LICENSES.md`. FoldX and Rosetta are
not distributed and require separate licences.

## Citation

If you use BindFlow, please cite the accompanying manuscript (citation details
will be added when available) and the upstream tools:
LigandMPNN, FoldX, smina/AutoDock Vina, and Rosetta.
