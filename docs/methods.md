# BindFlow methods

This document is written so that the relevant sections can be adapted directly
into a manuscript or a patent specification. It describes the exact operations
performed by the code in `bindflow/`.

## 1. Problem statement

Given a protein complex \(P\) and a set of designable residues \(T\), BindFlow
generates sequence variants with LigandMPNN, extracts consensus substitutions,
enumerates mutant combinations and ranks them with a physics-based engine. The
reported quantity is the change in interface score relative to a wild-type (WT)
control scored through the same protocol:

\[
\Delta\Delta G_i = s_i - s_{\mathrm{WT}}
\]

where lower (more negative) values indicate tighter predicted binding. The unit
and meaning of \(s\) depend on the engine (FoldX interaction energy, smina/Vina
affinity, or Rosetta `dG_separated`); the rank is therefore **within-engine**,
not comparable across engines.

## 2. Inputs and preflight

Inputs are (i) a complex PDB, (ii) a list of target residues in
`chain + PDB residue number` form, and optionally (iii) a ligand PDB/MOL2 for
small-molecule and peptide modes.

Preflight performs the following checks before any external process starts:

1. Parse the first model of the PDB; collect chain IDs, residue numbers,
   insertion codes and three-letter residue names.
2. Verify that every target chain and residue exists and is a standard amino
   acid; record the wild-type letter.
3. For `p2mol`, verify the ligand file exists and that its HETATM residue name
   occurs in the complex; warn when the ligand has no hydrogens.
4. Validate the configuration schema, combination caps and tool paths.

This step fixes the most consequential defect of the original implementation:
chain letters are never inferred from sequence order. The original code mapped
the first FASTA chain to `A`, the second to `B`, and so on, which mislabels
structures with chains `A,C` or `F,L`. The present code carries real chain IDs
and PDB residue numbers through every downstream engine.

## 3. Design stage (LigandMPNN)

LigandMPNN is invoked as:

```
python run.py --pdb_path <complex.pdb> --out_folder <run>/01_mpnn/ligandmpnn \
  --redesigned_residues "C2 C3 ..." \
  --batch_size B --number_of_batches N --temperature T [--seed S] \
  [--symmetry_residues "A74,B74|..." --symmetry_weights "0.7,0.3|..."]
```

The number of designs is \(B \times N\). Each FASTA record is split on `:` into
per-chain sequences. The WT record (no `id=`) is checked against the sequences
extracted from the PDB; a mismatch aborts the run rather than silently shifting
the numbering.

For each design, mutations are obtained by comparing each chain to the WT
sequence. The index \(j\) of a substitution is mapped to the \(j\)-th residue in
the structure's ordered residue list, so the reported position is the **PDB
residue number** (including insertion codes), not \(j+1\). This matters for
antibody numbering, offset structures and chains with gaps.

Designs are ranked by `ligand_confidence` by default (`rank_by:
ligand_confidence`), falling back to `overall_confidence`. The top
`mpnn.top_n` records are written to `top_sequences.fasta`; all records are kept
in `designs.csv`.

## 4. Consensus extraction

Let \(N\) be the number of designs and \(c_m\) the number of designs carrying
mutation \(m\). The frequency is

\[
f_m = \frac{c_m}{N}.
\]

A mutation is retained when \(f_m \ge \tau\) and \(c_m \ge n_{\min}\)
(defaults \(\tau = 0.5\), \(n_{\min} = 3\)). If more than one substitution at
the same position passes, only the highest-count substitution is kept and a
warning is emitted. Sites are sorted by frequency and capped at
`consensus.max_sites`; the cap is reported in the run warnings.

### Symmetric sites

For a homomeric interface, `mpnn.symmetry_pairs` lists pairs such as
`["A74", "B74"]`. A pair is merged into one mutation unit only when both chains
select the same substitution. Its frequency is the conservative minimum

\[
f_{\text{pair}} = \min(f_{A74}, f_{B74}),
\]

and its count is \(\min(c_{A74}, c_{B74})\). If the two chains disagree, the
pair is dropped (when `enforce_symmetry: true`) and a warning is recorded. This
prevents an apparent consensus from being applied asymmetrically to a
homodimer.

## 5. Combination enumeration

Consensus sites are treated as independent units. Combinations of size
\(1 \ldots L\) are enumerated, where \(L\) is `consensus.max_combinations`
(e.g. \(L=2\) means single and double mutants). The number of mutants is

\[
M = \sum_{r=1}^{L} \binom{S}{r}.
\]

`consensus.max_mutants` is a hard cap; if \(M\) exceeds it, BindFlow stops
before any engine runs and asks the user to reduce the site cap or combination
length. Every mutation is checked against the structure (chain, residue number,
wild-type identity) before modelling. User-supplied `custom_mutants` (legacy
format, e.g. `"EA106D,EB106D;"`) bypass consensus enumeration but are validated
identically.

## 6. Scoring engines

### 6.1 FoldX (`p2p`)

1. `RepairPDB` on the input complex (reused if a `*_Repair.pdb` already exists).
2. `BuildModel` with `--numberOfRuns = scoring.replicates` (or
   `scoring.foldx.number_of_runs`) for each combination.
3. `AnalyseComplex` on every mutant model and on the WT models that FoldX emits
   alongside them (`WT_*`).
4. For each `Summary_*.fxout`, the parser reads the header and sums the
   `Interaction Energy` column over the chain pairs in
   `scoring.foldx.interaction_pairs`. If the list is empty, all reported pairs
   are summed.

FoldX does not model non-standard residues. Its `Unrecognized_molecules.txt` is
parsed and a warning is logged. For `p2p` this is usually harmless; for
`p2mol` it is the reason the scoring protocol below is used.

### 6.2 smina (`p2mol`)

FoldX is used only as a side-chain modeller:

1. Repair and build the mutant exactly as in 6.1 (apo structure).
2. Strip all HETATM records from the receptor, including the original ligand.
3. Protonate the ligand with `obabel -h` when it has no hydrogens (configurable;
   a warning is emitted if Open Babel is unavailable).
4. Score the ligand pose with smina:

   ```
   smina -r receptor.pdb -l ligand.pdb --local_only --minimize \
         --seed S --cpu 1 --exhaustiveness E [--flexres A:98,A:101]
   ```

   `--flexres` contains the mutated residues (glycine excluded because it has
   no side chain). The reported value is `minimizedAffinity`.
5. Repeat with `scoring.replicates` seeds. The WT receptor is the repaired
   structure processed identically.

This protocol acknowledges, rather than hides, the central limitation: the
mutant side chains are built without the ligand and then re-minimised with the
ligand present. It is a screening approximation. For a publication, report it
as such and validate top candidates with a ligand-aware method (Rosetta
ligand-aware relax, MM/GBSA, or free-energy calculations).

### 6.3 Rosetta (`p2cyc`)

1. Convert the ligand MOL2 to Rosetta params with `molfile_to_params.py`
   (unless `rosetta.extra_res_fa` points to existing params).
2. Relax the WT complex once with `relax`, or reuse
   `rosetta.wt_relaxed_pdb`.
3. For each combination, run a RosettaScripts protocol:
   * `MutateResidue` for each designed position;
   * `PackRotamersMover` with a resfile that sets the mutated positions to
     `PIKAA <new>` and **every other residue to `NATRO`**.
   The explicit `NATRO` block is important: Rosetta's default packer otherwise
   repacks the whole complex, so two runs of the “same” mutant differ globally
   and the WT/mutant comparison is no longer controlled.
4. Optionally relax the mutant (`scoring.rosetta.relax: true`).
5. Score with `InterfaceAnalyzer -interface <chain1>_<chain2>
   -pack_separated true -ex1 -ex2`; the reported value is `dG_separated`.
   Repeat `scoring.rosetta.repeats` times.
6. The WT baseline is scored with the same InterfaceAnalyzer settings
   `scoring.wt_replicates` times.

The original `ddg_monomer` path was removed. `ddg_monomer` is a monomer
stability protocol; the original code passed an already-mutated, already-relaxed
structure together with a resfile specifying the same mutation, so the computed
ΔΔG was near zero by construction. Interface binding changes must be measured on
the complex, not on a single chain.

## 7. Statistics and ranking

For each mutant \(i\), let \(x_{i1}, \ldots, x_{in}\) be the engine scores over
replicates. BindFlow reports:

* `n_runs` \(= n\);
* `score_median`, `score_mean`, `score_sd`, `score_min`, `score_max`;
* \(\Delta\Delta G_i = \operatorname{stat}(x_i) - \operatorname{stat}(x_{\mathrm{WT}})\);
* a 95% bootstrap confidence interval for the difference, resampling mutant and
  WT replicates independently (2000 resamples).

The default statistic is the median. The minimum across runs is not used: for
\(n\) stochastic runs, \(\min\) is biased downward and the bias grows with
\(n\), while the WT control is often scored only once. Reporting the median (or
mean) with an interval makes the uncertainty explicit. Candidates with
\(n < 3\) are marked as indicative in the report.

The final table is sorted by \(\Delta\Delta G\) ascending (most negative
first). Ties are resolved by mutant ID. The full table is
`02_scoring/final_ranking.csv`; the top `top_n` rows are copied to
`candidates_for_wetlab.csv` with the complete mutant sequence.

## 8. Failure handling and auditability

* Every external command is wrapped and its stdout/stderr appended to a
  per-command log under `logs/`.
* BuildModel models are checked for the intended residue identity; failures go
  to `failures.csv` and do not silently enter the ranking.
* Engine failures are recorded per mutant/seed; the pipeline continues with the
  remaining candidates.
* `manifest.json` stores the command line, Python/platform versions, SHA-256 of
  inputs, tool paths/sizes and available GPU information.
* `state.json` stores a fingerprint per stage. `--resume` skips a stage only
  when the fingerprint matches, so changing the config or inputs invalidates
  the cache automatically.
* `--dry-run` writes the exact commands and the mutant plan without invoking
  FoldX, Rosetta or smina.

## 9. Recommended reporting checklist

1. LigandMPNN version, checkpoint, temperature, batch size × batches, seed,
   target residues and symmetry settings.
2. Consensus threshold, minimum count, site cap and combination cap.
3. Engine name and version; FoldX/Rosetta/smina parameters; number of
   replicates; WT replicate count; statistic (median/mean).
4. WT score and its spread; per-candidate `n_runs` and 95% CI.
5. Number of failed models and the reason categories (`failures.csv`).
6. Clear statement of the ligand-handling limitation for `p2mol` and of the
   absence/presence of experimental validation.
7. The `manifest.json`, `final_ranking.csv` and `candidates_for_wetlab.csv`
   files as supplementary data.

## 10. Design notes

BindFlow keeps the numerical intention of consensus design followed by physics
rescoring. The design choices that matter for reproducibility are: real chain
IDs, PDB numbering, explicit ligand handling, consistent WT controls, replicate
statistics, provenance, and resumable stages.
