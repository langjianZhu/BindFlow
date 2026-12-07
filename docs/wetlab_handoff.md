# Wet-lab hand-off and correlation

BindFlow is designed to end with an ordered, traceable shortlist rather than a
loose set of sequences.

## 1. Export the candidate list

```bash
bindflow export-wetlab \
  --run-dir runs/<project>_<timestamp> \
  --top-n 20 \
  --out delivery/candidates.csv
```

`candidates.csv` contains:

| Column | Meaning |
|---|---|
| `rank` | predicted rank (ΔΔG ascending) |
| `mutant_id` | internal ID |
| `mutations` | mutation string, e.g. `IC6S,YC9P` |
| `n_runs`, `score_median`, `score_sd` | engine score over replicates |
| `mut_stat`, `wt_stat` | mutant and WT statistics |
| `ddg`, `ddg_ci_low`, `ddg_ci_high` | predicted ΔΔG and bootstrap 95% CI |
| `n_wt` | WT replicate count |
| `engine` | `foldx`, `smina` or `rosetta` |
| `designed_chains` | chains that carry the designed mutations |
| `designed_sequence` | sequence of only the designed chain(s) |
| `full_sequence` | complete complex sequence (chains separated by `:`) |

For a peptide or nanobody campaign, `designed_sequence` is the construct to
order; keep `full_sequence` for reconstructing the partner if needed.

## 2. Experimental data format

Return one row per measurement (long format is fine):

```csv
mutations,value,unit,assay,replicate,note
IC6S,12.3,nM,SPR,1,
IC6S,11.8,nM,SPR,2,
YC9P,45.0,nM,SPR,1,
```

Required:

* `mutations` — must match the BindFlow `mutations` string exactly (or provide a
  mapping column and use `--id-col`).
* `value` — numeric measurement (Kd, IC50, EC50, % inhibition, etc.).
* `unit`, `assay`, `replicate` — strongly recommended for the methods section.

Important conventions:

1. State whether the value is **lower-is-better** (Kd, IC50) or
   **higher-is-better** (activity, % inhibition).
2. Record the WT measurement; BindFlow's ΔΔG is relative to WT, so the
   experimental comparison should be too.
3. Keep censored values (e.g. `>10000`) in a separate `censored` column rather
   than silently converting them to a number.
4. Do not average replicates before sending them; the correlation script can
   handle replicate-level or averaged data.

## 3. Correlate

```bash
python scripts/correlate_wetlab.py \
  --ranking runs/<project>/02_scoring/final_ranking.csv \
  --experimental delivery/wetlab.csv \
  --exp-col value \
  --exp-direction lower_is_better \
  --top-k 5 \
  --out runs/<project>/03_reports/wetlab_correlation.json
```

Outputs:

* `wetlab_correlation.json` — matched \(n\), Spearman \(\rho\), top-k overlap,
  direction convention and a caveat for small \(n\).
* `wetlab_correlation.matched.csv` — the merged table, for supplementary data.

A positive Spearman means agreement after direction alignment. With fewer than
~10 matched candidates the estimate is indicative only; report the matched table
and the CI/ρ together, not ρ alone.

## 4. Analysis plan for the manuscript

1. **Primary**: Spearman \(\rho\) between predicted ΔΔG and experimental
   lower-is-better value (sign-aligned), with bootstrap CI.
2. **Top-k enrichment**: overlap between the top 5 predicted and top 5 measured
   candidates; state the candidate pool size.
3. **WT control**: measured WT vs predicted WT; report the engine's WT noise.
4. **Replicate agreement**: predicted score SD vs experimental replicate SD.
5. **Failure audit**: list candidates that failed modelling/scoring; do not
   silently drop them from the denominator.
6. **Ablation**: original pipeline vs fixed chain mapping vs median/CI vs
   ligand-aware protocol, using the same experimental table.

## 5. What not to claim

* A predicted ΔΔG is not an experimental binding free energy. Report the engine
  and its known accuracy.
* Do not compare ΔΔG values across engines (FoldX, smina, Rosetta) as if they
  shared a scale; compare ranks within an engine.
* Do not select the best replicate; use the median/mean and the reported CI.
* Do not omit candidates that failed modelling; report them as failures.

## 6. Minimal delivery checklist

- [ ] `00_config/config.yaml`
- [ ] `manifest.json`
- [ ] `02_scoring/final_ranking.csv`
- [ ] `02_scoring/candidates_for_wetlab.csv`
- [ ] `02_scoring/failures.csv`
- [ ] `03_reports/report.md`
- [ ] experimental table with units, assay and replicates
- [ ] `wetlab_correlation.json` + `.matched.csv`
