# Changelog

## 0.1.0 — initial public release

- Three modes: `p2p`, `p2mol`, `p2cyc`.
- Single CLI: `init`, `doctor`, `run`, `report`, `export-wetlab`,
  `convert-config`.
- Structure-anchored mutation mapping (chain IDs, PDB numbering, insertion
  codes) with wild-type validation.
- Symmetry-aware consensus merging and capped combination enumeration.
- FoldX, smina and Rosetta engines behind one interface.
- WT controls scored with the same protocol; median/mean statistics with
  bootstrap 95% confidence intervals.
- Ligand-aware smina protocol for `p2mol`.
- Rosetta mutant protocol with explicit `NATRO` for non-designed residues.
- Self-contained run directories with config, manifest, logs, failure table,
  ranking, report and figures.
- `--dry-run` and `--resume`.
- Environment-variable configuration and one-click LigandMPNN setup.
- 32 unit tests and GitHub Actions CI.
