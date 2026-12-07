# Architecture

## Data flow

```mermaid
sequenceDiagram
    participant User
    participant CLI
    participant Config
    participant Preflight
    participant MPNN
    participant Consensus
    participant Engine
    participant Stats
    participant Report

    User->>CLI: bindflow run --config project.yaml
    CLI->>Config: parse + validate + resolve paths
    CLI->>Preflight: parse PDB, resolve targets, check ligand/tools
    Preflight-->>CLI: Structure + Target list
    CLI->>MPNN: LigandMPNN run.py
    MPNN-->>CLI: FASTA
    CLI->>Consensus: designs.csv + consensus.csv + mutants_plan.csv
    Consensus-->>Engine: validated combinations
    Engine-->>Stats: raw_scores.csv + wt_scores.csv + failures.csv
    Stats-->>Report: final_ranking.csv + candidates_for_wetlab.csv
    Report-->>User: report.md + figures/
```

## Stage contracts

| Stage | Inputs | Outputs | Fingerprint includes |
|---|---|---|---|
| `mpnn` | complex PDB, MPNN config | FASTA, `designs.csv`, `top_sequences.fasta` | PDB hash, temperature, batch × batches, targets, symmetry, seed |
| `score` | designs, consensus, combinations, engine config | `raw_scores.csv`, `wt_scores.csv`, `final_ranking.csv`, `failures.csv` | PDB/ligand hashes, combination labels, replicate counts, engine options |
| `report` | scoring tables, designs, config | `report.md`, figures | regenerated; no cache |

`state.json` stores `{stage: {done, fingerprint, artifacts}}`. `--resume` skips a
stage only when the stored fingerprint equals the current one.

## Module boundaries

```
bindflow/config.py        no engine imports; pure schema + validation
bindflow/structure.py     no pandas/numpy; pure PDB logic
bindflow/sequences.py     depends on structure + errors
bindflow/consensus.py     depends on sequences + structure parsing helpers
bindflow/stats.py         stdlib + random; no pandas
bindflow/engines/*        depend on config, consensus, structure, common
bindflow/pipeline.py      orchestrates stages; no engine internals
bindflow/report.py        pandas + matplotlib; reads CSV artifacts
bindflow/cli.py           argparse; no scientific logic
```

This separation makes it straightforward to add an engine:

1. Implement `Engine.run(combinations) -> EngineOutput` in
   `bindflow/engines/myengine.py`.
2. Emit one `RawScore` per engine run and a `RawScore` list for the WT control.
3. Record failures in `EngineOutput.failures` instead of raising for a single
   mutant.
4. Register the engine in `Pipeline._make_engine`.
5. Add a config template and a parser test.

## Failure model

* A failed mutant is a row in `failures.csv`; it does not abort the run.
* A failed WT control is a warning; ΔΔG is withheld rather than silently set to
  zero when no WT value exists.
* A stage failure is recorded in `state.json` with the error message; rerunning
  with `--resume` retries only incomplete stages.
* External command output is appended to `logs/` before any exception is
  raised, so the actionable stderr is always available.

## Design principles

1. **No inferred identifiers.** Chain IDs, residue numbers and insertion codes
   come from the structure.
2. **No silent defaults for scientific choices.** Engine, target residues,
   ligand file and replicates are explicit; defaults are documented.
3. **No hidden state.** Every run is a directory with config, manifest, logs,
   raw scores and a report.
4. **No best-of-runs ranking.** Replicate statistics are reported.
5. **No engine lock-in.** The same design/consensus layer feeds FoldX, smina and
   Rosetta; results are comparable within an engine, not across engines.
