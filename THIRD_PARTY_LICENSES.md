# Third-party licences and dependencies

BindFlow itself is MIT-licensed (see `LICENSE`). It does **not** redistribute
FoldX or Rosetta. The following tools are used as external programs or cloned at
install time; each retains its own licence.

| Component | Role | Distribution | Licence / terms |
|---|---|---|---|
| LigandMPNN | sequence design | cloned by `scripts/setup_ligandmpnn_env.sh` | MIT (Copyright 2024 Justas Dauparas) |
| FoldX 5.x | protein modelling / interface energies | user-supplied binary | FoldX licence required; see the FoldX website |
| Rosetta | mutant modelling / InterfaceAnalyzer | user-supplied binaries | Rosetta licence required; see RosettaCommons |
| smina / AutoDock Vina | docking score | installed from conda-forge if missing | see upstream smina/AutoDock Vina licence |
| Open Babel (optional) | ligand protonation | user-installed | GPL; called as a separate executable |
| NumPy, pandas, Matplotlib, PyYAML | Python dependencies | installed by pip | their respective licences |

Notes:

- FoldX and Rosetta must be obtained by each user under their own licence.
  Do not add their binaries, databases, parameter files or licence files to a
  public repository.
- LigandMPNN model weights are downloaded from the upstream distribution by
  the setup script; they are not included in this repository.
- This file is informational, not legal advice. Check the upstream licence
  texts for the exact terms of the versions you install.
