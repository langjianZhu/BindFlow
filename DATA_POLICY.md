# Data policy

This repository contains **code and synthetic test fixtures only**. It does not
contain experimental structures, design results, wet-lab data, or
project-specific configurations.

Users provide their own inputs:

```
my_project/
├── inputs/
│   ├── complex.pdb
│   ├── ligand.pdb      # p2mol
│   └── ligand.mol2     # p2cyc, optional if params are supplied
└── config.yaml
```

Guidance:

- Only use structures you are entitled to use; public PDB entries are usually
  fine, but check the source and any institutional restrictions.
- Do not commit unpublished experimental data or patient-derived structures to
  a public repository.
- Run outputs (`runs/`) are gitignored; publish only the tables you intend to
  share.
- FoldX and Rosetta parameter files may be licence-restricted; do not commit
  them.
