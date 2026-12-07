# Publishing BindFlow on GitHub

This directory is the clean public snapshot. It contains code, tests, docs,
templates and the one-click setup script — **no experimental data, run outputs,
patent notes or third-party binaries**.

## Before you push

- [ ] Decide the licence. This snapshot uses MIT (`LICENSE`). Change it now if
      you prefer Apache-2.0 or a proprietary licence.
- [ ] If a patent has not been filed, publish only after consulting your
      technology-transfer office. Uploading code is a public disclosure.
- [ ] Choose the repository name, owner and visibility.
- [ ] Do not add `legacy/`, `runs/`, `validation/`, `tools/smina`, `env.sh`,
      FoldX/Rosetta binaries or licence files.

## Create and push

```bash
cd 03_BindFlow_github

git init -b main
git add .
git commit -m "Initial public release of BindFlow"

# Option A: create an empty repo in the GitHub web UI, then:
git remote add origin git@github.com:<owner>/BindFlow.git
git push -u origin main

# Option B: with the GitHub CLI authenticated:
gh repo create BindFlow --public --source=. --remote=origin --push
```

After the first push, GitHub Actions runs `.github/workflows/ci.yml`
(Python 3.9/3.10/3.11, unit tests, CLI smoke test).

## Suggested repository settings

- Description: `Structure-guided consensus design and multi-engine rescoring
  for protein, peptide and small-molecule affinity optimisation.`
- Topics: `protein-design`, `ligandmpnn`, `foldx`, `rosetta`, `smina`,
  `protein-engineering`, `computational-biology`.
- Enable Issues.
- Add a release tag `v0.1.0` once the first push is green.

## User-facing installation

The README points users to:

```bash
bash scripts/setup_ligandmpnn_env.sh
source env.sh
bindflow init --mode p2p --out my_project --name my_target
bindflow doctor --config my_project/config.yaml
```

FoldX and Rosetta are not distributed; users must obtain their own licences.
CUDA/PyTorch and the NVIDIA driver are the user's responsibility. These points
are documented in `README.md`, `docs/deployment.md` and
`THIRD_PARTY_LICENSES.md`.

## If you want a private repo first

Use `gh repo create BindFlow --private ...` or the web UI with **Private**.
Invite collaborators manually. You can flip it to public after the patent or
manuscript decision.
