#!/usr/bin/env python3
"""Export a legacy-style FoldX ranking from a BindFlow run.

The old `Final_Affinity_BestOfRuns.csv` used columns
`Model_ID, Mutations, Run_ID, Total_Energy, ddG` and summed a fixed set of
chain pairs.  BindFlow stores every per-run, per-pair energy in
`02_scoring/raw_scores.csv`, so the old table can be reconstructed without
re-running FoldX.

Examples
--------
# sum two chain pairs, median of the available runs
python scripts/export_legacy_ranking.py --run-dir runs/my_run \
  --pairs A,B B,C --method median

# reproduce the old biased "best of runs" selection
python scripts/export_legacy_ranking.py --run-dir runs/my_run \
  --pairs A,B B,C --method best
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bindflow.legacy_export import export_legacy_ranking  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--pairs", nargs="+", default=["A,B", "B,C"],
                        help="chain pairs to sum, e.g. A,B B,C")
    parser.add_argument("--method", choices=("median", "best"), default="best")
    parser.add_argument("--out", default=None)
    args = parser.parse_args()

    pairs = [p.split(",") for p in args.pairs]
    out = export_legacy_ranking(Path(args.run_dir), pairs, args.method,
                                Path(args.out) if args.out else None)
    if out is None:
        raise SystemExit("No usable FoldX raw scores found for the requested pairs.")
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
