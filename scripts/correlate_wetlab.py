#!/usr/bin/env python3
"""Correlate BindFlow predictions with wet-lab measurements.

Example
-------
python scripts/correlate_wetlab.py \
  --ranking runs/project/02_scoring/final_ranking.csv \
  --experimental wetlab.csv \
  --exp-col value --exp-direction lower_is_better \
  --out runs/project/03_reports/wetlab_correlation.json

The experimental CSV must contain a key column matching `mutations`
(e.g. "IC6S" or "IC6S,YC9P") and a numeric measurement column.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import List, Optional, Tuple

import pandas as pd


def _rank(values: List[float]) -> List[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(x: List[float], y: List[float]) -> Optional[float]:
    if len(x) < 3:
        return None
    rx, ry = _rank(x), _rank(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else None


def top_k_overlap(pred: List[str], exp: List[str], k: int) -> Optional[float]:
    if len(pred) < k or len(exp) < k:
        return None
    return len(set(pred[:k]) & set(exp[:k])) / k


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranking", required=True)
    parser.add_argument("--experimental", required=True)
    parser.add_argument("--id-col", default="mutations")
    parser.add_argument("--pred-col", default="ddg")
    parser.add_argument("--exp-col", required=True)
    parser.add_argument("--exp-direction", choices=("lower_is_better", "higher_is_better"),
                        default="lower_is_better",
                        help="how the experimental value relates to binding strength")
    parser.add_argument("--top-k", type=int, default=5)
    parser.add_argument("--out", default=None)
    args = parser.parse_args()

    ranking = pd.read_csv(args.ranking)
    experimental = pd.read_csv(args.experimental)
    if args.id_col not in ranking.columns:
        raise SystemExit(f"{args.id_col!r} not in ranking columns: {list(ranking.columns)}")
    if args.exp_col not in experimental.columns:
        raise SystemExit(f"{args.exp_col!r} not in experimental columns: {list(experimental.columns)}")

    merged = ranking.merge(experimental, on=args.id_col, suffixes=("_pred", "_exp"))
    merged = merged.dropna(subset=[args.pred_col, args.exp_col])
    if merged.empty:
        raise SystemExit("No overlapping ids between ranking and experimental table.")

    pred = merged[args.pred_col].astype(float).tolist()
    exp_values = merged[args.exp_col].astype(float).tolist()
    # Align directions so a positive Spearman means "better prediction, better
    # measurement".  Predicted ddG is lower-is-better.  For a lower-is-better
    # experiment (Kd), use the raw value; for a higher-is-better experiment
    # (activity), flip its sign.
    signed_exp = exp_values if args.exp_direction == "lower_is_better" else [-v for v in exp_values]
    rho = spearman(pred, signed_exp)

    ranked_pred = merged.sort_values(args.pred_col, ascending=True)[args.id_col].tolist()
    ranked_exp = merged.sort_values(args.exp_col,
                                    ascending=args.exp_direction == "lower_is_better")[args.id_col].tolist()
    overlap = top_k_overlap(ranked_pred, ranked_exp, args.top_k)

    result = {
        "n_matched": int(len(merged)),
        "spearman": rho,
        "top_k": args.top_k,
        "top_k_overlap": overlap,
        "pred_col": args.pred_col,
        "exp_col": args.exp_col,
        "exp_direction": args.exp_direction,
        "note": "Spearman with n < 10 is indicative only; report the matched table and the "
                "direction convention.",
    }
    print(json.dumps(result, indent=2))
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        merged.to_csv(out.with_suffix(".matched.csv"), index=False)
        print(f"Wrote {out} and {out.with_suffix('.matched.csv')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
