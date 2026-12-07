"""Reconstruct the legacy FoldX ranking table from stored raw energies.

The original pipeline wrote only ``Model_ID, Mutations, Run_ID, Total_Energy,
ddG`` and selected the best of several stochastic runs.  BindFlow stores every
per-run, per-chain-pair energy in ``02_scoring/raw_scores.csv``; this module
re-aggregates those values under a caller-specified pair set and statistic,
without re-running FoldX.
"""

from __future__ import annotations

import csv
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd


def parse_pairs(detail: str) -> Dict[str, float]:
    out: Dict[str, float] = {}
    for part in str(detail or "").split(";"):
        part = part.strip()
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        try:
            out[key.strip()] = float(value)
        except ValueError:
            pass
    return out


def total_for_row(detail: str, pairs: Sequence[Tuple[str, str]]) -> Optional[float]:
    values = parse_pairs(detail)
    total = 0.0
    for a, b in pairs:
        key = f"{a}:{b}"
        alt = f"{b}:{a}"
        if key in values:
            total += values[key]
        elif alt in values:
            total += values[alt]
        else:
            return None
    return total


def aggregate(values: List[float], method: str) -> Tuple[float, int]:
    if method == "best":
        idx = min(range(len(values)), key=lambda i: values[i])
        return values[idx], idx
    return statistics.median(values), -1


def export_legacy_ranking(
    run_dir: Path,
    pairs: Sequence[Sequence[str]],
    method: str = "best",
    out_path: Optional[Path] = None,
) -> Optional[Path]:
    """Write a legacy-format ranking; return the path or None if not applicable."""
    run_dir = Path(run_dir)
    scoring = run_dir / "02_scoring"
    raw_path = scoring / "raw_scores.csv"
    wt_path = scoring / "wt_scores.csv"
    plan_path = scoring / "mutants_plan.csv"
    if not all(p.exists() for p in (raw_path, wt_path, plan_path)):
        return None
    raw = pd.read_csv(raw_path)
    wt = pd.read_csv(wt_path)
    plan = pd.read_csv(plan_path)
    if raw.empty or wt.empty:
        return None
    if "detail" not in raw.columns or not raw["detail"].fillna("").str.contains("=").any():
        return None

    pairs_t = [tuple(p) for p in pairs]  # type: ignore[misc]
    label_col = "label" if "label" in plan.columns else "mutations"
    labels = dict(zip(plan["mutant_id"], plan[label_col]))

    def totals(frame: pd.DataFrame) -> pd.DataFrame:
        rows = []
        for _, row in frame.iterrows():
            total = total_for_row(str(row.get("detail", "")), pairs_t)
            if total is not None:
                rows.append({"mutant_id": int(row["mutant_id"]),
                             "run_id": int(row["run_id"]), "total": total})
        return pd.DataFrame(rows)

    mutant_totals = totals(raw)
    wt_totals = totals(wt)
    if mutant_totals.empty or wt_totals.empty:
        return None

    wt_value, _ = aggregate(wt_totals["total"].tolist(), method)
    rows = []
    for mutant_id, group in mutant_totals.groupby("mutant_id"):
        value, idx = aggregate(group["total"].tolist(), method)
        run_id = int(group.iloc[idx]["run_id"]) if idx >= 0 else int(group.iloc[0]["run_id"])
        rows.append({
            "Model_ID": int(mutant_id),
            "Mutations": labels.get(mutant_id, "Unknown"),
            "Run_ID": run_id,
            "Total_Energy": round(value, 2),
            "ddG": round(value - wt_value, 2),
        })
    rows.sort(key=lambda r: r["ddG"])

    out = Path(out_path) if out_path else run_dir / "03_reports" / f"final_ranking_legacy_{method}.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["Model_ID", "Mutations", "Run_ID", "Total_Energy", "ddG"])
        writer.writeheader()
        writer.writerows(rows)
    return out
