"""Summary statistics used for ranking.

Why not "best of N runs"?  Taking the minimum across stochastic engine runs is a
selection bias: it improves every mutant by an amount that grows with N, and the
WT control is usually not given the same treatment.  BindFlow therefore reports
the median (default) or mean across replicates and a bootstrap confidence
interval for the mutant-minus-WT difference.
"""

from __future__ import annotations

import math
import random
import statistics
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


def summarize(values: Sequence[float]) -> Dict[str, Optional[float]]:
    vals = [float(v) for v in values if v is not None and not math.isnan(float(v))]
    if not vals:
        return {"n": 0, "median": None, "mean": None, "sd": None, "min": None, "max": None}
    sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return {
        "n": len(vals),
        "median": statistics.median(vals),
        "mean": statistics.mean(vals),
        "sd": sd,
        "min": min(vals),
        "max": max(vals),
    }


def _stat(values: Sequence[float], statistic: str) -> float:
    if statistic == "mean":
        return statistics.mean(values)
    return statistics.median(values)


def _percentile(sorted_values: Sequence[float], q: float) -> float:
    if not sorted_values:
        return float("nan")
    if len(sorted_values) == 1:
        return sorted_values[0]
    pos = (len(sorted_values) - 1) * q
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_values[lo]
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (pos - lo)


def bootstrap_ci(
    values: Sequence[float],
    statistic: str = "median",
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 0,
) -> Tuple[Optional[float], Optional[float]]:
    vals = [float(v) for v in values if v is not None and not math.isnan(float(v))]
    if not vals:
        return None, None
    if len(vals) == 1:
        return vals[0], vals[0]
    rng = random.Random(seed)
    boot = []
    for _ in range(n_boot):
        sample = [vals[rng.randrange(len(vals))] for _ in vals]
        boot.append(_stat(sample, statistic))
    boot.sort()
    return _percentile(boot, alpha / 2), _percentile(boot, 1 - alpha / 2)


def difference_summary(
    mutant_values: Sequence[float],
    wt_values: Sequence[float],
    statistic: str = "median",
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 0,
) -> Dict[str, Optional[float]]:
    """ΔΔG = mutant score - WT score (more negative = tighter binding)."""
    mut = [float(v) for v in mutant_values if v is not None and not math.isnan(float(v))]
    wt = [float(v) for v in wt_values if v is not None and not math.isnan(float(v))]
    if not mut or not wt:
        return {
            "n_mut": len(mut), "n_wt": len(wt),
            "mut_stat": None, "wt_stat": None,
            "ddg": None, "ddg_ci_low": None, "ddg_ci_high": None,
        }
    point = _stat(mut, statistic) - _stat(wt, statistic)
    rng = random.Random(seed)
    boot = []
    for _ in range(n_boot):
        mut_sample = [mut[rng.randrange(len(mut))] for _ in mut]
        wt_sample = [wt[rng.randrange(len(wt))] for _ in wt]
        boot.append(_stat(mut_sample, statistic) - _stat(wt_sample, statistic))
    boot.sort()
    return {
        "n_mut": len(mut),
        "n_wt": len(wt),
        "mut_stat": _stat(mut, statistic),
        "wt_stat": _stat(wt, statistic),
        "ddg": point,
        "ddg_ci_low": _percentile(boot, alpha / 2),
        "ddg_ci_high": _percentile(boot, 1 - alpha / 2),
    }


def benjamini_hochberg(pvalues: Iterable[Optional[float]]) -> List[Optional[float]]:
    """BH q-values; None is preserved for missing p-values."""
    vals = list(pvalues)
    q: List[Optional[float]] = [None] * len(vals)
    indexed = [(i, p) for i, p in enumerate(vals) if p is not None]
    if not indexed:
        return q
    indexed.sort(key=lambda x: x[1])
    m = len(indexed)
    prev = 1.0
    for rank, (idx, p) in enumerate(reversed(indexed), 1):
        k = m - rank + 1
        value = min(prev, p * m / k)
        q[idx] = value
        prev = value
    return q
