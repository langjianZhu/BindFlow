"""Figures and a human-readable report for a completed run."""

from __future__ import annotations

import json
import logging
import re
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from .config import Config
from .consensus import Combination, ConsensusSite
from .legacy_export import export_legacy_ranking
from .structure import Structure

_MUT_RE = re.compile(r"([A-Z])([A-Za-z0-9])(-?\d+)([A-Za-z]?)([A-Z])")


def _read_csv(path: Path) -> Optional[pd.DataFrame]:
    if not path.exists() or path.stat().st_size == 0:
        return None
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return None


def _mutation_frame(designs: pd.DataFrame) -> pd.DataFrame:
    rows: List[Dict[str, object]] = []
    for text in designs.get("mutations", pd.Series(dtype=str)).fillna(""):
        for part in str(text).split(","):
            part = part.strip()
            if not part:
                continue
            m = _MUT_RE.match(part)
            if not m:
                continue
            wt, chain, pos, icode, mut = m.groups()
            rows.append({"chain": chain, "pos": int(pos), "icode": icode,
                         "wt": wt, "mut": mut})
    return pd.DataFrame(rows)


def plot_mutation_distribution(designs: pd.DataFrame, out_stem: Path) -> Optional[Path]:
    frame = _mutation_frame(designs)
    if frame.empty:
        return None
    frame["site"] = frame["chain"] + frame["pos"].astype(str) + frame["icode"].fillna("")
    counts = frame.groupby(["site", "chain", "pos", "wt", "mut"]).size().reset_index(name="count")
    sites = (counts[["site", "chain", "pos"]].drop_duplicates()
             .sort_values(["chain", "pos"]))
    pivot = counts.pivot_table(index="site", columns="mut", values="count",
                               aggfunc="sum", fill_value=0)
    pivot = pivot.reindex(sites["site"].tolist()).fillna(0)
    fig, ax = plt.subplots(figsize=(max(6, 0.65 * len(pivot) + 3), 4.8))
    pivot.plot(kind="bar", stacked=True, ax=ax, width=0.75, edgecolor="white", linewidth=0.4)
    ax.set_title("Mutation distribution across designed sequences", fontsize=12)
    ax.set_xlabel("Position (chain + PDB residue number)", fontsize=10)
    ax.set_ylabel("Number of designs", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="x", rotation=45, labelsize=8)
    ax.legend(title="Substitution", fontsize=8, title_fontsize=9,
              loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    pdf = out_stem.with_suffix(".pdf")
    png = out_stem.with_suffix(".png")
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf


def plot_ddg(ranking: pd.DataFrame, out_stem: Path, label_col: str = "mutations") -> Optional[Path]:
    if ranking.empty or "ddg" not in ranking:
        return None
    values = pd.to_numeric(ranking["ddg"], errors="coerce").dropna()
    if values.empty:
        return None
    fig, ax = plt.subplots(figsize=(5.5, 4.0))
    ax.hist(values, bins=min(20, max(5, len(values) // 2)), color="#4C78A8",
            edgecolor="white", linewidth=0.6)
    ax.axvline(0, color="#333333", linestyle="--", linewidth=1)
    ax.set_xlabel("ΔΔG (kcal/mol; negative = tighter binding)", fontsize=10)
    ax.set_ylabel("Number of mutants", fontsize=10)
    ax.set_title("Predicted ΔΔG distribution", fontsize=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    pdf = out_stem.with_suffix(".pdf")
    png = out_stem.with_suffix(".png")
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return pdf


def _md_table(df: pd.DataFrame, columns: Sequence[str], max_rows: int = 20) -> str:
    sub = df[[c for c in columns if c in df.columns]].head(max_rows)
    if sub.empty:
        return "_No rows._\n"
    headers = list(sub.columns)
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join(["---"] * len(headers)) + "|"]
    for _, row in sub.iterrows():
        cells = []
        for h in headers:
            value = row[h]
            if isinstance(value, float):
                cells.append(f"{value:.2f}")
            else:
                cells.append(str(value))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def generate_report(
    cfg: Config,
    run_dir: Path,
    structure: Optional[Structure],
    sites: Sequence[ConsensusSite],
    combinations: Sequence[Combination],
    top_n: int,
    logger: logging.Logger,
) -> Path:
    reports = Path(run_dir) / "03_reports"
    figures = reports / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    # Keep the user-facing result tables in the report directory as well as in
    # 02_scoring, so 03_reports is a self-contained place to open the results.
    scoring_dir = Path(run_dir) / "02_scoring"
    final_copy = None
    if (scoring_dir / "final_ranking.csv").exists():
        final_copy = reports / "final_ranking.csv"
        shutil.copy2(scoring_dir / "final_ranking.csv", final_copy)
    if (scoring_dir / "candidates_for_wetlab.csv").exists():
        shutil.copy2(scoring_dir / "candidates_for_wetlab.csv",
                     reports / "candidates_for_wetlab.csv")
    designs = _read_csv(Path(run_dir) / "01_mpnn" / "designs.csv")
    ranking = _read_csv(Path(run_dir) / "02_scoring" / "final_ranking.csv")
    wt = _read_csv(Path(run_dir) / "02_scoring" / "wt_summary.csv")
    failures = _read_csv(Path(run_dir) / "02_scoring" / "failures.csv")
    summary = {}
    summary_path = Path(run_dir) / "02_scoring" / "run_summary.json"
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            summary = {}

    legacy_files: List[Path] = []
    if cfg.report.write_legacy:
        pairs = cfg.report.legacy_pairs or cfg.scoring.foldx.get("interaction_pairs") or []
        for method in cfg.report.legacy_methods:
            try:
                path = export_legacy_ranking(run_dir, pairs, method)
                if path is not None:
                    legacy_files.append(path)
            except Exception as exc:  # noqa: BLE001 - report generation must not fail
                logger.warning("Could not write legacy %s ranking: %s", method, exc)

    if designs is not None:
        plot_mutation_distribution(designs, figures / "mutation_distribution")
    if ranking is not None:
        plot_ddg(ranking, figures / "ddg_distribution")

    lines: List[str] = []
    lines.append(f"# BindFlow report: {cfg.project.name}\n")
    lines.append(f"- Mode: `{cfg.project.mode}`")
    lines.append(f"- Scoring engine: `{cfg.scoring.engine}`")
    lines.append(f"- Structure: `{cfg.inputs.complex_pdb}`")
    if structure is not None:
        lines.append(f"- Chains: `{', '.join(structure.chains)}`")
    lines.append(f"- Designs parsed: {0 if designs is None else len(designs)}")
    lines.append(f"- Consensus sites: {len(sites)}")
    lines.append(f"- Mutant combinations: {len(combinations)}")
    lines.append("")

    if wt is not None and not wt.empty:
        row = wt.iloc[0]
        lines.append("## WT control\n")
        lines.append(
            f"WT score: median={row.get('median')}, mean={row.get('mean')}, "
            f"sd={row.get('sd')}, n={row.get('n')}."
        )
        if row.get("n", 0) and int(row.get("n", 0)) < 3:
            lines.append("\n> Only one or two WT replicates were available; treat ΔΔG "
                         "confidence intervals as indicative.\n")
        lines.append("")

    lines.append("## Consensus sites\n")
    if sites:
        site_rows = pd.DataFrame([{
            "site": s.display,
            "chains": "/".join(s.chains),
            "count": s.count,
            "frequency": s.frequency,
            "symmetric": s.symmetric,
        } for s in sites])
        lines.append(_md_table(site_rows, ["site", "chains", "count", "frequency", "symmetric"]))
    else:
        lines.append("_No consensus sites._\n")

    lines.append("\n## Ranked candidates\n")
    if ranking is not None and not ranking.empty:
        cols = ["rank", "mutations", "n_runs", "score_median", "ddg",
                "ddg_ci_low", "ddg_ci_high", "engine"]
        lines.append(_md_table(ranking, cols, max_rows=top_n))
        lines.append("\nFull table: `02_scoring/final_ranking.csv`. "
                     f"Wet-lab shortlist: `02_scoring/candidates_for_wetlab.csv`.\n")
    else:
        lines.append("_No scored mutants. See `02_scoring/failures.csv`._\n")

    lines.append("\n## Result files\n")
    if final_copy is not None:
        lines.append("- `final_ranking.csv` — copy of `02_scoring/final_ranking.csv`")
    if (reports / "candidates_for_wetlab.csv").exists():
        lines.append("- `candidates_for_wetlab.csv` — top candidates for experimental follow-up")
    lines.append("")

    lines.append("\n## Figures\n")
    for name in ("mutation_distribution", "ddg_distribution"):
        png = figures / f"{name}.png"
        if png.exists():
            lines.append(f"![{name}](figures/{name}.png)\n")

    if legacy_files:
        lines.append("\n## Legacy-format table\n")
        pairs = cfg.report.legacy_pairs or cfg.scoring.foldx.get("interaction_pairs") or []
        pair_text = " + ".join("-".join(p) for p in pairs)
        lines.append(
            f"Old-style `Model_ID, Mutations, Run_ID, Total_Energy, ddG` table(s) "
            f"using the interface pairs **{pair_text}**. These are for comparison with "
            "the original pipeline; the primary ranking above uses the configured "
            "`scoring.foldx.interaction_pairs` with median/CI statistics.\n"
        )
        for path in legacy_files:
            lines.append(f"- `{path.name}`")
        lines.append("")

    if failures is not None and not failures.empty:
        lines.append("\n## Failures\n")
        lines.append(f"{len(failures)} model(s) failed. First rows:\n")
        lines.append(_md_table(failures, list(failures.columns), max_rows=10))

    lines.append("\n## Warnings\n")
    warnings = summary.get("warnings") or cfg.warnings
    if warnings:
        for warning in warnings:
            lines.append(f"- {warning}")
    else:
        lines.append("_None._")
    lines.append("")

    lines.append("\n## Reproducibility\n")
    lines.append("- Configuration: `00_config/config.yaml`")
    lines.append("- Manifest with input hashes and tool versions: `manifest.json`")
    lines.append("- Command log: `logs/`")
    lines.append("- Re-run with: `bindflow run --config 00_config/config.yaml --resume`\n")

    report_path = reports / "report.md"
    report_path.write_text("\n".join(lines), encoding="utf-8")
    logger.info("Report written to %s", report_path)
    return report_path
