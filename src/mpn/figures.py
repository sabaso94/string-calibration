"""The four README figures, the supplementary results page and the headline sentence.

All figures read the tables written by the analysis and fix rules
(``results/<run>/``). Colours follow the entity, never its rank: little-,
typical- and well-studied groups always get the same three hues.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

TEXT, TEXT_2, GRID = "#191919", "#666666", "#e5e5e5"
GROUP_COLORS = {"little": "#257de0", "typical": "#f47230", "well": "#00b894"}
GROUP_NAMES = {"little": "Little-studied", "typical": "Typical", "well": "Well-studied"}
ORGANISM_COLORS = {"9606": "#257de0", "4932": "#f47230"}
ORGANISM_NAMES = {"9606": "Human", "4932": "Yeast"}
VERSION_COLORS = {"before": "#9c9c9c", "after": "#257de0"}
TABLES = ("reliability", "below150", "auroc", "or", "counts")
HEADLINE = (("reactome_human", "Human functional: Reactome"),
            ("corum_strict_human", "Human physical: CORUM-strict"),
            ("gobp_yeast", "Yeast functional: GO biological process"))
SCORE_NAMES = {"recomputed": "recomputed score", "no_database": "score without database evidence"}
import matplotlib.ticker  # noqa: E402
PRIOR, FLOOR = 0.041, 0.149

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": TEXT_2, "axes.labelcolor": TEXT, "xtick.color": TEXT_2,
    "ytick.color": TEXT_2, "text.color": TEXT, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
    "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
})


# ------------------------------------------------------------------ loading


def load_tables(results_dir: Path) -> dict:
    """{"analyses": {id: {table: df}}, "fix": {target: {...}}, "params": dict}."""
    d = Path(results_dir)
    analyses = {}
    for path in sorted(d.glob("or_*.tsv")):
        aid = path.stem[3:]
        analyses[aid] = {t: _read(d / f"{t}_{aid}.tsv") for t in TABLES}
    fix = {}
    for path in sorted((d / "fix").glob("*_report.tsv")):
        target = path.name[: -len("_report.tsv")]
        fix[target] = {k: _read(d / "fix" / f"{target}_{k}.tsv") for k in ("or", "reliability")}
        fix[target]["report"] = _kv(_read(path))
    params = json.loads((d / "fix_params.json").read_text()) if (d / "fix_params.json").exists() else {}
    return {"analyses": analyses, "fix": fix, "params": params}


def _read(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def _kv(df: pd.DataFrame) -> dict:
    return dict(zip(df["key"], df["value"])) if len(df) else {}


def _counts(tables: dict, aid: str) -> dict:
    return _kv(tables["analyses"][aid]["counts"])


def _or_row(tables: dict, aid: str, level: str = "little", depth_matched: bool = True) -> pd.Series | None:
    o = tables["analyses"].get(aid, {}).get("or", pd.DataFrame())
    if o.empty:
        return None
    r = o[(o.level.astype(str) == level) & (o.depth_matched.astype(bool) == depth_matched)]
    return None if r.empty else r.iloc[0]


# --------------------------------------------------------------- sentence


def headline_sentence(or_row: pd.Series) -> str:
    """The README's ratio sentence; the same words whichever way the estimate points.

    It speaks of odds, not rates: the same-score odds ratio is not a ratio of
    confirmation rates once those rates are high.
    """
    return (f"At the same STRING score, the odds that a link of a little-studied protein is confirmed by the "
            f"reference are {or_row['estimate']:.2f} times the odds for a link of a well-studied protein "
            f"(95% interval {or_row['lo']:.2f}–{or_row['hi']:.2f}).")


# ---------------------------------------------------------------- drawing


def _curve(ax, rel: pd.DataFrame, color: str, label: str) -> None:
    r = rel[rel.drawn.astype(bool)].sort_values("mean_score")
    ax.plot(r.mean_score, r.observed, color=color, lw=2, marker="o", ms=4.5, mec="white", mew=1, label=label)


def _below(ax, b150: pd.DataFrame, group: str, color: str, dx: float = 0.0) -> None:
    r = b150[b150.group.astype(str) == group] if len(b150) else b150
    if r.empty:
        return
    y = float(r.observed.iloc[0])
    x = 0.095 + dx
    ax.errorbar([x], [y], xerr=[[x - PRIOR], [FLOOR - x]], fmt="D", ms=4.5, color=color, mfc="white",
                mew=1.5, elinewidth=1, capsize=0)


def _axes_style(ax, title: str, xlabel: str = "STRING score (bin mean)") -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(bottom=0)
    ax.set_title(title, loc="left", fontsize=9.5, color=TEXT)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Share of true pairs")


def fig1_kegg(tables: dict) -> plt.Figure:
    """STRING's own KEGG benchmark, reproduced: score without database evidence against KEGG."""
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), sharey=True)
    for ax, (aid, title) in zip(axes, (("kegg_human", "Human: KEGG pathways"), ("kegg_yeast", "Yeast: KEGG pathways"))):
        t = tables["analyses"].get(aid)
        ax.plot([0, 1], [0, 1], ls="--", lw=1, color=TEXT_2, label="Score = share of true pairs")
        if t is not None and len(t["reliability"]):
            _curve(ax, t["reliability"][t["reliability"].group.astype(str) == "all"], GROUP_COLORS["little"],
                   "All pairs")
            _below(ax, t["below150"], "all", GROUP_COLORS["little"])
        _axes_style(ax, title, "Score without database evidence (bin mean)")
        ax.set_ylim(0, 1)
    axes[0].legend(loc="upper left")
    fig.text(0.01, 0.005, "Diamond: pairs below 150 (unlisted), drawn across the score range 0.041–0.149.",
             fontsize=7.5, color=TEXT_2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig


def _forest(ax, rows: list[tuple[str, pd.Series | None, str]], xlabel: str) -> None:
    rows = [r for r in rows if r[1] is not None]
    y = np.arange(len(rows))[::-1]
    for yy, (label, r, color) in zip(y, rows):
        ax.plot([r["lo"], r["hi"]], [yy, yy], color=color, lw=2, solid_capstyle="round")
        ax.plot([r["estimate"]], [yy], "o", color=color, ms=5.5, mec="white", mew=1)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.axvline(1, color=TEXT_2, lw=1, ls="--")
    ax.set_xscale("log")
    lo = min(min(r[1]["lo"] for r in rows), 1) if rows else 0.5
    hi = max(max(r[1]["hi"] for r in rows), 1) if rows else 2
    ticks = [t for t in (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50) if lo / 1.6 <= t <= hi * 1.6]
    ax.set_xlim(lo / 1.25, hi * 1.25)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel(xlabel)
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)


def fig2_headline(tables: dict) -> plt.Figure:
    """Reliability curves by study group on the three headline references, plus the odds ratios."""
    fig = plt.figure(figsize=(11, 7))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.15, 0.85], hspace=0.45)
    for k, (aid, title) in enumerate(HEADLINE):
        ax = fig.add_subplot(grid[0, k])
        t = tables["analyses"].get(aid)
        if t is not None and len(t["reliability"]):
            for g, color in GROUP_COLORS.items():
                _curve(ax, t["reliability"][t["reliability"].group.astype(str) == g], color, GROUP_NAMES[g])
                _below(ax, t["below150"], g, color, dx={"little": -0.02, "typical": 0, "well": 0.02}[g])
        score = SCORE_NAMES.get(_counts(tables, aid).get("score", ""), "score") if t is not None else "score"
        _axes_style(ax, title, f"{score.capitalize()} (bin mean)")
        if k == 0:
            ax.legend(loc="upper left")
    ax = fig.add_subplot(grid[1, :])
    rows = []
    shorts = {"reactome_human": "Reactome (human)", "corum_strict_human": "CORUM-strict (human)",
              "gobp_yeast": "GO BP (yeast)"}
    for aid, title in HEADLINE:
        short = shorts[aid]
        for dm, tag in ((True, "matched on annotation depth"), (False, "not matched")):
            rows.append((f"{short}, {tag}", _or_row(tables, aid, "little", dm), GROUP_COLORS["little"]))
    _forest(ax, rows, "Same-score odds ratio, little- vs well-studied (log scale; 1 = equally reliable)")
    ax.set_title("Same-score odds ratio with 95% interval", loc="left", fontsize=9.5)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.94, bottom=0.08, wspace=0.3)
    # The forest labels are long: give them their own left margin so none is cut off.
    pos = ax.get_position()
    ax.set_position([0.34, pos.y0, 0.98 - 0.34, pos.height])
    return fig


def fig3_supporting(tables: dict) -> plt.Figure:
    """Supporting tests: each channel against experiments, and yeast against human (physical)."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.2, 1]})
    rows = []
    for aid, name in (("channels_reactome_human", "Reactome"), ("channels_corum_strict_human", "CORUM-strict"),
                      ("channels_gobp_yeast", "GO BP (yeast)"), ("channels_kegg_human", "KEGG (human)"),
                      ("channels_kegg_yeast", "KEGG (yeast)")):
        o = tables["analyses"].get(aid, {}).get("or", pd.DataFrame())
        if o.empty:
            continue
        for _, r in o[o.depth_matched.astype(bool)].iterrows():
            rows.append((f"{name}: {r['level']}", r, GROUP_COLORS["little"]))
    if rows:
        _forest(a, rows, "Same-score odds ratio against experiments")
    else:
        a.text(0.5, 0.5, "No channel had enough pairs", ha="center", va="center", transform=a.transAxes)
    a.set_title("Each channel's own score against the experiments channel", loc="left", fontsize=9.5)

    t = tables["analyses"].get("yeast_vs_human_cp")
    if t is not None and len(t["reliability"]):
        rel = t["reliability"]
        for org, color in ORGANISM_COLORS.items():
            _curve(b, rel[rel.organism.astype(str) == org], color, ORGANISM_NAMES[org])
        r = _or_row(tables, "yeast_vs_human_cp", "4932", True)
        if r is not None:
            b.text(0.03, 0.76, f"Same-score odds ratio, yeast vs human:\n{r['estimate']:.2f} (95% interval "
                   f"{r['lo']:.2f}–{r['hi']:.2f})", transform=b.transAxes, ha="left", va="top", fontsize=8,
                   color=TEXT_2)
        b.legend(loc="upper left")
    _axes_style(b, "Physical links on Complex Portal, yeast and human", "Score without database evidence (bin mean)")
    fig.tight_layout()
    return fig


def fig4_fix(tables: dict) -> plt.Figure:
    """The correction before and after, on proteins held out of the fit and on a second reference."""
    order = ("9606_functional", "9606_physical", "4932_functional")
    targets = sorted((t for t, v in tables["fix"].items() if len(v["or"])),
                     key=lambda t: order.index(t) if t in order else len(order))
    refs = {"kegg_human": "KEGG (human)", "kegg_yeast": "KEGG (yeast)", "cp_human": "Complex Portal (human)"}
    if not targets:
        fig, ax = plt.subplots(figsize=(6, 2))
        ax.axis("off")
        ax.text(0.5, 0.5, "No correction was fitted: no gap and no drifting channel.", ha="center", va="center")
        return fig
    fig, axes = plt.subplots(1, len(targets), figsize=(4.2 * len(targets), 3.4), squeeze=False)
    names = {"9606_functional": "Human functional", "9606_physical": "Human physical", "4932_functional": "Yeast functional"}
    for ax, target in zip(axes[0], targets):
        o = tables["fix"][target]["or"]
        rep = tables["fix"][target]["report"]
        rows = []
        for stage, label in (("held_out_folds", "Held-out proteins"), ("second_reference", refs.get(rep.get("second_reference", ""), rep.get("second_reference", "")))):
            for version in ("before", "after"):
                r = o[(o.stage == stage) & (o.version == version)]
                if len(r):
                    rows.append((f"{label}, {version}", r.iloc[0], VERSION_COLORS[version]))
        _forest(ax, rows, "Odds ratio, little- vs well-studied")
        shipped = str(rep.get("accepted", "")) == "True"
        try:
            err = f"{float(rep['abs_error_before']):.3f} → {float(rep['abs_error_after']):.3f}"
        except (KeyError, ValueError):
            err = "n/a"
        check = refs.get(rep.get("absolute_check", ""), rep.get("absolute_check", ""))
        ax.text(0.0, 1.02, f"{check.split(' (')[0]} calibration error {err}", transform=ax.transAxes, ha="left", va="bottom",
                fontsize=7.5, color=TEXT_2)
        ax.set_title(f"{names.get(target, target)}: {'passed both checks' if shipped else 'failed the checks'}", loc="left",
                     fontsize=9.5, pad=16)
    fig.text(0.01, 0.01, "Grey: before the correction. Blue: after. Held-out rows: pairs of proteins left out of the "
             "fit (5-fold split). Second-reference rows: parameters fitted on all proteins of the fit reference.",
             fontsize=7.5, color=TEXT_2)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


# ------------------------------------------------------------ results page


def _md_table(df: pd.DataFrame, floatfmt: str = "{:.3g}") -> str:
    if df is None or df.empty:
        return "_(empty)_\n"
    cols = list(df.columns)

    def fmt(v):
        return floatfmt.format(v) if isinstance(v, float) and np.isfinite(v) else str(v)

    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    lines += ["| " + " | ".join(fmt(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines) + "\n"


def results_md(tables: dict) -> str:
    """docs/results.md: every analysis's odds ratios, AUROC, below-150 rates and counts, and the fix reports."""
    out = ["# Supplementary results", "",
           "Generated by the pipeline (`snakemake all`). Odds ratios are same-score odds ratios from the "
           "calibration model, with 95% protein-level bootstrap intervals; no p-values are computed. AUROC is "
           "computed among listed pairs (score ≥ 150). Terms are defined in [GLOSSARY.md](../GLOSSARY.md).", ""]
    out += ["## Headline", ""]
    for aid, title in HEADLINE:
        r = _or_row(tables, aid)
        if r is not None:
            out.append(f"- {title} (`{aid}`): {headline_sentence(r)}")
    out.append("")
    sections = (("Headline and absolute check", lambda a: not a.startswith(("channels_", "group_by_", "grid_", "sens_", "yeast_vs"))),
                ("Channel test", lambda a: a.startswith("channels_")),
                ("Study groups within each channel", lambda a: a.startswith("group_by_channel_")),
                ("Yeast against human", lambda a: a.startswith("yeast_vs")),
                ("Both proteins' study groups", lambda a: a.startswith("grid_")),
                ("Sensitivity runs", lambda a: a.startswith("sens_")))
    for name, keep in sections:
        out += [f"## {name}", ""]
        for aid, t in tables["analyses"].items():
            if not keep(aid):
                continue
            counts = _kv(t["counts"])
            out += [f"### `{aid}`", ""]
            out.append(f"Reference `{counts.get('reference', counts.get('9606_reference', ''))}`; "
                       f"score `{counts.get('score', 'channel scores')}`; fit status: {counts.get('fit_status', '')}.")
            rel = t["reliability"]
            rel = rel[rel.drawn.astype(bool)].drop(columns=["drawn"]) if len(rel) else rel
            out += ["", "Odds ratios:", "", _md_table(t["or"]), "Reliability curve:", "", _md_table(rel),
                    "AUROC:", "", _md_table(t["auroc"]),
                    "Below-150 group:", "", _md_table(t["below150"]),
                    "<details><summary>Counts</summary>", "", _md_table(t["counts"]), "</details>", ""]
    out += ["## The correction", ""]
    for target, f in tables["fix"].items():
        rep = f["report"]
        out += [f"### `{target}`", "", f"Outcome: {rep.get('outcome', '')}. Corrected: {rep.get('targets', '')}.", "",
                _md_table(f["or"]), "<details><summary>Report</summary>", "",
                _md_table(pd.DataFrame({"key": list(rep), "value": list(rep.values())})), "</details>", ""]
    return "\n".join(out)


# -------------------------------------------------------------- prospective

PROSPECTIVE_REFS = {"reactome": "Reactome (curated)", "opencell": "OpenCell screen",
                    "bioplex3_new_baits": "BioPlex 3.0 screen, new baits"}
PROSPECTIVE_SCORES = {"all": "All evidence", "literature": "Literature", "literature_free": "Literature-free (control)"}
PROSPECTIVE_COLORS = {"all": "#4d4d4d", "literature": "#8250c4", "literature_free": "#b8860b"}


def load_prospective(results_dir: Path) -> dict[str, pd.DataFrame]:
    d = Path(results_dir) / "prospective"
    return {t: _read(d / f"{t}.tsv") for t in ("or", "reliability", "counts")}


def _prospective_rows(odds: pd.DataFrame, matched: bool = True) -> pd.DataFrame:
    return odds[(odds.level.astype(str) == "little") & (odds.matched.astype(bool) == matched)]


def fig5_prospective(tables: dict[str, pd.DataFrame]) -> plt.Figure:
    """STRING v11.5 scores graded on Reactome and on two screens imported only in v12.0."""
    rows = _prospective_rows(tables["or"])
    refs = [r for r in PROSPECTIVE_REFS if r in set(rows.reference)]
    fig, axes = plt.subplots(1, len(refs), figsize=(3.6 * len(refs), 2.6), squeeze=False, sharex=True)
    for k, (ax, ref) in enumerate(zip(axes[0], refs)):
        sub = rows[rows.reference == ref].set_index("score")
        _forest(ax, [(PROSPECTIVE_SCORES[s], sub.loc[s], PROSPECTIVE_COLORS[s]) for s in PROSPECTIVE_SCORES if s in sub.index],
                "Odds ratio, little- vs well-studied")
        ax.set_title(PROSPECTIVE_REFS[ref], loc="left", fontsize=9.5)
        if k:
            ax.set_yticklabels([])
    lo, hi = min(rows.lo.min(), 1), max(rows.hi.max(), 1)
    axes[0][0].set_xlim(lo / 1.25, hi * 1.25)
    axes[0][0].xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.2, 0.5, 1, 2, 5]))
    fig.text(0.01, 0.01, "STRING v11.5 scores without database evidence, same-score odds ratio with 95% interval. "
             "Reactome: matched on annotation depth. Screens: matched on protein abundance.", fontsize=7.5, color=TEXT_2)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


def prospective_md(tables: dict[str, pd.DataFrame]) -> str:
    """The results page of the prospective check (every odds ratio, curve and count)."""
    odds, counts = tables["or"], tables["counts"]
    out = ["# Prospective check: results\n",
           "Generated by the pipeline. The design, and the reading of each outcome, were fixed beforehand in "
           "[prospective-design.md](prospective-design.md).\n",
           "## Same-score odds ratios, little- against well-studied\n"]
    show = _prospective_rows(odds, True).merge(
        _prospective_rows(odds, False)[["reference", "score", "estimate", "lo", "hi"]],
        on=["reference", "score"], suffixes=("", "_plain"))
    table = pd.DataFrame({
        "Reference": show.reference.map(PROSPECTIVE_REFS), "Score": show.score.map(PROSPECTIVE_SCORES),
        "Odds ratio, matched (95% interval)": [f"{e:.2f} ({a:.2f}–{b:.2f})" for e, a, b in zip(show.estimate, show.lo, show.hi)],
        "Matched on": show.matched_on, "Reading": show.verdict,
        "Not matched": [f"{e:.2f} ({a:.2f}–{b:.2f})" for e, a, b in zip(show.estimate_plain, show.lo_plain, show.hi_plain)],
    })
    out += [_md_table(table), "\n## Typical- against well-studied\n"]
    typ = odds[odds.level.astype(str) == "typical"]
    out += [_md_table(pd.DataFrame({
        "Reference": typ.reference.map(PROSPECTIVE_REFS), "Score": typ.score.map(PROSPECTIVE_SCORES),
        "Matched on": typ.matched_on,
        "Odds ratio (95% interval)": [f"{e:.2f} ({a:.2f}–{b:.2f})" for e, a, b in zip(typ.estimate, typ.lo, typ.hi)]})),
        "\n## Counts\n"]
    for ref in ("all", *PROSPECTIVE_REFS):
        c = counts[counts.reference == ref][["key", "value"]]
        if len(c):
            out += [f"### {PROSPECTIVE_REFS.get(ref, 'Scores and study groups')}\n", _md_table(c), ""]
    out.append("## Reliability curves\n")
    rel = tables["reliability"]
    for (ref, score), r in rel.groupby(["reference", "score"], sort=False):
        out += [f"### {PROSPECTIVE_REFS.get(ref, ref)}: {PROSPECTIVE_SCORES.get(score, score)}\n",
                _md_table(r.drop(columns=["reference", "score"])), ""]
    return "\n".join(out)


# ------------------------------------------------------------------ learned

LEARNED_SCORES = {"string": "STRING formula", "recalibrated": "STRING formula, recalibrated",
                  "learned": "Learned combination"}
LEARNED_COLORS = {"string": "#4d4d4d", "recalibrated": "#b8860b", "learned": "#8250c4"}
LEARNED_MEASURES = {"average_precision": "Average precision", "auroc": "AUROC", "brier": "Brier score"}
LEARNED_REFS = {"reactome": "Reactome (training reference)", "kegg_human": "KEGG (transfer)",
                "corum_strict": "CORUM-strict (transfer)"}
CHANNEL_NAMES = {"neighborhood": "Neighbourhood", "fusion": "Fusion", "cooccurence": "Co-occurrence",
                 "coexpression": "Co-expression", "experiments": "Experiments", "textmining": "Text mining"}
LEARNED_TABLES = ("metrics", "or", "reliability", "importance", "counts")


def load_learned(results_dir: Path) -> dict[str, pd.DataFrame]:
    d = Path(results_dir) / "learned"
    return {t: _read(d / f"{t}.tsv") for t in LEARNED_TABLES}


def _interval(r, fmt: str = "{:.3f}") -> str:
    return f"{fmt.format(r['estimate'])} ({fmt.format(r['lo'])} to {fmt.format(r['hi'])})"


def _training_reference(tables: dict[str, pd.DataFrame]) -> str:
    return str(tables["metrics"]["reference"].iloc[0])


def _importance(tables: dict[str, pd.DataFrame], score: str) -> pd.DataFrame:
    imp = tables["importance"]
    return imp[imp.score.astype(str) == score].set_index("channel")


def fig6_learned(tables: dict[str, pd.DataFrame]) -> plt.Figure:
    """Held-out reliability curves of the three scores, the study gap of each, and what each relies on."""
    ref = _training_reference(tables)
    fig, (ax, fx, bx) = plt.subplots(1, 3, figsize=(13, 3.7), gridspec_kw={"width_ratios": [1, 1.05, 1]})
    ax.plot([0, 1], [0, 1], ls="--", lw=1, color=TEXT_2, label="Score = share of true pairs")
    rel = tables["reliability"]
    rel = rel[rel.reference.astype(str) == ref]
    for s, name in LEARNED_SCORES.items():
        _curve(ax, rel[rel.score.astype(str) == s], LEARNED_COLORS[s], name)
    _axes_style(ax, "Calibration on held-out proteins (Reactome)", "Score (bin mean)")
    ax.set_ylim(0, 1)
    ax.legend(loc="upper left", fontsize=8)

    odds = tables["or"]
    odds = odds[(odds.reference.astype(str) == ref) & (odds.level.astype(str) == "little")
                & odds.depth_matched.astype(bool)].set_index("score")
    _forest(fx, [(LEARNED_SCORES[s], odds.loc[s], LEARNED_COLORS[s]) for s in LEARNED_SCORES if s in odds.index],
            "Odds ratio, little- vs well-studied, at the same score")
    fx.set_title("Study gap, matched on annotation depth", loc="left", fontsize=9.5)
    fx.set_ylim(-0.7, len(LEARNED_SCORES) - 0.3)

    channels = [c for c in CHANNEL_NAMES if c in set(tables["importance"].channel.astype(str))]
    y = np.arange(len(channels))[::-1]
    for dy, s in ((0.19, "string"), (-0.19, "learned")):
        imp = _importance(tables, s).reindex(channels)
        bx.barh(y + dy, imp.estimate, height=0.36, color=LEARNED_COLORS[s], label=LEARNED_SCORES[s])
        bx.errorbar(imp.estimate, y + dy, xerr=[imp.estimate - imp.lo, imp.hi - imp.estimate], fmt="none",
                    ecolor=TEXT, elinewidth=1)
    bx.set_yticks(y, [CHANNEL_NAMES[c] for c in channels])
    bx.set_xlabel("Drop in average precision\nwhen the channel is shuffled")
    bx.set_title("What each score relies on", loc="left", fontsize=9.5)
    bx.grid(axis="y", visible=False)
    bx.tick_params(axis="y", length=0)
    bx.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    return fig


def _learned_metric_rows(m: pd.DataFrame, names: list[str], label, measures=LEARNED_MEASURES) -> pd.DataFrame:
    wide = {s: m[m.score.astype(str) == s].set_index("measure") for s in pd.unique(m.score.astype(str))}
    return pd.DataFrame([{"Score": label(s), **{measures[k]: _interval(wide[s].loc[k]) for k in measures
                                                if k in wide[s].index}} for s in names if s in wide])


def _difference_label(s: str) -> str:
    return " minus ".join(LEARNED_SCORES[p] for p in s.split(" - "))


def learned_md(tables: dict[str, pd.DataFrame]) -> str:
    """The results page of the learned combination."""
    m, odds, counts = tables["metrics"], tables["or"], tables["counts"]
    ref = _training_reference(tables)
    refs = list(pd.unique(m.reference.astype(str)))
    diffs = [s for s in pd.unique(m.score.astype(str)) if " - " in s]
    here = m[m.reference.astype(str) == ref]
    out = ["# Learned combination: results\n",
           "Generated by the pipeline. The design and the predictions were fixed beforehand in "
           "[learned-design.md](learned-design.md). Every number is computed on predictions for proteins the "
           "model did not see in training; intervals are 95% protein-level bootstrap intervals.\n",
           "## Ranking and calibration on Reactome\n",
           "Higher is better for average precision and AUROC; lower is better for the Brier score.\n",
           _md_table(_learned_metric_rows(here, list(LEARNED_SCORES), LEARNED_SCORES.get)), "\n### Differences\n",
           _md_table(_learned_metric_rows(here, diffs, _difference_label)),
           "\n## Transfer test\n",
           "The models trained on Reactome, graded on references they were not trained on. Calibration is shown "
           "but not compared: the learned and recalibrated scores are fitted to Reactome's share of true pairs.\n"]
    for r in refs[1:]:
        sub = m[m.reference.astype(str) == r]
        out += [f"### {LEARNED_REFS.get(r, r)}\n", _md_table(_learned_metric_rows(sub, list(LEARNED_SCORES), LEARNED_SCORES.get)),
                "", _md_table(_learned_metric_rows(sub, [d for d in diffs if d == "learned - string"], _difference_label,
                                                   {k: v for k, v in LEARNED_MEASURES.items() if k != "brier"})), ""]

    out.append("## Channel importance\n")
    out.append("The drop in average precision on held-out Reactome pairs when one channel is shuffled between pairs. "
               "The last column is the same-score odds ratio of little- against well-studied for that channel's own "
               "score, matched on annotation depth, from the main audit.\n")
    gaps = tables.get("channel_gaps", pd.DataFrame())
    if len(gaps):
        gaps = gaps[(gaps.level.astype(str) == "little") & gaps.depth_matched.astype(bool)].set_index("channel")
    s_imp, l_imp = _importance(tables, "string"), _importance(tables, "learned")
    rows = []
    for ch in [c for c in CHANNEL_NAMES if c in s_imp.index]:
        rows.append({"Channel": CHANNEL_NAMES[ch], "STRING formula": _interval(s_imp.loc[ch]),
                     "Learned combination": _interval(l_imp.loc[ch]),
                     "Study gap of the channel": _interval(gaps.loc[ch], "{:.2f}") if ch in getattr(gaps, "index", []) else "not estimated"})
    out.append(_md_table(pd.DataFrame(rows)))
    share = tables["importance"][tables["importance"].channel.astype(str) == "literature_share"].set_index("score")
    names = {"string": "STRING formula", "learned": "Learned combination",
             "learned - string": "Learned combination minus STRING formula"}
    out += ["\nLiterature share (experiments plus text mining, as a share of the summed drops):\n",
            _md_table(pd.DataFrame([{"Score": names[s], "Literature share": _interval(share.loc[s])}
                                    for s in names if s in share.index]))]

    out.append("\n## Same-score odds ratios against well-studied\n")
    out += [_md_table(pd.DataFrame({
        "Reference": odds.reference.map(lambda r: LEARNED_REFS.get(r, r)), "Score": odds.score.map(LEARNED_SCORES),
        "Group": odds.level, "Matched on": np.where(odds.depth_matched.astype(bool), "annotation depth", "nothing"),
        "Odds ratio (95% interval)": [f"{e:.2f} ({a:.2f}–{b:.2f})" for e, a, b in zip(odds.estimate, odds.lo, odds.hi)]})),
        "\n## Counts\n"]
    for r in refs:
        out += [f"### {LEARNED_REFS.get(r, r)}\n", _md_table(counts[counts.reference.astype(str) == r][["key", "value"]]), ""]
    out.append("## Reliability curves\n")
    rel = tables["reliability"]
    for (r, s), part in rel.groupby(["reference", "score"], sort=False):
        out += [f"### {LEARNED_REFS.get(r, r)}: {LEARNED_SCORES.get(s, s)}\n",
                _md_table(part.drop(columns=["reference", "score"])), ""]
    return "\n".join(out)
