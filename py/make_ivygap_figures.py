#!/usr/bin/env python3
"""
make_ivygap_figures.py -- figures for the Ivy GAP arm.

Reads the tidy tables written by R/50_ivygap_export.R and draws each figure for
every requested score, so the invasion versions are the same code path as the
proliferation ones rather than a separate hand-built set.

    python3 make_ivygap_figures.py --tables results/ivygap/tables \
                                   --out    results/ivygap/figures \
                                   --scores PROLIF,INVASION

Figures, per score:
    A_structure_<score>   score by anatomic structure, with pairwise brackets
    B_gradient_<score>    LE -> IT -> CT, tumours drawn as connected lines
    C_paired_<score>      core vs margin, one line per tumour
    D_scatter             INVASION vs PROLIF within CT (drawn once)

All p-values come from within-tumour permutation (computed in R) except the
paired test, which is a signed-rank across tumours. On-figure text is limited
to statistics and sample sizes.
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, FAINT = "#1A1A1A", "#6B6B6B", "#D8D8D8"
# Ordered core-ward. One hue ramp rather than a categorical palette, because
# these structures lie on an axis rather than being unrelated groups.
STRUCT_COLOR = {"LE": "#C4884A", "IT": "#D9B26F", "CT": "#3E6B8F",
                "CTmvp": "#2F4B7C", "CTpan": "#7E6C8A"}
ORDER = ["LE", "IT", "CT", "CTmvp", "CTpan"]
REGION_COLOR = {"core": "#2F4B7C", "margin": "#C4884A"}

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9.5, "axes.labelcolor": INK,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelsize": 9, "ytick.labelsize": 8.5,
    "legend.frameon": False, "legend.fontsize": 8.5, "text.color": INK,
})


def save(fig, out, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"))
    plt.close(fig)
    print(f"  wrote {name}.pdf / .png")


def ygrid(ax):
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=FAINT, linewidth=0.7)
    ax.xaxis.grid(False)


def stars(p):
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "n.s."
    return ("****" if p < 1e-4 else "***" if p < 1e-3 else
            "**" if p < 1e-2 else "*" if p < 0.05 else "n.s.")


def bracket(ax, x1, x2, y, label, tick):
    ax.plot([x1, x1, x2, x2], [y, y + tick, y + tick, y], lw=0.9, color=INK,
            clip_on=False, zorder=6)
    ax.text((x1 + x2) / 2, y + tick * 1.1, label, ha="center", va="bottom",
            fontsize=9 if label != "n.s." else 7.6,
            weight="semibold" if label != "n.s." else "normal", clip_on=False)


def fig_structure(samples, pairwise, out, score, max_brackets=4):
    """Score by structure: box for the distribution, points for every sample."""
    d = samples[(samples.study == "reference_histology") &
                (samples.structure.isin(ORDER))]
    fig, ax = plt.subplots(figsize=(5.4, 4.2))
    rng = np.random.default_rng(0)
    tops = []
    for i, k in enumerate(ORDER):
        v = d.loc[d.structure == k, score].dropna().values
        if not len(v):
            tops.append(np.nan)
            continue
        bp = ax.boxplot(v, positions=[i], widths=0.55, patch_artist=True,
                        showfliers=False, zorder=2,
                        medianprops=dict(color=INK, lw=1.4),
                        whiskerprops=dict(color=MUTED, lw=0.9),
                        capprops=dict(color=MUTED, lw=0.9),
                        boxprops=dict(facecolor=STRUCT_COLOR[k], alpha=0.30,
                                      edgecolor=STRUCT_COLOR[k], lw=1.0))
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=13,
                   color=STRUCT_COLOR[k], alpha=0.85, lw=0, zorder=3)
        tops.append(v.max())
    span = np.nanmax(d[score]) - np.nanmin(d[score])
    tick = span * 0.018

    # Only the most significant few comparisons get brackets -- ten of them
    # would bury the data they are meant to describe.
    pw = pairwise[pairwise.score == score].dropna(subset=["p"]).copy()
    pw = pw.sort_values("p").head(max_brackets).sort_values(
        by=["a", "b"], key=lambda c: c.map({k: i for i, k in enumerate(ORDER)}))
    y = np.nanmax(tops) + span * 0.07
    for _, r in pw.iterrows():
        i, j = ORDER.index(r.a), ORDER.index(r.b)
        bracket(ax, min(i, j), max(i, j), y, stars(r.p), tick)
        y += span * 0.085
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([f"{k}\n$n$ = {int((d.structure == k).sum())}"
                        for k in ORDER])
    ax.set_ylabel(f"{score} score")
    ax.set_ylim(np.nanmin(d[score]) - span * 0.06, y + span * 0.02)
    ygrid(ax)
    save(fig, out, f"A_structure_{score}")


def fig_gradient(samples, gradient, pairwise, out, score):
    """LE -> IT -> CT with each tumour's own trajectory drawn."""
    d = samples[(samples.study == "reference_histology") & samples.axis.notna()]
    fig, ax = plt.subplots(figsize=(5.0, 4.2))
    axes_pos = {1: 0, 2: 1, 3: 2}
    for tum, g in d.groupby("tumour"):
        m = g.groupby("axis")[score].mean()
        if len(m) < 2:
            continue
        ax.plot([axes_pos[a] for a in m.index], m.values, color=MUTED,
                lw=0.8, alpha=0.55, zorder=2, marker="o", ms=3.2,
                mfc="white", mec=MUTED)
    rng = np.random.default_rng(1)
    for a, lab in [(1, "LE"), (2, "IT"), (3, "CT")]:
        v = d.loc[d.axis == a, score].dropna().values
        ax.scatter(axes_pos[a] + rng.uniform(-0.13, 0.13, len(v)), v, s=16,
                   color=STRUCT_COLOR[lab], alpha=0.8, lw=0, zorder=3)
        ax.plot([axes_pos[a] - 0.26, axes_pos[a] + 0.26], [v.mean()] * 2,
                color=STRUCT_COLOR[lab], lw=2.4, zorder=4)
    span = np.nanmax(d[score]) - np.nanmin(d[score])
    tick = span * 0.018
    y = np.nanmax(d[score]) + span * 0.06
    pw = pairwise[(pairwise.score == score) &
                  pairwise.a.isin(["LE", "IT", "CT"]) &
                  pairwise.b.isin(["LE", "IT", "CT"])]
    for _, r in pw.iterrows():
        i, j = ["LE", "IT", "CT"].index(r.a), ["LE", "IT", "CT"].index(r.b)
        bracket(ax, min(i, j), max(i, j), y, stars(r.p), tick)
        y += span * 0.085
    g = gradient[gradient.score == score]
    if len(g):
        r = g.iloc[0]
        ## Above the axes, not inside them: a box placed in a corner collides
        ## with either the brackets or the data depending on the score.
        ax.text(0.0, 1.015, f"Spearman $\\rho$ = {r.rho:.3f}   \u00b7   "
                            f"permutation p = {r.p:.4f}   \u00b7   "
                            f"{int(r.n)} samples, {int(r.n_tumours)} tumours",
                transform=ax.transAxes, va="bottom", ha="left", fontsize=8.4,
                color=INK)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["LE", "IT", "CT"])
    ax.set_xlabel("margin \u2192 core")
    ax.set_ylabel(f"{score} score")
    ax.set_ylim(np.nanmin(d[score]) - span * 0.06, y + span * 0.02)
    ygrid(ax)
    save(fig, out, f"B_gradient_{score}")


def fig_paired(pairs, tests, out, score, contrast="margin_vs_CT"):
    """One line per tumour, for one contrast (LE+IT, LE alone, or IT alone)."""
    d = pairs[pairs.score == score]
    if "contrast" in d.columns:
        d = d[d.contrast == contrast]
    if not len(d):
        return
    fig, ax = plt.subplots(figsize=(3.9, 4.2))
    for _, r in d.iterrows():
        down = r.margin < r.core
        ax.plot([0, 1], [r.core, r.margin], lw=1.1,
                color=REGION_COLOR["core"] if down else "#B04A3A",
                alpha=0.75, zorder=2)
        ax.plot([0, 1], [r.core, r.margin], "o", ms=5, mfc="white",
                mec=REGION_COLOR["core"] if down else "#B04A3A", zorder=3)
    for x, col in [(0, "core"), (1, "margin")]:
        v = d[col].values
        ax.plot([x - 0.13, x + 0.13], [v.mean()] * 2, lw=2.6,
                color=REGION_COLOR[col], zorder=4)
    t = tests[tests.score == score]
    if "contrast" in t.columns:
        t = t[t.contrast == contrast]
    if len(t):
        r = t.iloc[0]
        ax.text(0.5, 1.02, f"median $\\Delta$ = {r.median_delta:+.3f}   "
                           f"p = {r.p:.4f}   $n$ = {int(r.n_tumours)} tumours",
                transform=ax.transAxes, ha="center", va="bottom", fontsize=8.4)
    ax.set_xticks([0, 1])
    marg = {"margin_vs_CT": "Margin\n(LE + IT)", "LE_vs_CT": "Leading edge\n(LE)",
            "IT_vs_CT": "Infiltrating\n(IT)"}.get(contrast, "Margin")
    ax.set_xticklabels(["Core\n(CT)", marg])
    ax.set_xlim(-0.4, 1.4)
    ax.set_ylabel(f"{score} score, tumour mean")
    ygrid(ax)
    save(fig, out, f"C_paired_{score}_{contrast}")


def fig_scatter(samples, out, x="INVASION", y="PROLIF"):
    """The within-CT relationship, where region is held roughly constant."""
    d = samples[(samples.study == "reference_histology") &
                (samples.structure == "CT")]
    if not len(d) or x not in d or y not in d:
        return
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    ax.scatter(d[x], d[y], s=26, color=STRUCT_COLOR["CT"], alpha=0.8, lw=0,
               zorder=3)
    if len(d) > 2:
        b, a = np.polyfit(d[x], d[y], 1)
        xs = np.linspace(d[x].min(), d[x].max(), 50)
        ax.plot(xs, a + b * xs, color=INK, lw=1.3, zorder=4)
        rho = d[[x, y]].corr(method="spearman").iloc[0, 1]
        ax.text(0.03, 0.04, f"Spearman $\\rho$ = {rho:.3f}   $n$ = {len(d)}",
                transform=ax.transAxes, fontsize=8.4,
                bbox=dict(boxstyle="round,pad=0.4", fc="#F4F4F2", ec=FAINT, lw=0.7))
    ax.set_xlabel(f"{x} score")
    ax.set_ylabel(f"{y} score")
    ygrid(ax)
    save(fig, out, f"D_scatter_{x}_vs_{y}_CT")


def fig_adjustment(adj, out, scores):
    """All scores x all models on one axis. Dense; opt in with --combined-effects.

    The default is one figure per model (fig_effect_by_model) -- comparing
    models within a score is easier to read across separate panels than in a
    single column of eighteen rows.

    The Ivy GAP result in one panel: for each score, the region coefficient
    unadjusted, then adjusted for purity, then for purity and hypoxia. If the
    estimate collapses toward zero on adjustment, the regional difference was
    tumour content rather than cell behaviour."""
    d = adj[adj.score.isin(scores)].copy()
    if not len(d):
        return
    ## Two proxy families, coloured apart: the tumour-score proxy shares genes
    ## with the outcome, ESTIMATE does not. Agreement between them is the point
    ## of the figure.
    MODEL_LABEL = {"unadjusted": "Unadjusted",
                   "purity": "+ purity",
                   "purity_hyp": "+ purity, hypoxia",
                   "stromal_immune": "+ stromal/immune",
                   "purity_stromal": "+ purity, stromal/immune",
                   "purity_stromal_hyp": "+ purity, stromal/immune, hypoxia"}
    MODEL_COLOR = {"unadjusted": "#C4552B", "purity": "#5C7E9C",
                   "purity_hyp": "#2F4B7C", "stromal_immune": "#6F9E7E",
                   "purity_stromal": "#3E6B52", "purity_stromal_hyp": "#4A4A6A"}
    models = [m for m in ["unadjusted", "purity", "purity_hyp",
                          "stromal_immune", "purity_stromal",
                          "purity_stromal_hyp"]
              if m in set(d.model)]
    fig, ax = plt.subplots(figsize=(6.2, 0.85 * len(scores) * len(models) + 1.4))
    ypos, labels = [], []
    y = 0.0
    for sc in scores:
        for m in models:
            r = d[(d.score == sc) & (d.model == m)]
            if not len(r):
                continue
            r = r.iloc[0]
            ax.plot([r.lo, r.hi], [y, y], color=MODEL_COLOR[m], lw=1.7,
                    solid_capstyle="round", zorder=3)
            ax.plot(r.estimate, y, "o", ms=7, color=MODEL_COLOR[m],
                    mec="white", mew=1.1, zorder=4)
            ax.text(r.hi + abs(r.hi) * 0.04 + 0.05, y, stars(r.p), va="center",
                    fontsize=9, weight="semibold" if r.p < 0.05 else "normal",
                    color=INK if r.p < 0.05 else MUTED)
            ypos.append(y)
            labels.append(f"{sc}  \u00b7  {MODEL_LABEL[m]}")
            y += 1
        y += 0.6
    ax.axvline(0, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("margin \u2212 core difference in score  (95% CI)")
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=FAINT, lw=0.7)
    ax.yaxis.grid(False)
    r0 = d.iloc[0]
    ax.text(0.0, 1.01, f"{int(r0.n)} samples, {int(r0.n_tumours)} tumours",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4)
    save(fig, out, "E_purity_adjustment")


def fig_purity_scatter(samples, out, score):
    """The confound itself: score against purity, coloured by structure."""
    d = samples[(samples.study == "reference_histology") &
                samples.structure.isin(ORDER)]
    pcol = "purity_tumour" if "purity_tumour" in d.columns else "purity"
    if pcol not in d.columns or score not in d.columns:
        return
    fig, ax = plt.subplots(figsize=(5.0, 4.2))
    for k in ORDER:
        g = d[d.structure == k]
        ax.scatter(g[pcol], g[score], s=26, color=STRUCT_COLOR[k], alpha=0.85,
                   lw=0, zorder=3, label=k)
    if len(d) > 2:
        b, a0 = np.polyfit(d[pcol], d[score], 1)
        xs = np.linspace(d[pcol].min(), d[pcol].max(), 50)
        ax.plot(xs, a0 + b * xs, color=INK, lw=1.3, zorder=4)
        rho = d[[pcol, score]].corr(method="spearman").iloc[0, 1]
        ax.text(0.0, 1.01, f"Spearman $\\rho$ = {rho:.3f}   \u00b7   "
                           f"$n$ = {len(d)} samples",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4)
    ax.set_xlabel("purity proxy (TUMOUR score)")
    ax.set_ylabel(f"{score} score")
    ax.legend(loc="best", ncol=2)
    ygrid(ax)
    save(fig, out, f"F_purity_vs_{score}")


def fig_purity_compare(samples, out):
    """The two purity proxies against each other, and against PROLIF.

    Left: do they order the structures the same way? Right: how much does each
    proxy already encode proliferation? The tumour-score proxy is computed from
    the same expression vector as PROLIF, so a strong right-hand correlation
    there is the circularity that made the original adjustment ambiguous.
    ESTIMATE is built from stromal and immune genes and should show much less."""
    d = samples[(samples.study == "reference_histology") &
                samples.structure.isin(ORDER)]
    if not {"purity_tumour", "stromal_immune"} <= set(d.columns):
        return
    d = d.dropna(subset=["purity_tumour", "stromal_immune"])
    if not len(d):
        return
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2))
    ax = axes[0]
    for k in ORDER:
        g = d[d.structure == k]
        ax.scatter(g.purity_tumour, g.stromal_immune, s=26,
                   color=STRUCT_COLOR[k], alpha=0.85, lw=0, zorder=3, label=k)
    rho = d[["purity_tumour", "stromal_immune"]].corr(
        method="spearman").iloc[0, 1]
    ax.text(0.0, 1.01, f"Spearman $\\rho$ = {rho:.3f}   \u00b7   $n$ = {len(d)}",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4)
    ax.set_xlabel("purity proxy: TUMOUR \u2212 (NEURONAL + OLIGO)/2")
    ax.set_ylabel("stromal / immune enrichment")
    ax.legend(loc="best", ncol=2)
    ygrid(ax)

    ax = axes[1]
    if "PROLIF" in d.columns:
        for nm, col, lab in [("purity_tumour", "#5C7E9C", "purity"),
                             ("stromal_immune", "#6F9E7E", "stromal/immune")]:
            r = d[[nm, "PROLIF"]].corr(method="spearman").iloc[0, 1]
            ax.scatter(d[nm], d.PROLIF, s=22, color=col, alpha=0.7, lw=0,
                       zorder=3, label=f"{lab}  ($\\rho$ = {r:.2f})")
            b, a0 = np.polyfit(d[nm], d.PROLIF, 1)
            xs = np.linspace(d[nm].min(), d[nm].max(), 40)
            ax.plot(xs, a0 + b * xs, color=col, lw=1.4, zorder=4)
        ax.set_xlabel("covariate value")
        ax.set_ylabel("PROLIF score")
        ax.legend(loc="best")
        ygrid(ax)
    save(fig, out, "G_purity_vs_stromal_immune")


# ----------------------------------------------------------------------
# One figure per ADJUSTMENT MODE, all gene sets on it. This is the view that
# answers "what does this adjustment do to everything at once", rather than
# forcing a reader to hold six panels in mind.
# ----------------------------------------------------------------------
MODEL_LABEL = {"unadjusted": "Unadjusted",
               "purity": "Adjusted for purity",
               "purity_hyp": "Adjusted for purity and hypoxia",
               "stromal_immune": "Adjusted for stromal/immune content",
               "purity_stromal": "Adjusted for purity and stromal/immune",
               "purity_stromal_hyp": "Adjusted for purity, stromal/immune, hypoxia"}
CONTRAST_LABEL = {"margin_vs_CT": "LE + IT vs CT",
                  "LE_vs_CT": "LE vs CT",
                  "IT_vs_CT": "IT vs CT"}
CONTRAST_COLOR = {"margin_vs_CT": "#4A4A6A", "LE_vs_CT": "#C4884A",
                  "IT_vs_CT": "#3E6B8F"}


def fig_effect_by_model(adj, out, model, scores):
    """Margin-minus-core difference for every gene set, one adjustment model.

    Contrasts are drawn side by side so LE and IT can be compared against each
    other as well as against their pooled version -- pooling them is the thing
    most likely to hide a real difference."""
    d = adj[(adj.model == model) & adj.score.isin(scores)].copy()
    if not len(d):
        return
    contrasts = [c for c in ["margin_vs_CT", "LE_vs_CT", "IT_vs_CT"]
                 if c in set(d.get("contrast", pd.Series(dtype=str)))]
    if not contrasts:
        d["contrast"] = "margin_vs_CT"
        contrasts = ["margin_vs_CT"]
    scores = [s for s in scores if s in set(d.score)]
    fig, ax = plt.subplots(figsize=(6.4, 0.52 * len(scores) * len(contrasts) + 1.5))
    ypos, labels = [], []
    y = 0.0
    for sc in scores:
        for c in contrasts:
            r = d[(d.score == sc) & (d.contrast == c)]
            if not len(r):
                continue
            r = r.iloc[0]
            col = CONTRAST_COLOR[c]
            ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.7,
                    solid_capstyle="round", zorder=3)
            ax.plot(r.estimate, y, "o", ms=6.5, color=col, mec="white",
                    mew=1.1, zorder=4)
            ax.text(r.hi + 0.04, y, stars(r.p), va="center", fontsize=8.5,
                    weight="semibold" if r.p < 0.05 else "normal",
                    color=INK if r.p < 0.05 else MUTED)
            ypos.append(y)
            labels.append(f"{sc}  \u00b7  {CONTRAST_LABEL[c]}")
            y += 1
        y += 0.55
    ax.axvline(0, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("margin \u2212 core difference in score  (95% CI)")
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=FAINT, lw=0.7)
    ax.yaxis.grid(False)
    r0 = d.iloc[0]
    ax.text(0.0, 1.01, f"{MODEL_LABEL.get(model, model)}   \u00b7   "
                       f"{int(r0.n_tumours)} tumours",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.6,
            weight="semibold")
    save(fig, out, f"E_effects_{model}")


def fig_structure_all(samples, out, scores, suffix, label):
    """Per-structure means for every gene set, one adjustment mode."""
    cols = [s + suffix for s in scores]
    cols = [c for c in cols if c in samples.columns]
    if not cols:
        return
    d = samples[(samples.study == "reference_histology") &
                samples.structure.isin(ORDER)]
    fig, ax = plt.subplots(figsize=(1.15 * len(cols) + 3.2, 4.2))
    w = 0.8 / len(ORDER)
    for i, k in enumerate(ORDER):
        g = d[d.structure == k]
        m = [g[c].mean() for c in cols]
        se = [g[c].std() / np.sqrt(max(len(g), 1)) for c in cols]
        xs = np.arange(len(cols)) + (i - (len(ORDER) - 1) / 2) * w
        ax.bar(xs, m, width=w * 0.9, color=STRUCT_COLOR[k], zorder=3, label=k)
        ax.errorbar(xs, m, yerr=se, fmt="none", ecolor=INK, capsize=2, lw=0.8,
                    zorder=4)
    ax.axhline(0, color=MUTED, lw=0.9, zorder=2)
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels([c.replace(suffix, "") for c in cols])
    ax.set_ylabel("module score (mean \u00b1 SEM)")
    ax.legend(ncol=len(ORDER), loc="upper center", bbox_to_anchor=(0.5, -0.1))
    ygrid(ax)
    ax.text(0.0, 1.01, f"{label}   \u00b7   $n$ = {len(d)} samples, "
                       f"{d.tumour.nunique()} tumours",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.6,
            weight="semibold")
    save(fig, out, f"I_structures_{label.lower().replace(' ', '_').replace('/', '_')}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--scores", default="PROLIF,G2M,INVASION")
    ap.add_argument("--with-adjusted", action="store_true", default=True,
                    help="also draw the purity-adjusted version of each score")
    ap.add_argument("--no-adjusted", dest="with_adjusted", action="store_false")
    ap.add_argument("--max-brackets", type=int, default=4)
    ap.add_argument("--combined-effects", action="store_true",
                    help="also draw the single all-scores x all-models forest")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    def rd(f, required=True):
        p = os.path.join(a.tables, f)
        if not os.path.exists(p):
            if required:
                raise SystemExit(f"missing required table: {p}\n"
                                 "Run `sbatch slurm/50_ivygap_export.sh` first.")
            print(f"  note: {f} not found, skipping figures that need it")
            return None
        return pd.read_csv(p, sep="\t")

    samples = rd("ivygap_samples.tsv")
    structure = rd("ivygap_structure.tsv", required=False)
    pairwise = rd("ivygap_pairwise.tsv", required=False)
    gradient = rd("ivygap_gradient.tsv", required=False)
    pairs = rd("ivygap_pairs.tsv", required=False)
    tests = rd("ivygap_pairs_test.tsv", required=False)
    adj = rd("ivygap_adjustment.tsv", required=False)

    scores = [s.strip() for s in a.scores.split(",") if s.strip()]
    if a.with_adjusted:
        ## the adjusted column is the same figure with the confound removed,
        ## so it goes through the identical code path
        scores = [x for s in scores for x in (s, s + "_adj", s + "_siadj")
                  if x in samples.columns]
    missing = [s for s in scores if s not in samples.columns]
    if missing:
        raise SystemExit(f"score column(s) absent from ivygap_samples.tsv: {missing}\n"
                         f"available: {[c for c in samples.columns]}")
    print(f"writing figures to {a.out}")
    for s in scores:
        fig_structure(samples, pairwise, a.out, s, a.max_brackets) \
            if pairwise is not None else None
        if gradient is not None and pairwise is not None:
            fig_gradient(samples, gradient, pairwise, a.out, s)
        if pairs is not None and tests is not None:
            cs = (list(pairs.contrast.unique()) if "contrast" in pairs.columns
                  else ["margin_vs_CT"])
            for c in cs:
                fig_paired(pairs, tests, a.out, s, c)
    if all(s in samples.columns for s in ("INVASION", "PROLIF")):
        fig_scatter(samples, a.out)
    base = [s for s in scores if not (s.endswith("_adj") or s.endswith("_siadj"))]
    if adj is not None:
        ## one figure per adjustment model, every gene set on it
        for model in adj.model.unique():
            fig_effect_by_model(adj, a.out, model, base)
        if a.combined_effects:
            fig_adjustment(adj, a.out, base)
    ## and the per-structure view, one figure per adjustment mode
    for suffix, label in [("", "Unadjusted"),
                          ("_adj", "Purity adjusted"),
                          ("_siadj", "Stromal immune adjusted")]:
        fig_structure_all(samples, a.out, base, suffix, label)
    for s in base:
        fig_purity_scatter(samples, a.out, s)
    fig_purity_compare(samples, a.out)
    print("done")


if __name__ == "__main__":
    main()
