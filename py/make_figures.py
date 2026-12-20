#!/usr/bin/env python3
"""
make_figures.py -- publication figures for the Schmassmann go-or-grow arm.

Reads the tidy tables exported by R/49_final_figures.R and draws everything
here. Nothing is computed from the Seurat object, so this runs in about a
second on a laptop -- which is the point: figure design needs fast iteration,
and re-running a cluster job to change a font size does not allow that.

    python make_figures.py --tables results/schmassmann/tables \
                           --out    results/schmassmann/figures/final

Inputs (all written by 49_final_figures.R):
    49_pooled.tsv              pooled estimates, per malignant def x scope
    49_phase_distributions.tsv G1/S/G2M counts and fractions
    49_phase_tests.tsv         chi-square per panel
    49_marker_anchor.tsv       classifier-free marker detection
    49_threshold_curve.tsv     OR vs G2M threshold
    49_cells.tsv               per-cell scores, for distributions
    49_params.tsv              thresholds actually used

Every figure is written as PDF (vector, for the manuscript) and PNG at 300 dpi.
"""
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, FixedLocator

# ----------------------------------------------------------------------
# DESIGN SYSTEM
#
# The defaults are the problem with most plotting output, not the library.
# Fixed here once: restrained palette, no chart junk, one weight of grid line,
# type sized for a printed column rather than a screen.
# ----------------------------------------------------------------------
INK = "#1A1A1A"
MUTED = "#6B6B6B"
FAINT = "#D8D8D8"

REGION = {"center": "#2F4B7C", "periphery": "#D1603D"}
REGION_LABEL = {"center": "Core", "periphery": "Periphery"}
PHASE = {"G1": "#DDDCD8", "S": "#7FA8A0", "G2M": "#C1553F"}
DEFN = {"strict": "#2F4B7C", "author": "#6C8EAD", "cnv_cd45": "#D1603D"}
DEFN_LABEL = {"strict": "Two-evidence call", "author": "Annotation only",
              "cnv_cd45": "CNV only"}

plt.rcParams.update({
    "figure.dpi": 110,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 9.5,
    "axes.titleweight": "normal",
    "axes.titlelocation": "center",
    "axes.titlepad": 6,
    "axes.labelsize": 9,
    "axes.labelcolor": INK,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "legend.frameon": False,
    "legend.fontsize": 8.5,
    "text.color": INK,
})


def save(fig, out, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"))
    plt.close(fig)
    print(f"  wrote {name}.pdf / .png")


def ygrid(ax, pct=False):
    """One faint horizontal rule per tick. Never a vertical grid on a bar chart."""
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=FAINT, linewidth=0.7)
    ax.xaxis.grid(False)
    if pct:
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))


def titles(ax, title, sub=None, size=11):
    """Title plus deck line, both drawn as axes text so they never collide with
    each other or with the top spine. matplotlib's set_title has one pad, which
    is not enough once a two-line deck sits under it."""
    n = 0 if sub is None else sub.count("\n") + 1
    ax.text(0, 1.10 + 0.055 * n, title, transform=ax.transAxes,
            ha="left", va="bottom", fontsize=size, weight="semibold", color=INK)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=8.4, color=MUTED, linespacing=1.4)


try:
    from scipy.stats import fisher_exact as _fisher
    _HAVE_SCIPY = True
except ImportError:                                    # pragma: no cover
    _HAVE_SCIPY = False


def prop_test(k1, n1, k2, n2):
    """Two-sided test that two proportions differ. Fisher when scipy is around,
    otherwise a two-proportion z-test -- these counts are large enough that the
    two agree closely, and the fallback keeps the script dependency-light."""
    if min(n1, n2) == 0:
        return float("nan")
    if _HAVE_SCIPY:
        return float(_fisher([[k1, n1 - k1], [k2, n2 - k2]])[1])
    import math
    p_pool = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p_pool * (1 - p_pool) * (1 / n1 + 1 / n2))
    if se == 0:
        return float("nan")
    z = (k1 / n1 - k2 / n2) / se
    return math.erfc(abs(z) / math.sqrt(2))


def stars(p):
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "n.s."
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


def bracket(ax, x1, x2, y, label, tick=0.012, lw=0.9):
    """Significance bracket spanning two bars, with the marker above it."""
    ax.plot([x1, x1, x2, x2], [y, y + tick, y + tick, y], lw=lw, color=INK,
            solid_joinstyle="miter", clip_on=False, zorder=6)
    ax.text((x1 + x2) / 2, y + tick * 1.15, label, ha="center", va="bottom",
            fontsize=9 if label != "n.s." else 7.6, color=INK,
            weight="semibold" if label != "n.s." else "normal", clip_on=False)


def pfmt(p):
    if pd.isna(p):
        return "n/a"
    if p >= 0.10:
        return f"p = {p:.2f}"
    if p >= 0.001:
        return f"p = {p:.3f}"
    return f"p = {p:.0e}".replace("e-0", "e-")


# ----------------------------------------------------------------------
# One figure per malignant definition. The definition is carried in the FILE
# NAME, never in the title -- a figure dropped into a slide should not announce
# which analytic variant produced it, and the caption is where that belongs.
# ----------------------------------------------------------------------
def fig_cycling_bar(pooled, out, thr, mdef, scope):
    """% of malignant cells in G2M, core vs periphery, with OR and p in-plot."""
    sub = pooled[(pooled.malignant_def == mdef) & (pooled.scope == scope)]
    if not len(sub):
        print(f"  no pooled row for {mdef}/{scope}, skipping")
        return
    d = sub.iloc[0]
    fig, ax = plt.subplots(figsize=(3.7, 4.2))
    vals = [d.p_center, d.p_periph]
    los, his = [d.c_lo, d.p_lo], [d.c_hi, d.p_hi]
    ns = [int(d.n_center), int(d.n_periph)]
    for x, (v, lo, hi, n, r) in enumerate(zip(vals, los, his, ns,
                                              ["center", "periphery"])):
        ax.bar(x, v, width=0.56, color=REGION[r], zorder=3)
        ax.errorbar(x, v, yerr=[[max(v - lo, 0)], [max(hi - v, 0)]], color=INK,
                    capsize=3.5, lw=1.0, zorder=4)
        ax.text(x, hi + 0.008, f"{v*100:.1f}%", ha="center", va="bottom",
                fontsize=10, weight="semibold")
    top = max(his) * 1.46
    ax.set_xticks([0, 1])
    ## cell counts belong in the tick label -- under the axis they collide with it
    ax.set_xticklabels([f"{REGION_LABEL[r]}\n$n$ = {n:,}"
                        for r, n in zip(["center", "periphery"], ns)])
    ax.set_xlim(-0.62, 1.62)
    ax.set_ylim(0, top)
    ax.set_ylabel("Malignant cells in G2M")
    ygrid(ax, pct=True)
    ax.annotate(f"OR {d.OR:.2f}  (95% CI {d.OR_lo:.2f}\u2013{d.OR_hi:.2f})\n"
                f"{pfmt(d.p_value)}   \u00b7   {int(d.patients)} patient(s)",
                xy=(0.5, top * 0.93), ha="center", va="center", fontsize=8.8,
                bbox=dict(boxstyle="round,pad=0.45", fc="#F4F4F2", ec=FAINT, lw=0.7))
    save(fig, out, f"F1_cycling_{mdef}_{scope}")


def fig_phase_stack(phase, tests, out, thr, s_thr, mdef, scope):
    """G1/S/G2M composition, core vs periphery, one malignant definition."""
    d = phase[(phase.phase_def == "phase_abs") & (phase.scope == scope) &
              (phase.malignant_def == mdef)]
    if not len(d):
        return
    order = ["G1", "S", "G2M"]
    fig, ax = plt.subplots(figsize=(3.7, 4.2))
    ns = {r: int(d[d.region == r].n.sum()) for r in ["center", "periphery"]}
    for xi, reg in enumerate(["center", "periphery"]):
        bottom = 0.0
        for ph in order:
            v = d[(d.region == reg) & (d.phase == ph)].frac
            v = float(v.iloc[0]) if len(v) else 0.0
            ax.bar(xi, v, bottom=bottom, width=0.62, color=PHASE[ph],
                   edgecolor="white", lw=0.9, zorder=3)
            if v > 0.045:
                ax.text(xi, bottom + v / 2, f"{v*100:.0f}%", ha="center",
                        va="center", fontsize=8.5,
                        color="white" if ph == "G2M" else INK)
            bottom += v
    t = tests[(tests.phase_def == "phase_abs") & (tests.scope == scope) &
              (tests.malignant_def == mdef)]
    note = ""
    if len(t):
        note = (f"{pfmt(float(t.p_chisq.iloc[0]))}   "
                f"n {int(t.n_center.iloc[0]):,} vs {int(t.n_periph.iloc[0]):,}")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{REGION_LABEL[r]}\n$n$ = {ns[r]:,}"
                        for r in ["center", "periphery"]])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Proportion of malignant cells")
    ygrid(ax, pct=True)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=PHASE[p]) for p in order]
    ax.legend(handles, order, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              ncol=3)
    if note:
        ax.text(0.5, 1.02, note, transform=ax.transAxes, ha="center",
                va="bottom", fontsize=8.4, color=INK)
    save(fig, out, f"F3_phase_composition_{mdef}_{scope}")


def fig_phase_ci(phase, out, mdef, scope):
    """Same data unstacked, with intervals, so overlap is visible."""
    d = phase[(phase.phase_def == "phase_abs") & (phase.scope == scope) &
              (phase.malignant_def == mdef)].copy()
    if not len(d):
        return
    tot = d.groupby("region")["n"].transform("sum")
    p = d.n / tot
    z = 1.959964
    den = 1 + z**2 / tot
    ctr = (p + z**2 / (2 * tot)) / den
    half = z * np.sqrt(p * (1 - p) / tot + z**2 / (4 * tot**2)) / den
    d["est"], d["lo"], d["hi"], d["tot"] = p, ctr - half, ctr + half, tot
    order = ["G1", "S", "G2M"]
    fig, ax = plt.subplots(figsize=(4.6, 3.9))
    byreg = {}
    for j, reg in enumerate(["center", "periphery"]):
        xs = np.arange(len(order)) + (j - 0.5) * 0.34
        sub = d[d.region == reg].set_index("phase").reindex(order)
        byreg[reg] = sub
        ax.bar(xs, sub.est.fillna(0), width=0.32, color=REGION[reg], zorder=3,
               label=REGION_LABEL[reg])
        ax.errorbar(xs, sub.est.fillna(0),
                    yerr=[(sub.est - sub.lo).fillna(0), (sub.hi - sub.est).fillna(0)],
                    fmt="none", ecolor=INK, capsize=2.5, lw=0.9, zorder=4)

    ## One test per phase: is this phase's share different between regions?
    ## Fisher on that phase vs all other phases, within each region.
    top = float(np.nanmax([byreg[r].hi.max() for r in byreg]))
    pad = top * 0.06
    for i, ph in enumerate(order):
        c, pr = byreg["center"].loc[ph], byreg["periphery"].loc[ph]
        if np.isnan(c.est) or np.isnan(pr.est):
            continue
        ## denominator carried through, not back-derived from the proportion
        pv = prop_test(int(c.n), int(c.tot), int(pr.n), int(pr.tot))
        y = float(np.nanmax([c.hi, pr.hi])) + pad
        bracket(ax, i - 0.17, i + 0.17, y, stars(pv))
    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels(order)
    ax.set_ylim(0, top + pad * 4.2)
    ax.set_ylabel("Proportion of malignant cells")
    ax.legend(loc="upper right")
    ygrid(ax, pct=True)
    save(fig, out, f"F4_phase_fractions_{mdef}_{scope}")


def fig_markers(anchor, out, mdef):
    """Marker detection -- no cell cycle classifier involved at all."""
    sub = anchor[anchor.malignant_def == mdef]
    if not len(sub):
        return
    genes = list(dict.fromkeys(sub.gene))
    fig, ax = plt.subplots(figsize=(4.6, 3.9))
    byreg = {}
    for j, reg in enumerate(["center", "periphery"]):
        xs = np.arange(len(genes)) + (j - 0.5) * 0.34
        g = sub[sub.region == reg].set_index("gene").reindex(genes)
        byreg[reg] = g
        ax.bar(xs, g.frac, width=0.32, color=REGION[reg], zorder=3,
               label=REGION_LABEL[reg])
        ax.errorbar(xs, g.frac, yerr=[g.frac - g.lo, g.hi - g.frac], fmt="none",
                    ecolor=INK, capsize=2.5, lw=0.9, zorder=4)

    ## One test per marker: detected vs not, core vs periphery.
    top = float(np.nanmax([byreg[r].hi.max() for r in byreg]))
    pad = top * 0.06
    for i, gene in enumerate(genes):
        c, pr = byreg["center"].loc[gene], byreg["periphery"].loc[gene]
        pv = prop_test(int(round(c.frac * c.n)), int(c.n),
                       int(round(pr.frac * pr.n)), int(pr.n))
        y = float(np.nanmax([c.hi, pr.hi])) + pad
        bracket(ax, i - 0.17, i + 0.17, y, stars(pv))
    dep = sub.drop_duplicates(["region"]).set_index("region")
    ax.set_xticks(np.arange(len(genes)))
    ax.set_xticklabels(genes, style="italic")
    ax.set_ylim(0, top + pad * 4.2)
    ax.set_ylabel("Cells with transcript detected")
    ax.legend(loc="upper right")
    ygrid(ax, pct=True)
    try:
        ax.text(0.5, 1.02, f"n = {int(byreg['center'].n.iloc[0]):,} vs "
                           f"{int(byreg['periphery'].n.iloc[0]):,} cells",
                transform=ax.transAxes, ha="center", va="bottom",
                fontsize=8.4, color=INK)
    except Exception:
        pass
    save(fig, out, f"F6_marker_anchor_{mdef}")


def fig_scores(cells, out, thr, mdef):
    """Where the threshold falls in the G2M score distribution."""
    if mdef not in cells.columns:
        return
    d = cells[cells[mdef]]
    if not len(d):
        return
    fig, ax = plt.subplots(figsize=(5.2, 3.3))
    bins = np.linspace(d.G2M.min(), np.percentile(d.G2M, 99.7), 60)
    for reg in ["center", "periphery"]:
        v = d.loc[d.region == reg, "G2M"]
        if not len(v):
            continue
        ax.hist(v, bins=bins, density=True, histtype="stepfilled",
                color=REGION[reg], alpha=0.42, zorder=3)
        ax.hist(v, bins=bins, density=True, histtype="step", color=REGION[reg],
                lw=1.5, zorder=4, label=f"{REGION_LABEL[reg]}  (n = {len(v):,})")
    ax.axvline(thr, color=INK, lw=1.0, ls=":", zorder=5)
    ax.text(thr, ax.get_ylim()[1] * 0.96, "  threshold", fontsize=8,
            color=MUTED, va="top")
    ax.set_xlabel("G2M score")
    ax.set_ylabel("Density")
    ax.legend(loc="upper right")
    ygrid(ax)
    save(fig, out, f"F7_score_distribution_{mdef}")


# ---- comparison figures: these compare definitions, so they stay combined ----
def fig2_shortcuts(pooled, out):
    """The centrepiece: how each analytic shortcut moves the answer."""
    d = pooled.copy()
    d["label"] = [
        {("strict", "paired_only"): "Clean call, paired patients",
         ("author", "paired_only"): "Annotation call, paired patients",
         ("cnv_cd45", "paired_only"): "CNV-only call  (contamination)",
         ("strict", "all_patients"): "Clean call + unpaired patient pooled",
         ("author", "all_patients"): "Annotation call + unpaired patient",
         ("cnv_cd45", "all_patients"): "Both shortcuts together",
         }.get((m, s), f"{m} | {s}") for m, s in zip(d.malignant_def, d.scope)]
    d = d.sort_values("OR", ascending=True).reset_index(drop=True)
    sig = d.OR_hi < 1
    fig, ax = plt.subplots(figsize=(7.4, 3.6))
    y = np.arange(len(d))
    ax.axvline(1, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
    for i, row in d.iterrows():
        c = DEFN[row.malignant_def]
        ax.plot([row.OR_lo, row.OR_hi], [i, i], color=c, lw=1.6,
                solid_capstyle="round", zorder=3)
        ax.plot(row.OR, i, "o", ms=7, color=c, mec="white", mew=1.1, zorder=4)
        ax.text(row.OR_hi * 1.06, i, pfmt(row.p_value), va="center", fontsize=8,
                color=INK if sig[i] else MUTED,
                weight="semibold" if sig[i] else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels(d.label)
    ax.set_xscale("log")
    ax.set_xlim(0.2, 3.2)
    ax.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2]))
    ax.set_xticklabels(["0.25", "0.5", "1", "2"])
    ax.set_xlabel("Odds ratio, periphery vs core  (log scale)")
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=FAINT, lw=0.7)
    ax.yaxis.grid(False)
    save(fig, out, "F2_shortcut_forest")


def fig5_threshold(curve, out, thr):
    fig, ax = plt.subplots(figsize=(5.6, 3.5))
    ax.axhline(1, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=1)
    for mdef, g in curve.groupby("malignant_def"):
        g = g.sort_values("thr")
        c = DEFN.get(mdef, MUTED)
        ax.fill_between(g.thr, g.lo, g.hi, color=c, alpha=0.13, lw=0, zorder=2)
        ax.plot(g.thr, g.OR, color=c, lw=1.9, zorder=3)
        last = g.iloc[-1]
        ax.text(last.thr + 0.006, last.OR, DEFN_LABEL.get(mdef, mdef), color=c,
                fontsize=8, va="center", weight="semibold")
    ax.axvline(thr, color=INK, lw=0.9, ls=":", zorder=2)
    ax.set_yscale("log")
    ax.set_xlabel("G2M score threshold")
    ax.set_ylabel("Odds ratio, periphery vs core")
    ax.set_xlim(curve.thr.min(), curve.thr.max() * 1.30)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=FAINT, lw=0.7)
    save(fig, out, "F5_threshold_robustness")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--scope", default="all_patients",
                    choices=["all_patients", "paired_only", "both"],
                    help="which pooling scope the per-definition figures use")
    ap.add_argument("--defs", default="strict,author,cnv_cd45",
                    help="comma-separated malignant definitions")
    ap.add_argument("--g2m-thr", type=float, default=None)
    ap.add_argument("--s-thr", type=float, default=None)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    def rd(f, required=True):
        path = os.path.join(a.tables, f)
        if not os.path.exists(path):
            if required:
                raise SystemExit(
                    f"missing required table: {path}\n"
                    "Rerun `sbatch slurm/49_figures.sh` -- earlier versions of "
                    "that script did not export every table this needs.")
            print(f"  note: {f} not found, skipping the figures that use it")
            return None
        return pd.read_csv(path, sep="\t")

    thr, s_thr = 0.25, None
    params = rd("49_params.tsv", required=False)
    if params is not None:
        pv = params.set_index("key")["value"]
        thr = float(pv.get("G2M_THR", thr))
        s_thr = float(pv.get("S_THR", thr))
    if a.g2m_thr is not None:
        thr = a.g2m_thr
    if a.s_thr is not None:
        s_thr = a.s_thr
    if s_thr is None:
        s_thr = thr
    scopes = ["all_patients", "paired_only"] if a.scope == "both" else [a.scope]
    defs = [d.strip() for d in a.defs.split(",") if d.strip()]
    print(f"thresholds: G2M > {thr:g}, S > {s_thr:g} | scopes: {scopes} | defs: {defs}")

    pooled = rd("49_pooled.tsv")
    phase = rd("49_phase_distributions.tsv", required=False)
    tests = rd("49_phase_tests.tsv", required=False)
    anchor = rd("49_marker_anchor.tsv", required=False)
    curve = rd("49_threshold_curve.tsv", required=False)
    cells = rd("49_cells.tsv", required=False)
    if cells is not None:
        for c in ("cnv_cd45", "strict", "author"):
            if c in cells.columns:
                cells[c] = cells[c].astype(str).str.upper().isin(["TRUE", "T", "1"])

    print(f"writing figures to {a.out}")
    for mdef in defs:
        for scope in scopes:
            fig_cycling_bar(pooled, a.out, thr, mdef, scope)
            if phase is not None:
                if tests is not None:
                    fig_phase_stack(phase, tests, a.out, thr, s_thr, mdef, scope)
                fig_phase_ci(phase, a.out, mdef, scope)
        if anchor is not None:
            fig_markers(anchor, a.out, mdef)
        if cells is not None:
            fig_scores(cells, a.out, thr, mdef)
    fig2_shortcuts(pooled, a.out)
    if curve is not None:
        fig5_threshold(curve, a.out, thr)
    print("done")


if __name__ == "__main__":
    main()
