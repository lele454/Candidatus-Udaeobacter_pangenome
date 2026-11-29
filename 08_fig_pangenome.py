#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08_fig_pangenome.py - two-panel pangenome figure.

Writes two figures:

  fig_pangenoma  a) pangenome accumulation with a Heaps' law fit
                 b) core accumulation, soft (>= 95%) and strict (100%),
                    on its own y-scale
  fig_flor       flower plot: soft core in the centre, per-genome accessory
                 in the petal body, genome-specific families at the tip

Everything in the figure is in English. Per-genome counts and the fitted
parameters are also written to Figuras/ as TSV.

Usage (from the Pan folder):
  python3 08_fig_pangenome.py
  python3 08_fig_pangenome.py --rtab pangenoma/mq70_id05/flat/gene_presence_absence.Rtab
"""
import argparse, math, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle

CLADE_COLOUR = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00",
                "divergent": "#CC79A7"}
OTHER_CLADES = "#9A9A9A"
DIVERGENT = ["GCA_060607295.1", "GCA_062000976.1", "GCA_062001003.1"]
PAN_COLOUR, CORE_COLOUR, FIT_COLOUR = "#0072B2", "#D55E00", "#1A1A1A"


def find_rtab(base, which):
    cands = [os.path.join(base, f"{which}_id05_Rtab"),
             os.path.join(base, "pangenoma", f"{which}_id05", "flat",
                          "gene_presence_absence.Rtab"),
             os.path.join(base, "udaeobacter", f"{which}_id05_Rtab")]
    return next((p for p in cands if os.path.exists(p)), None)


def accumulation(m, perms, rng, soft=0.95):
    """m: families x genomes boolean. Returns pan, soft-core, strict-core."""
    G = m.shape[1]
    pan = np.empty((perms, G), dtype=np.int64)
    sof = np.empty((perms, G), dtype=np.int64)
    stc = np.empty((perms, G), dtype=np.int64)
    for p in range(perms):
        order = rng.permutation(G)
        seen = np.zeros(m.shape[0], dtype=bool)
        cnt = np.zeros(m.shape[0], dtype=np.int32)
        for k, j in enumerate(order, start=1):
            col = m[:, j]
            seen |= col
            cnt += col
            pan[p, k - 1] = seen.sum()
            sof[p, k - 1] = (cnt >= soft * k).sum()
            stc[p, k - 1] = (cnt >= k).sum()
    return pan, sof, stc


def heaps(x, y):
    """n = K N^alpha, fitted by least squares in log-log space (N >= 2)."""
    s = x >= 2
    b, a = np.polyfit(np.log(x[s]), np.log(y[s]), 1)
    return math.exp(a), b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--set", default="hq", choices=["hq", "mq70", "sprep"])
    ap.add_argument("--rtab", default=None)
    ap.add_argument("--perms", type=int, default=200)
    ap.add_argument("--soft", type=float, default=0.95,
                    help="soft-core threshold (fraction of genomes)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--layout", default="combined",
                    choices=["combined", "separate"],
                    help="one figure with both panels, or two figures")
    ap.add_argument("--no-labels", action="store_true")
    ap.add_argument("--font", type=float, default=4.6)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    base = a.base
    rtab = a.rtab or find_rtab(base, a.set)
    if not rtab:
        raise SystemExit(f"ERROR: Rtab for '{a.set}' not found under {base}.")
    figdir = os.path.join(base, "Figuras")
    os.makedirs(figdir, exist_ok=True)
    out = a.out or os.path.join(figdir, "fig_pangenoma")

    d = pd.read_csv(rtab, sep="\t", index_col=0)
    m = d.values > 0
    gen = list(d.columns)
    G = len(gen)
    print(f">> {rtab}: {m.shape[0]} families x {G} genomes")

    pres = m.sum(1)
    soft_n = int(np.ceil(a.soft * G))
    core_mask = pres >= soft_n
    n_core = int(core_mask.sum())
    n_single = int((pres == 1).sum())
    print(f">> soft core (>= {a.soft:.0%} = {soft_n} genomes): {n_core}")
    print(f">> strict core (100%): {int((pres == G).sum())} | singletons: {n_single}")

    rng = np.random.default_rng(a.seed)
    pan, core, strict = accumulation(m, a.perms, rng, a.soft)
    x = np.arange(1, G + 1)
    pan_mu, core_mu, strict_mu = pan.mean(0), core.mean(0), strict.mean(0)
    K, alpha = heaps(x, pan_mu)
    print(f">> Heaps: K = {K:.1f}, alpha = {alpha:.3f} "
          f"({'open' if alpha > 0.0 and alpha < 1 else '?'}; "
          f"{'open' if alpha > 0.3 else 'closed-ish'} by the usual cut-off)")

    # ---- per-genome counts
    fcl = os.path.join(base, "clados_ml.tsv")
    clade = (pd.read_csv(fcl, sep="\t").set_index("genoma").clado.reindex(gen).fillna("")
             if os.path.exists(fcl) else pd.Series("", index=gen))
    if not os.path.exists(fcl):
        print(f">> WARNING: {fcl} not found - petals will be grey.")
    clade = pd.Series([("divergent" if g in DIVERGENT else clade[g]) for g in gen],
                      index=gen)

    acc, spec = [], []
    for j, g in enumerate(gen):
        col = m[:, j]
        acc.append(int((col & ~core_mask & (pres > 1)).sum()))
        spec.append(int((col & (pres == 1)).sum()))
    tab = pd.DataFrame({"genome": gen, "clade": clade.values,
                        "soft_core": n_core, "accessory": acc,
                        "genome_specific": spec})
    tab["total"] = tab.soft_core + tab.accessory + tab.genome_specific
    ordem = {"C1": 0, "C2": 1, "C3": 2, "divergent": 3}
    tab = tab.sort_values(["clade", "genome"],
                          key=lambda s: s.map(ordem).fillna(9) if s.name == "clade" else s)
    tab = tab.reset_index(drop=True)
    tab.to_csv(os.path.join(figdir, "contagens_flor.tsv"), sep="\t", index=False)
    pd.DataFrame({"n_genomes": x, "pangenome_mean": pan_mu,
                  "pangenome_p5": np.percentile(pan, 5, axis=0),
                  "pangenome_p95": np.percentile(pan, 95, axis=0),
                  "softcore_mean": core_mu,
                  "softcore_p5": np.percentile(core, 5, axis=0),
                  "softcore_p95": np.percentile(core, 95, axis=0),
                  "strictcore_mean": strict_mu}).to_csv(
        os.path.join(figdir, "curvas_acumulacao.tsv"), sep="\t", index=False)

    # ---------------- painel a: curvas ----------------
    def painel_curvas(ax):
        ax.fill_between(x, np.percentile(pan, 5, axis=0),
                        np.percentile(pan, 95, axis=0),
                        color=PAN_COLOUR, alpha=0.18, linewidth=0)
        ax.plot(x, pan_mu, color=PAN_COLOUR, lw=2.0, label="Pangenome")
        ax.plot(x, K * x ** alpha, color=FIT_COLOUR, lw=1.4, ls=(0, (5, 3)),
                label="Heaps' law: $n = %s\\,N^{%.2f}$" % (f"{K:,.0f}", alpha))
        ax.fill_between(x, np.percentile(strict, 5, axis=0),
                        np.percentile(strict, 95, axis=0),
                        color=CORE_COLOUR, alpha=0.18, linewidth=0)
        ax.plot(x, strict_mu, color=CORE_COLOUR, lw=2.0,
                label="Core (shared by all sampled genomes)")
        # log axis: without it the core curve is squashed against zero
        ax.set_yscale("log")
        ax.set_xlim(1, G)
        ax.set_xlabel("Number of genomes", fontsize=9)
        ax.set_ylabel("Gene families", fontsize=9)
        ax.tick_params(labelsize=8, length=3, width=0.7)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_linewidth(0.7)
            ax.spines[sp].set_color("#555555")
        ax.grid(axis="y", which="major", color="#E8E8E8", lw=0.6)
        ax.set_axisbelow(True)
        ax.legend(fontsize=7.4, frameon=False, loc="center left")

    # ---------------- painel b: flor ----------------
    def painel_flor(ax, bbox_leg=0.5):
        ax.set_aspect("equal"); ax.axis("off")
        N = len(tab)
        RC = 0.30
        tot = (tab.accessory + tab.genome_specific).values
        blo, bhi = tot.min(), tot.max()
        frac = 0.55 + 0.45 * (tot - blo) / max(bhi - blo, 1)
        LMAX, WID = 0.80, 2 * math.pi / N * 0.80
        for i, row in tab.iterrows():
            th = math.pi / 2 - 2 * math.pi * i / N
            Lp = LMAX * frac[i]
            cx, cy = (RC + Lp / 2) * math.cos(th), (RC + Lp / 2) * math.sin(th)
            c = CLADE_COLOUR.get(row.clade, OTHER_CLADES)
            ax.add_patch(Ellipse((cx, cy), Lp, max(WID * (RC + Lp / 2), 0.055),
                                 angle=math.degrees(th), facecolor=c, alpha=0.42,
                                 edgecolor=c, linewidth=0.5, zorder=2))
            g = math.degrees(th) % 360
            flip = 90 < g < 270
            rot = (g + 180) if flip else g
            for rr, val in (((RC + Lp * 0.46), row.accessory),
                            ((RC + Lp + 0.075), row.genome_specific)):
                ax.text(rr * math.cos(th), rr * math.sin(th), f"{val:,}",
                        fontsize=a.font, ha="center", va="center", rotation=rot,
                        rotation_mode="anchor", color="#1A1A1A", zorder=4)
            if not a.no_labels:
                rr = RC + Lp + 0.175
                ax.text(rr * math.cos(th), rr * math.sin(th),
                        row.genome.replace("GCA_", "").replace("GCF_", "").split(".")[0],
                        fontsize=a.font - 0.5, ha="right" if flip else "left",
                        va="center", rotation=rot, rotation_mode="anchor",
                        color="#4D4D4D", zorder=4)
        ax.add_patch(Circle((0, 0), RC, facecolor="#8C1D18", edgecolor="none", zorder=3))
        ax.text(0, 0.035, f"{n_core:,}", fontsize=11, fontweight="bold", color="white",
                ha="center", va="center", zorder=4)
        ax.text(0, -0.075, "soft core", fontsize=6.2, color="white",
                ha="center", va="center", zorder=4)
        lim = RC + LMAX + (0.30 if not a.no_labels else 0.15)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        hs = [plt.Line2D([], [], marker="s", ls="", markersize=5.5,
                         markerfacecolor=CLADE_COLOUR[k], markeredgecolor="none",
                         label=k) for k in CLADE_COLOUR if k in set(tab.clade)]
        if (~tab.clade.isin(CLADE_COLOUR)).any():
            hs.append(plt.Line2D([], [], marker="s", ls="", markersize=5.5,
                                 markerfacecolor=OTHER_CLADES, markeredgecolor="none",
                                 label="other clades"))
        ax.get_figure().legend(handles=hs, fontsize=7.4, frameon=False,
                               loc="lower center", ncol=len(hs),
                               bbox_to_anchor=(bbox_leg, 0.012),
                               handletextpad=0.35, columnspacing=1.1)

    # ---------------- montagem ----------------
    outs = []
    if a.layout == "combined":
        fig = plt.figure(figsize=(11.2, 5.4))
        ax1 = fig.add_axes([0.065, 0.115, 0.345, 0.80])
        ax2 = fig.add_axes([0.475, 0.065, 0.515, 0.92])
        painel_curvas(ax1)
        painel_flor(ax2, bbox_leg=0.735)
        ax1.text(-0.175, 1.085, "a)", transform=ax1.transAxes, fontsize=12,
                 fontweight="bold", va="top")
        ax2.text(0.01, 0.995, "b)", transform=ax2.transAxes, fontsize=12,
                 fontweight="bold", va="top")
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}.{ext}", dpi=600, facecolor="white")
        plt.close(fig)
        outs.append(f"{out}.png / .pdf")
    else:
        fig, ax = plt.subplots(figsize=(5.0, 4.0))
        painel_curvas(ax)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}.{ext}", dpi=600, facecolor="white")
        plt.close(fig)
        outs.append(f"{out}.png / .pdf")
        fig = plt.figure(figsize=(6.4, 6.0))
        painel_flor(fig.add_axes([0.02, 0.055, 0.96, 0.925]))
        fout = os.path.join(figdir, "fig_flor")
        for ext in ("png", "pdf"):
            fig.savefig(f"{fout}.{ext}", dpi=600, facecolor="white")
        plt.close(fig)
        outs.append(f"{fout}.png / .pdf")

    for o in outs:
        print(f">> {o}")
    print(f">> {figdir}/contagens_flor.tsv, {figdir}/curvas_acumulacao.tsv")


if __name__ == "__main__":
    main()
