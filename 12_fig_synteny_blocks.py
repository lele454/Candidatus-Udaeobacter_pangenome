#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
12_fig_synteny_blocks.py - figura de sintenia em fitas (estilo plotsr).

Os genomas sao barras horizontais empilhadas; cada bloco sintenico vira uma
fita ligando a sua posicao num genoma a posicao no genoma seguinte. Fitas
azuis mantem a orientacao, laranjas estao invertidas, e fitas cruzadas sao
deslocamentos de posicao (translocacoes aparentes).

A ordem e a orientacao dos contigs de cada genoma sao INFERIDAS do
alinhamento com o genoma imediatamente acima: montagens em rascunho nao tem
ordem cromossomica. Isso tem de constar na legenda. Fronteiras de contig
aparecem como marcas claras na barra.

Saida: Figuras/fig_sintenia_blocos.{png,pdf} e Figuras/sintenia_blocos.tsv

Uso:
  python3 12_fig_synteny_blocks.py --base ~/Pan
  python3 12_fig_synteny_blocks.py --base ~/Pan --min-bloco 10000
"""
import argparse, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

FWD, REV = "#0072B2", "#D55E00"
CLADE_COLOUR = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00",
                "divergent": "#CC79A7"}
PADRAO = ["GCA_963805485.1", "GCA_963776065.1", "GCA_963735805.1", "GCA_963745525.1"]


def ler_coords(f):
    out = []
    for ln in open(f):
        p = ln.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        try:
            s1, e1, s2, e2 = (int(float(p[0])), int(float(p[1])),
                              int(float(p[2])), int(float(p[3])))
            idy = float(p[6])
        except ValueError:
            continue
        out.append((p[-2], s1, e1, p[-1], s2, e2, idy, abs(e1 - s1) + 1))
    return pd.DataFrame(out, columns=["cr", "s1", "e1", "cq", "s2", "e2",
                                      "idy", "len"])


def achar_par(sd, A, B):
    """devolve (df, invertido) procurando A__B e B__A."""
    f = os.path.join(sd, "coords", f"{A}__{B}.coords.tsv")
    if os.path.exists(f):
        return ler_coords(f), False
    f = os.path.join(sd, "coords", f"{B}__{A}.coords.tsv")
    if os.path.exists(f):
        d = ler_coords(f)
        d = d.rename(columns={"cr": "cq", "s1": "s2", "e1": "e2",
                              "cq": "cr", "s2": "s1", "e2": "e1"})
        return d, True
    return None, False


class Layout:
    """contigs concatenated on a linear axis, with order and orientation."""

    def __init__(self, lengths, ordem=None, flip=None, gap_frac=0.004):
        self.len = dict(zip(lengths.contig, lengths.len))
        total = sum(self.len.values())
        self.gap = total * gap_frac
        self.ordem = ordem or list(lengths.sort_values("len", ascending=False).contig)
        self.flip = flip or {}
        self.off, acc = {}, 0.0
        for c in self.ordem:
            self.off[c] = acc
            acc += self.len[c] + self.gap
        self.total = acc - self.gap

    def x(self, contig, pos):
        L = self.len[contig]
        p = (L - pos + 1) if self.flip.get(contig) else pos
        return self.off[contig] + p


def ordenar_por(prev_layout, d, lengths_q):
    """order and orientation of the lower genome contigs, from the upper one."""
    d = d[d.cr.isin(prev_layout.len)]
    pos, flip = {}, {}
    for c, g in d.groupby("cq"):
        if not len(g):
            continue
        w = g.len.values.astype(float)
        xr = np.array([prev_layout.x(r.cr, (r.s1 + r.e1) / 2) for r in g.itertuples()])
        pos[c] = float((xr * w).sum() / w.sum())
        dir_r = np.sign(g.e1.values - g.s1.values)
        dir_q = np.sign(g.e2.values - g.s2.values)
        flip[c] = ((dir_r * dir_q) * w).sum() < 0
    todos = list(lengths_q.contig)
    sem = [c for c in todos if c not in pos]
    ordem = sorted([c for c in todos if c in pos], key=lambda c: pos[c]) + sem
    return ordem, flip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--dir", default="sintenia")
    ap.add_argument("--genomas", default=",".join(PADRAO),
                    help="stacking order, comma separated")
    ap.add_argument("--min-bloco", type=int, default=5000)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    base = a.base
    sd = os.path.join(base, a.dir)
    figdir = os.path.join(base, "Figuras")
    os.makedirs(figdir, exist_ok=True)
    out = a.out or os.path.join(figdir, "fig_sintenia_blocos")
    accs = [g.strip() for g in a.genomas.split(",") if g.strip()]

    comp = {}
    for g in accs:
        f = os.path.join(sd, f"{g}.lengths.tsv")
        if not os.path.exists(f):
            raise SystemExit(f"ERROR: {f} not found. Run 10_synteny.sh.")
        comp[g] = pd.read_csv(f, sep="\t", names=["contig", "len"])

    fcl = os.path.join(base, "clados_ml.tsv")
    clade = (pd.read_csv(fcl, sep="\t").set_index("genoma").clado
             if os.path.exists(fcl) else pd.Series(dtype=str))

    # pares consecutivos
    pares = []
    for A, B in zip(accs, accs[1:]):
        d, _ = achar_par(sd, A, B)
        if d is None:
            raise SystemExit(f"ERROR: no coordinates for {A} x {B}.")
        pares.append(d[d.len >= a.min_bloco].copy())

    # layouts encadeados
    layouts = [Layout(comp[accs[0]])]
    for k, (A, B) in enumerate(zip(accs, accs[1:])):
        ordem, flip = ordenar_por(layouts[k], pares[k], comp[B])
        layouts.append(Layout(comp[B], ordem=ordem, flip=flip))

    larg = max(l.total for l in layouts)
    ALT, VAO = 0.16, 1.0
    fig, ax = plt.subplots(figsize=(10.2, 1.15 * len(accs) + 1.5))
    regs = []

    for i, (g, lay) in enumerate(zip(accs, layouts)):
        y = -i * VAO
        c = CLADE_COLOUR.get(clade.get(g, ""), "#9A9A9A")
        for ctg in lay.ordem:
            x0 = lay.off[ctg] / 1e6
            w = lay.len[ctg] / 1e6
            ax.add_patch(Rectangle((x0, y - ALT / 2), w, ALT, facecolor=c,
                                   edgecolor="white", linewidth=0.8, zorder=3))
        ax.text(-larg / 1e6 * 0.012, y, f"{g.replace('GCA_', '')}",
                fontsize=8, ha="right", va="center")
        ax.text(-larg / 1e6 * 0.012, y - 0.235, clade.get(g, ""), fontsize=7,
                ha="right", va="center", color=c)

    for k, d in enumerate(pares):
        top, bot = layouts[k], layouts[k + 1]
        yt = -k * VAO - ALT / 2
        yb = -(k + 1) * VAO + ALT / 2
        for r in d.itertuples():
            if r.cr not in top.len or r.cq not in bot.len:
                continue
            xa1, xa2 = top.x(r.cr, r.s1) / 1e6, top.x(r.cr, r.e1) / 1e6
            xb1, xb2 = bot.x(r.cq, r.s2) / 1e6, bot.x(r.cq, r.e2) / 1e6
            inv = (xa2 - xa1) * (xb2 - xb1) < 0
            ax.add_patch(Polygon([(xa1, yt), (xa2, yt), (xb2, yb), (xb1, yb)],
                                 closed=True, facecolor=REV if inv else FWD,
                                 alpha=0.26, edgecolor="none", zorder=2))
            regs.append({"upper": accs[k], "lower": accs[k + 1],
                         "contig_upper": r.cr, "contig_lower": r.cq,
                         "len_bp": int(r.len), "identity": r.idy,
                         "inverted": bool(inv)})

    ax.set_xlim(-larg / 1e6 * 0.10, larg / 1e6 * 1.01)
    ax.set_ylim(-(len(accs) - 1) * VAO - 0.55, 0.42)
    ax.set_yticks([])
    ax.set_xlabel("Position (Mb)", fontsize=9)
    ax.tick_params(axis="x", labelsize=8, length=3, width=0.7)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.7)
    ax.spines["bottom"].set_color("#555555")

    hs = [plt.Line2D([], [], color=FWD, lw=6, alpha=0.4, label="same orientation"),
          plt.Line2D([], [], color=REV, lw=6, alpha=0.4, label="inverted")]
    ax.legend(handles=hs, fontsize=8, frameon=False, loc="upper center",
              bbox_to_anchor=(0.5, 1.12), ncol=2)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)

    t = pd.DataFrame(regs)
    ft = os.path.join(figdir, "sintenia_blocos.tsv")
    t.to_csv(ft, sep="\t", index=False)
    print(f">> {out}.png / .pdf\n>> {ft}")
    if len(t):
        print(f"\nblocks >= {a.min_bloco} bp per pair:")
        print(t.groupby(["upper", "lower"]).agg(
            blocks=("len_bp", "size"), inverted=("inverted", "sum"),
            aligned_Mb=("len_bp", lambda s: round(s.sum() / 1e6, 2)),
            median_bp=("len_bp", "median")).to_string())


if __name__ == "__main__":
    main()
