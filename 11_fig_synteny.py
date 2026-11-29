#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
11_fig_synteny.py - dotplots de macrossintenia e tabela resumo.

Le as coordenadas geradas por 10_synteny.sh. Contigs sao concatenados em
ordem decrescente de tamanho para formar um eixo linear; essa ordem e
arbitraria e NAO representa ordem cromossomica. Por isso os blocos aparecem
deslocados entre painecois: o que se le e a colinearidade local dentro de
cada bloco, nao a ordem dos blocos.

Saida: Figuras/fig_sintenia.{png,pdf} e Figuras/sintenia_resumo.tsv

Uso:
  python3 11_fig_synteny.py --base ~/Pan
"""
import argparse, glob, os, re, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

FWD, REV = "#0072B2", "#D55E00"
CLADE_COLOUR = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00",
                "divergent": "#CC79A7"}


def ler_coords(f):
    """show-coords -T -H -c -l, de nucmer (13 col) ou promer (17 col)."""
    linhas = []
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
        linhas.append((p[-2], s1, e1, p[-1], s2, e2, idy, abs(e1 - s1) + 1))
    return pd.DataFrame(linhas, columns=["cr", "s1", "e1", "cq", "s2", "e2",
                                         "idy", "len"])


def offsets(lengths):
    """contig -> offset on the linear axis, by decreasing size."""
    d = lengths.sort_values("len", ascending=False)
    off, acc = {}, 0
    for c, L in zip(d.contig, d.len):
        off[c] = acc
        acc += L
    return off, acc


def cobertura(iv, total):
    """fracao coberta, unindo intervalos sobrepostos."""
    if not len(iv):
        return 0.0
    iv = sorted((min(a, b), max(a, b)) for a, b in iv)
    soma, ca, cb = 0, iv[0][0], iv[0][1]
    for a, b in iv[1:]:
        if a <= cb:
            cb = max(cb, b)
        else:
            soma += cb - ca + 1
            ca, cb = a, b
    soma += cb - ca + 1
    return soma / total if total else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--dir", default="sintenia")
    ap.add_argument("--min-bloco", type=int, default=1000,
                    help="comprimento minimo de alinhamento, em pb")
    ap.add_argument("--ncol", type=int, default=3)
    a = ap.parse_args()

    base = a.base
    sd = os.path.join(base, a.dir)
    figdir = os.path.join(base, "Figuras")
    os.makedirs(figdir, exist_ok=True)

    arquivos = sorted(glob.glob(os.path.join(sd, "coords", "*.coords.tsv")))
    if not arquivos:
        raise SystemExit(f"ERROR: no .coords.tsv in {sd}/coords. Run 10_synteny.sh.")

    fcl = os.path.join(base, "clados_ml.tsv")
    clade = (pd.read_csv(fcl, sep="\t").set_index("genoma").clado
             if os.path.exists(fcl) else pd.Series(dtype=str))

    comp = {}
    for f in glob.glob(os.path.join(sd, "*.lengths.tsv")):
        acc = os.path.basename(f).replace(".lengths.tsv", "")
        comp[acc] = pd.read_csv(f, sep="\t", names=["contig", "len"])

    pares, resumo = [], []
    for f in arquivos:
        A, B = os.path.basename(f).replace(".coords.tsv", "").split("__")
        d = ler_coords(f)
        d = d[d.len >= a.min_bloco]
        if not len(d) or A not in comp or B not in comp:
            print(f">> {A} x {B}: no alignments above {a.min_bloco} bp")
            continue
        oA, LA = offsets(comp[A])
        oB, LB = offsets(comp[B])
        d = d[d.cr.isin(oA) & d.cq.isin(oB)].copy()
        d["x1"] = d.cr.map(oA) + d.s1
        d["x2"] = d.cr.map(oA) + d.e1
        d["y1"] = d.cq.map(oB) + d.s2
        d["y2"] = d.cq.map(oB) + d.e2
        d["inv"] = (d.e2 - d.s2) * (d.e1 - d.s1) < 0
        pares.append((A, B, d, LA, LB))

        cobA = cobertura(list(zip(d.s1, d.e1)), comp[A].len.sum())
        cobB = cobertura(list(zip(d.s2, d.e2)), comp[B].len.sum())
        resumo.append({
            "ref": A, "query": B,
            "clade_ref": clade.get(A, ""), "clade_query": clade.get(B, ""),
            "comparison": ("within-clade" if clade.get(A, "x") == clade.get(B, "y")
                           else "between-clade"),
            "blocks": len(d),
            "median_block_bp": int(d.len.median()),
            "longest_block_bp": int(d.len.max()),
            "aligned_bp": int(d.len.sum()),
            "aligned_fraction_ref": round(cobA, 4),
            "aligned_fraction_query": round(cobB, 4),
            "weighted_identity": round(float((d.idy * d.len).sum() / d.len.sum()), 2),
            "inverted_blocks": int(d.inv.sum())})

    if not pares:
        raise SystemExit("ERROR: no pair with usable alignments.")

    tab = pd.DataFrame(resumo).sort_values(["comparison", "ref", "query"])
    fres = os.path.join(figdir, "sintenia_resumo.tsv")
    tab.to_csv(fres, sep="\t", index=False)
    print(tab.to_string(index=False))

    ncol = min(a.ncol, len(pares))
    nrow = int(np.ceil(len(pares) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.3 * ncol, 3.5 * nrow),
                             squeeze=False)
    for k, (A, B, d, LA, LB) in enumerate(pares):
        ax = axes[k // ncol][k % ncol]
        segs = [[(r.x1 / 1e6, r.y1 / 1e6), (r.x2 / 1e6, r.y2 / 1e6)]
                for r in d.itertuples()]
        cols = [REV if r.inv else FWD for r in d.itertuples()]
        ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.9))
        # contig boundaries
        for off, L, eixo in ((offsets(comp[A])[0], LA, "x"),
                             (offsets(comp[B])[0], LB, "y")):
            for v in sorted(off.values())[1:]:
                (ax.axvline if eixo == "x" else ax.axhline)(
                    v / 1e6, color="#E0E0E0", lw=0.4, zorder=0)
        ax.set_xlim(0, LA / 1e6); ax.set_ylim(0, LB / 1e6)
        ca, cb = clade.get(A, "?"), clade.get(B, "?")
        ax.set_xlabel(f"{A.replace('GCA_', '')}  ({ca})", fontsize=7.5)
        ax.set_ylabel(f"{B.replace('GCA_', '')}  ({cb})", fontsize=7.5)
        ax.set_title("within clade" if ca == cb else "between clades",
                     fontsize=8.5, color=CLADE_COLOUR.get(ca if ca == cb else "", "#4D4D4D"))
        ax.tick_params(labelsize=7, length=3, width=0.7)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_linewidth(0.7); ax.spines[sp].set_color("#555555")
    for k in range(len(pares), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")

    hs = [plt.Line2D([], [], color=FWD, lw=2, label="same orientation"),
          plt.Line2D([], [], color=REV, lw=2, label="inverted")]
    fig.legend(handles=hs, fontsize=8, frameon=False, loc="lower center",
               ncol=2, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    fout = os.path.join(figdir, "fig_sintenia")
    for ext in ("png", "pdf"):
        fig.savefig(f"{fout}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)
    print(f"\n>> {fout}.png / .pdf\n>> {fres}")
    print("Axes in Mb; contigs concatenated by decreasing size, "
          "ordem arbitraria.")


if __name__ == "__main__":
    main()
