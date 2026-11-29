#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""15_fig_asr.py - figura da reconstrucao ancestral.

  a) arvore com os ramos coloridos pela probabilidade marginal de a via da
     biotina estar presente
  b) probabilidade de presenca no no da coroa de cada clado, para as vias que
     variam entre clados e para as de controle
"""
import argparse, math, os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, dendropy
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_core import Arvore, asr_binaria, _vcv, estado_ancestral_bm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util
spec = importlib.util.spec_from_file_location(
    "a14", os.path.join(os.path.dirname(os.path.abspath(__file__)), "14_asr.py"))
a14 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a14)

CMAP = LinearSegmentedColormap.from_list("bio", ["#D55E00", "#F2F2F2", "#0072B2"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--arvore", default=None)
    ap.add_argument("--via", default="Biotin")
    a = ap.parse_args()
    base = a.base
    arv = a.arvore or next((p for p in (
        os.path.join(base, "filogenia", "arvore2.treefile"),
        os.path.join(base, "filogenia", "arvore2.tre"),
        os.path.join(base, "arvore2.tre")) if os.path.exists(p)), None)
    figdir = os.path.join(base, "Figuras"); os.makedirs(figdir, exist_ok=True)

    t = a14.carregar_arvore(arv); T = Arvore(t)
    pontas = [T.rotulo[i] for i in range(T.n) if T.folha[i]]
    q = pd.read_csv(os.path.join(base, "udaeobacter", "tabela_qualidade.tsv"),
                    sep="\t", low_memory=False).set_index("acc")
    hq = set(q.index[q.HQ]) & set(pontas)
    clados = pd.read_csv(os.path.join(base, "clados_ml.tsv"),
                         sep="\t").set_index("genoma").clado.reindex(pontas)
    chave, folhas_de = a14.nos_chave(T, clados, [d for d in a14.DIVERGENTE if d in pontas])
    vias = a14.tabela_vias(base, hq)

    # ================= painel a: grade de pontos =================
    fig = plt.figure(figsize=(10.4, 5.2))
    ax1 = fig.add_axes([0.175, 0.205, 0.40, 0.745])

    nomes = [(x, "clade-varying") for x in a14.ALVO] + \
            [(x, "control") for x in a14.CONTROLE]
    cols_no = [c for c in ["raiz", "C1", "C2", "C3", "divergente"] if c in chave]
    rot_no = {"raiz": "genus\nroot", "divergente": "divergent\nlineage"}
    # Number of high-quality genomes behind each node. Only C1 and C2 carry
    # enough to support a reconstruction; a node resting on one genome, or on
    # none, must not be read as a clade-level result.
    n_hq = {}
    for c in cols_no:
        if c == "raiz":
            n_hq[c] = len(hq)
        elif c == "divergente":
            n_hq[c] = len([d for d in a14.DIVERGENTE if d in hq])
        else:
            n_hq[c] = len([g for g in pontas
                           if clados.get(g) == c and g in hq])
    for c in cols_no:
        rot_no[c] = rot_no.get(c, c) + f"\nn = {n_hq[c]}"
    dados, lab, grp = [], [], []
    for nome, g in nomes:
        bate = [p for p in vias.index if p.lower().startswith(nome.lower())]
        if not bate:
            continue
        v = vias.loc[bate].max()
        est = {gg: (1 if v[gg] >= a14.LIMIAR else 0) if gg in v.index else None
               for gg in pontas}
        if len(set(x for x in est.values() if x is not None)) < 2:
            print(f"   {nome}: invariante nos HQ, fora da figura")
            continue
        rr = asr_binaria(T, est)
        dados.append([float(rr["marginal"][chave[c]][1]) for c in cols_no])
        lab.append(nome); grp.append(g)
    D = np.array(dados)
    for k in range(len(lab)):
        y = len(lab) - 1 - k
        ax1.plot(range(len(cols_no)), [y] * len(cols_no), color="#E8E8E8",
                 lw=0.6, zorder=1)
        ax1.scatter(range(len(cols_no)), [y] * len(cols_no), c=D[k], cmap=CMAP,
                    norm=Normalize(0, 1), s=150, zorder=2,
                    edgecolors="#9A9A9A", linewidths=0.4)
        for jj, val in enumerate(D[k]):
            ax1.text(jj, y, f"{val:.2f}", fontsize=5.8, ha="center", va="center",
                     color="white" if abs(val - 0.5) > 0.35 else "#1A1A1A", zorder=3)
    ax1.set_yticks(range(len(lab))); ax1.set_yticklabels(lab[::-1], fontsize=8.5)
    ax1.set_xticks(range(len(cols_no)))
    ax1.set_xticklabels([rot_no.get(c, c) for c in cols_no], fontsize=7.6)
    ax1.set_xlim(-0.6, len(cols_no) - 0.4); ax1.set_ylim(-0.7, len(lab) - 0.3)
    nclade = sum(1 for g in grp if g == "clade-varying")
    ax1.axhline(len(lab) - nclade - 0.5, color="#555555", lw=0.8, ls=(0, (4, 3)))
    ax1.tick_params(length=0)
    for sp in ("top", "right", "left", "bottom"):
        ax1.spines[sp].set_visible(False)
    ax1.text(-0.40, 1.05, "a)", transform=ax1.transAxes, fontsize=12,
             fontweight="bold", va="top")

    cax = fig.add_axes([0.182, 0.045, 0.125, 0.016])
    cax.imshow(np.linspace(0, 1, 256).reshape(1, -1), aspect="auto", cmap=CMAP,
               extent=[0, 1, 0, 1])
    cax.set_yticks([]); cax.set_xticks([0, 0.5, 1])
    cax.set_xticklabels(["0", "0.5", "1"], fontsize=7)
    fig.text(0.318, 0.053, "P(pathway present at node)", fontsize=7.5,
             va="center", ha="left")
    for sp in cax.spines.values():
        sp.set_linewidth(0.5)

    # ============== panel b: ancestral genome size ==============
    ax2 = fig.add_axes([0.655, 0.205, 0.325, 0.745])
    g3 = sorted(hq)
    V = _vcv(T, g3)
    tam = (q.Genome_Size.reindex(g3) / (q.comp.reindex(g3) / 100) / 1e6).values
    anc, mu = estado_ancestral_bm(T, g3, tam, {k: v for k, v in chave.items()})
    cl3 = pd.Series([clados.get(g) for g in g3], index=g3)
    cor = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00"}
    ordem_cl = [c for c in ["C1", "C2", "C3", "C4", "C5", "C6", "C7"]
                if c in set(cl3.dropna())]
    rng = np.random.default_rng(0)
    for k, c in enumerate(ordem_cl):
        y = tam[[i for i, g in enumerate(g3) if cl3[g] == c]]
        ax2.scatter(k + rng.uniform(-0.13, 0.13, len(y)), y, s=16,
                    color=cor.get(c, "#9A9A9A"), alpha=0.45, linewidths=0, zorder=2)
        if c in anc:
            ax2.scatter([k], [anc[c]], marker="D", s=58,
                        facecolor=cor.get(c, "#9A9A9A"), edgecolor="white",
                        linewidths=1.1, zorder=4)
    ax2.axhline(anc.get("raiz", mu), color="#1A1A1A", lw=1.1, ls=(0, (5, 3)),
                zorder=1)
    ax2.text(len(ordem_cl) - 0.45, anc.get("raiz", mu),
             f" genus root\n {anc.get('raiz', mu):.2f} Mb", fontsize=7.2,
             va="center", ha="left", color="#1A1A1A")
    if "divergente" in anc:
        ax2.scatter([len(ordem_cl)], [anc["divergente"]], marker="D", s=58,
                    facecolor="#CC79A7", edgecolor="white", linewidths=1.1, zorder=4)
        ordem_cl = ordem_cl + ["div."]
    ax2.set_xticks(range(len(ordem_cl)))
    ax2.set_xticklabels(ordem_cl, fontsize=8.5)
    ax2.set_ylabel("Genome size, completeness-corrected (Mb)", fontsize=8.5)
    ax2.set_xlim(-0.6, len(ordem_cl) + 0.9)
    ax2.tick_params(labelsize=8, length=3, width=0.7)
    for sp in ("top", "right"):
        ax2.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax2.spines[sp].set_linewidth(0.7); ax2.spines[sp].set_color("#555555")
    ax2.grid(axis="y", color="#EFEFEF", lw=0.6); ax2.set_axisbelow(True)
    ax2.text(-0.23, 1.045, "b)", transform=ax2.transAxes, fontsize=12,
             fontweight="bold", va="top")

    out = os.path.join(figdir, "fig_asr")
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=600, facecolor="white")
    plt.close(fig)
    pd.DataFrame(D, index=lab, columns=cols_no).round(3).to_csv(
        os.path.join(base, "resultados_asr", "asr_nos_chave.tsv"), sep="\t")
    print(f">> {out}.png / .pdf")


if __name__ == "__main__":
    main()
