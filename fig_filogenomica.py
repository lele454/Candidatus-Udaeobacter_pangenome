#!/usr/bin/env python3
"""40_fig_filogenomica.py - Figura 1: arvore filogenomica dos 160 genomas.

Enraiza nos grupos externos, poda-os para exibicao, marca os genomas-tipo
e desenha barras de clado. Saida em PDF, SVG e PNG 600 dpi.

Uso:
  python3 40_fig_filogenomica.py
  python3 40_fig_filogenomica.py --arvore X.contree --clados Y.tsv --saida Figuras/Fig1
"""
import argparse, csv, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

EXTERNOS = ["GCF_004341915.1", "GCF_001613545.1", "GCF_900105685.1", "GCA_988141115.1"]
TINTA, REALCE = "#1a1a1a", "#b44b1f"

p = argparse.ArgumentParser()
p.add_argument("--arvore", default="filogenia/arvore2.contree")
p.add_argument("--clados", default="clados_ml.tsv")
p.add_argument("--tipos",  default="tipos.tsv")
p.add_argument("--saida",  default="Figuras/Fig1_filogenomica")
p.add_argument("--altura", type=float, default=9.6, help="altura em polegadas")
p.add_argument("--escala", type=float, default=0.05, help="barra de escala")
a = p.parse_args()

for f in (a.arvore, a.clados, a.tipos):
    if not os.path.exists(f): sys.exit(f"ERRO: nao achei {f}")

clado = {r["genoma"]: r["clado"] for r in csv.DictReader(open(a.clados), delimiter="\t")}
tipos = {r["genoma"]: r["epiteto"] for r in csv.DictReader(open(a.tipos), delimiter="\t")}

t = Phylo.read(a.arvore, "newick")
alvo = [x for x in t.get_terminals() if x.name in EXTERNOS]
if alvo:
    t.root_with_outgroup(t.common_ancestor(alvo))
    for n in EXTERNOS:
        try: t.prune(n)
        except Exception: pass
else:
    print("AVISO: nenhum grupo externo encontrado; arvore usada como esta")
t.ladderize()
t.root.branch_length = 0.0

pontas = t.get_terminals()
y = {id(c): i for i, c in enumerate(pontas)}
def calc_y(c):
    if c.is_terminal(): return y[id(c)]
    v = [calc_y(k) for k in c.clades]; y[id(c)] = (min(v) + max(v)) / 2; return y[id(c)]
calc_y(t.root)
x = {}
def calc_x(c, d=0.0):
    d += (c.branch_length or 0.0); x[id(c)] = d
    for k in c.clades: calc_x(k, d)
calc_x(t.root)

fig, ax = plt.subplots(figsize=(7.0, a.altura))
for c in t.find_clades():
    if c is t.root: continue
    caminho = t.get_path(c); pai = caminho[-2] if len(caminho) > 1 else t.root
    ax.plot([x[id(pai)], x[id(c)]], [y[id(c)]] * 2, lw=.45, color=TINTA,
            solid_capstyle="butt", zorder=2)
for c in t.get_nonterminals():
    if len(c.clades) < 2: continue
    ys = [y[id(k)] for k in c.clades]
    ax.plot([x[id(c)]] * 2, [min(ys), max(ys)], lw=.45, color=TINTA,
            solid_capstyle="butt", zorder=2)
    try: s = float(c.confidence)
    except (TypeError, ValueError): s = None
    if s is not None and s >= 95:
        ax.plot(x[id(c)], y[id(c)], "o", ms=1.5, color=TINTA, mew=0, zorder=3)

xmax = max(x.values()); xrot = xmax * 1.03
marcados = sorted(((y[id(c)], c) for c in pontas if c.name in tipos), key=lambda q: q[0])
if not marcados: print("AVISO: nenhum genoma de tipos.tsv esta na arvore")
VAO, ys_rot = 3.4, []
for yt, _ in marcados:
    ys_rot.append(yt if not ys_rot else max(yt, ys_rot[-1] + VAO))
for (yt, c), yl in zip(marcados, ys_rot):
    ax.plot(x[id(c)], yt, "o", ms=3.0, color=REALCE, mew=0, zorder=4)
    ax.plot([x[id(c)], xrot], [yt, yl], lw=.35, color=REALCE, alpha=.55, zorder=1)
    ax.annotate(c.name, (xrot, yl), xytext=(3, 0), textcoords="offset points",
                va="center", ha="left", fontsize=5.6, color=REALCE, annotation_clip=False)
    ax.annotate(f'“Ca. U. {tipos[c.name]}”', (xrot, yl), xytext=(55, 0),
                textcoords="offset points", va="center", ha="left", fontsize=5.6,
                color=REALCE, fontstyle="italic", annotation_clip=False)

xbar = xmax * 1.90
for cl in sorted(set(clado.values()), key=lambda s: int("".join(filter(str.isdigit, s)) or 0)):
    idx = [y[id(c)] for c in pontas if clado.get(c.name) == cl]
    if not idx: continue
    ax.plot([xbar] * 2, [min(idx) - .4, max(idx) + .4], lw=1.6, color=TINTA,
            solid_capstyle="butt", clip_on=False, zorder=3)
    ax.annotate(cl, (xbar, (min(idx) + max(idx)) / 2), xytext=(4, 0),
                textcoords="offset points", va="center", ha="left",
                fontsize=6.2, color=TINTA, annotation_clip=False)

ax.plot([0, a.escala], [-4.5, -4.5], lw=.8, color=TINTA, clip_on=False)
ax.annotate(f"{a.escala}", (a.escala / 2, -4.5), xytext=(0, -7),
            textcoords="offset points", ha="center", va="top", fontsize=6.2,
            color=TINTA, annotation_clip=False)
ax.set_xlim(-xmax * .01, xbar * 1.02); ax.set_ylim(len(pontas) + 1, -8.5); ax.axis("off")
fig.subplots_adjust(left=.012, right=.86, top=.995, bottom=.008)

os.makedirs(os.path.dirname(a.saida) or ".", exist_ok=True)
for ext in ("pdf", "svg"): fig.savefig(f"{a.saida}.{ext}")
fig.savefig(f"{a.saida}.png", dpi=600, facecolor="white")
print(f">> {len(pontas)} pontas | {len(set(clado.values()))} clados | "
      f"{len(marcados)} tipos marcados\n>> {a.saida}.{{pdf,svg,png}}")
