#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
07_fig_tree.py - circular maximum-likelihood tree with metadata rings.

Default rings (inner -> outer): biotin biosynthesis, genome size (bars).
Optional rings: environment and country, if metadata is available
(see 06_metadata.py). Select them with --rings.

Everything in the figure is in English. A machine-readable copy of the
colour key is written next to the figure.

Usage (from the Pan folder):
  python3 07_fig_tree.py
  python3 07_fig_tree.py --rings environment,country,biotin
"""
import argparse, math, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import dendropy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Wedge, Rectangle
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap

CMAP_ASR = LinearSegmentedColormap.from_list(
    "asr", ["#D55E00", "#F2F2F2", "#0072B2"])

OUTGROUPS = ["GCA_988141115.1", "GCF_001613545.1", "GCF_004341915.1", "GCF_900105685.1"]
DIVERGENT = ["GCA_060607295.1", "GCA_062000976.1", "GCA_062001003.1"]
BIOTIN_MODULES = ["M00123", "M00577", "M00950", "M00573"]

CLADE_COLOUR = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00",
                "divergent": "#CC79A7", "type species": "#1A1A1A"}
OTHER_CLADES = "#9A9A9A"
BAR_COLOUR = "#8A8A8A"
EMPTY = "#E8E8E8"

# ring palette: deliberately distinct from the clade colours on the branches.
# validated for colour-vision deficiency (lightness band, chroma floor,
# deuteranopia/tritanopia dE on adjacent pairs).
PALETTE = ["#E69F00", "#56B4E9", "#6A3D9A", "#117733", "#882255",
           "#999933", "#B15928", "#009999"]

ENV_LABEL = {"pastagem_natural": "natural grassland", "pastagem_manejada": "managed pasture",
             "agricola": "arable soil", "floresta": "forest",
             "tundra_permafrost": "tundra / permafrost", "zona_umida": "wetland / peat",
             "deserto_arido": "desert / arid", "solo_outro": "other soil",
             "desconhecido": "no metadata"}
RING_TITLE = {"environment": "Environment", "country": "Country / region",
              "biotin": "Biotin biosynthesis"}


def pol(r, th):
    return r * math.cos(th), r * math.sin(th)


def load_tree(path):
    t = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    t.is_rooted = True
    tips = {n.taxon.label for n in t.leaf_node_iter()}
    og = [o for o in OUTGROUPS if o in tips]
    if og:
        m = t.mrca(taxon_labels=og) if len(og) > 1 else t.find_node_with_taxon_label(og[0])
        t.reroot_at_edge(m.edge, update_bipartitions=False)
        t.prune_taxa_with_labels(og)
    t.ladderize(ascending=True)
    for nd in t.preorder_node_iter():
        nd.r = 0.0 if nd.parent_node is None else nd.parent_node.r + (nd.edge.length or 0.0)
    return t


def support(nd):
    """IQ-TREE 'SH-aLRT/UFBoot' node label -> (alrt, ufboot)."""
    lab = nd.label
    if not lab or "/" not in lab:
        return None, None
    try:
        a, b = lab.split("/")[:2]
        return float(a), float(b)
    except ValueError:
        return None, None


def read_provenance(base, genomes):
    for name in ("metadados_curados.tsv", "metadados_classificados.tsv"):
        f = os.path.join(base, "udaeobacter", name)
        if os.path.exists(f):
            d = pd.read_csv(f, sep="\t").set_index("genoma")
            env = d.get("ambiente_curado")
            if env is None or (env.astype(str).str.strip() == "").all():
                env = d["ambiente_auto"]
            else:
                env = (env.astype(str).str.strip().replace("", np.nan)
                       .fillna(d["ambiente_auto"]))
            print(f">> provenance from {name}")
            return (env.reindex(genomes).fillna("desconhecido"),
                    d.get("pais", pd.Series(dtype=str)).reindex(genomes).fillna("").astype(str))
    f = os.path.join(base, "udaeobacter", "tabela_qualidade.tsv")
    if os.path.exists(f):
        d = pd.read_csv(f, sep="\t", low_memory=False).set_index("acc")
        print(">> WARNING: falling back to ncbi_isolation_source; run 06_metadata.py")
        s = d.get("ncbi_isolation_source", pd.Series(dtype=str)).reindex(genomes)
        s = s.fillna("").astype(str).str.lower()
        env = pd.Series(np.where(s.str.contains("meadow|grassland"), "pastagem_natural",
                        np.where(s.str.contains("tundra"), "tundra_permafrost",
                        np.where(s.str.contains("forest"), "floresta",
                        np.where(s.str.contains("fetiliz|fertiliz"), "agricola",
                        np.where(s.str.contains("soil"), "solo_outro", "desconhecido"))))),
                        index=genomes)
        c = d.get("ncbi_country", pd.Series(dtype=str)).reindex(genomes)
        c = (c.fillna("").astype(str).str.split(":").str[0].str.strip()
             .replace({"none": "", "nan": ""}))
        return env, c
    return pd.Series("desconhecido", index=genomes), pd.Series("", index=genomes)


def read_biotin(base, genomes):
    f = os.path.join(base, "resultados", "completude_modulos.tsv")
    if not os.path.exists(f):
        return pd.Series(np.nan, index=genomes)
    cm = pd.read_csv(f, sep="\t", index_col=0)
    mods = [m for m in BIOTIN_MODULES if m in cm.index]
    return cm.loc[mods].max().reindex(genomes) if mods else pd.Series(np.nan, index=genomes)


def read_size(base, genomes):
    f = os.path.join(base, "udaeobacter", "tabela_qualidade.tsv")
    if not os.path.exists(f):
        return pd.Series(np.nan, index=genomes)
    d = pd.read_csv(f, sep="\t", low_memory=False).set_index("acc")
    return (d["Genome_Size"].reindex(genomes) / 1e6 if "Genome_Size" in d.columns
            else pd.Series(np.nan, index=genomes))


def colour_map(values, order=None):
    cats = [c for c in (order or []) if c in set(values)]
    for c in pd.Series(values).value_counts().index:
        if c not in cats:
            cats.append(c)
    cats = [c for c in cats if str(c) not in ("", "desconhecido", "nan")]
    m = {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(cats)}
    for c in ("", "desconhecido", "nan"):
        m[c] = EMPTY
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".", help="Pan folder")
    ap.add_argument("--tree", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--rings", default="biotin",
                    help="comma-separated: environment, country, biotin")
    ap.add_argument("--no-size-bars", action="store_true")
    ap.add_argument("--no-scale", action="store_true")
    ap.add_argument("--no-legend", action="store_true")
    ap.add_argument("--support", default="both",
                    choices=["both", "ufboot", "alrt", "none"])
    ap.add_argument("--min-leaves", type=int, default=6,
                    help="smallest clade that gets a support label")
    ap.add_argument("--font", type=float, default=4.0)
    ap.add_argument("--colour", "--cor", dest="colour", default="clade",
                    choices=["clade", "asr"],
                    help="branch colour: by clade, or by the ancestral "
                         "probability that the pathway is present")
    ap.add_argument("--pathway", "--via", dest="pathway", default="Biotin")
    ap.add_argument("--type-tip", default="COPIOSUS",
                    help="substring identifying the type-species tip")
    a = ap.parse_args()

    base = a.base
    tree_path = a.tree or next((p for p in (
        os.path.join(base, "filogenia", "arvore2.treefile"),
        os.path.join(base, "filogenia", "arvore2.tre"),
        os.path.join(base, "arvore2.treefile"),
        os.path.join(base, "arvore2.tre")) if os.path.exists(p)), None)
    if not tree_path:
        raise SystemExit("ERROR: tree not found (filogenia/arvore2.treefile).")
    figdir = os.path.join(base, "Figuras")
    os.makedirs(figdir, exist_ok=True)
    out = a.out or os.path.join(figdir, "fig_arvore_circular")

    t = load_tree(tree_path)
    tips = list(t.leaf_node_iter())
    gen = [n.taxon.label for n in tips]
    n = len(gen)
    print(f">> tree: {tree_path} ({n} genomes)")

    fcl = os.path.join(base, "clados_ml.tsv")
    if os.path.exists(fcl):
        clade = pd.read_csv(fcl, sep="\t").set_index("genoma").clado.reindex(gen).fillna("")
        print(">> clades: " + ", ".join(f"{k}={v}" for k, v in
                                        clade.value_counts().head(6).items()))
    else:
        print(f">> WARNING: {fcl} not found - every branch will be grey.")
        clade = pd.Series("", index=gen)
    div = set(DIVERGENT) & set(gen)
    clade_c = pd.Series([("type species" if a.type_tip and a.type_tip in g.upper()
                          else "divergent" if g in div else clade[g])
                         for g in gen], index=gen)
    if (clade_c == "type species").any():
        print(">> type species on the tree: "
              + ", ".join(clade_c.index[clade_c == "type species"]))

    want = [r.strip().lower() for r in a.rings.split(",") if r.strip()]
    env = country = None
    if "environment" in want or "country" in want:
        env, country = read_provenance(base, gen)
    biotin = read_biotin(base, gen) if "biotin" in want else None
    size = None if a.no_size_bars else read_size(base, gen)

    # ---- geometry
    GAP = math.radians(8)
    a0 = math.pi / 2 + GAP / 2
    span = 2 * math.pi - GAP
    dth = span / n
    for i, lf in enumerate(tips):
        lf.theta = a0 + span * (i + 0.5) / n
    for nd in t.postorder_node_iter():
        if not nd.is_leaf():
            th = [c.theta for c in nd.child_node_iter()]
            nd.theta = 0.5 * (min(th) + max(th))
    rmax = max(l.r for l in tips)
    SC = 1.0 / rmax
    for nd in t.preorder_node_iter():
        nd.R = nd.r * SC

    leaf_clade = {l.taxon.label: clade_c[l.taxon.label] for l in tips}
    for nd in t.postorder_node_iter():
        if nd.is_leaf():
            nd.cl = leaf_clade[nd.taxon.label]
        else:
            s = {c.cl for c in nd.child_node_iter()}
            nd.cl = s.pop() if len(s) == 1 else None
    col = lambda nd: CLADE_COLOUR.get(nd.cl, OTHER_CLADES)

    # alternative colouring: ancestral probability of the pathway
    Masr = None
    if a.colour == "asr":
        import importlib.util
        aqui = os.path.dirname(os.path.abspath(__file__))
        sp = importlib.util.spec_from_file_location(
            "a14", os.path.join(aqui, "14_asr.py"))
        a14 = importlib.util.module_from_spec(sp); sp.loader.exec_module(a14)
        import sys as _s; _s.path.insert(0, aqui)
        from asr_core import Arvore as _Arv, asr_binaria as _asr
        A = _Arv(t)
        qq = pd.read_csv(os.path.join(base, "udaeobacter", "tabela_qualidade.tsv"),
                         sep="\t", low_memory=False).set_index("acc")
        hq = set(qq.index[qq.HQ]) & set(gen)
        vv = a14.tabela_vias(base, hq)
        bate = [p for p in vv.index if p.lower().startswith(a.pathway.lower())]
        if not bate:
            raise SystemExit(f"ERROR: pathway '{a.pathway}' not found.")
        vmax = vv.loc[bate].max()
        est = {g: (1 if vmax[g] >= a14.LIMIAR else 0) if g in vmax.index else None
               for g in gen}
        rasr = _asr(A, est)
        Masr = rasr["marginal"]
        print(f">> branch colour: P({a.pathway} present); "
              f"{rasr['n1']} presentes, {rasr['n0']} ausentes nos HQ")
        col = lambda nd: CMAP_ASR(float(Masr[A.idx[nd]][1]))

    # ---- canvas
    # Width can only be decided once the number of legend entries is known, and
    # that depends on the rings requested. Deferred until after the ring block;
    # here we only count what can already be counted.
    fig = ax = None

    # provisional count: clade + one title per requested ring + genome size
    n_itens = (len(set(clade_c)) + 1) + 3 + 1
    if "environment" in want and env is not None:
        n_itens += len(set(env.astype(str))) + 1
    if "country" in want and country is not None:
        n_itens += len(set(country.astype(str))) + 1
    n_sec = 1 + len(want) + 1
    COLUNAS = 2 if (n_itens + n_sec * 1.63 + 2) * 0.0295 > 0.97 else 1
    W = 7.4 if a.no_legend else (9.9 if COLUNAS == 1 else 11.6)
    fig = plt.figure(figsize=(W, 7.4))
    ax = fig.add_axes([0.0, 0.0, 7.4 / W, 1.0])

    segs, cols = [], []
    for nd in t.preorder_node_iter():
        if nd.parent_node is not None:
            segs.append([pol(nd.parent_node.R, nd.theta), pol(nd.R, nd.theta)])
            cols.append(col(nd))
        if not nd.is_leaf():
            th = [c.theta for c in nd.child_node_iter()]
            k = max(3, int(abs(max(th) - min(th)) / 0.008))
            segs.append([pol(nd.R, x) for x in np.linspace(min(th), max(th), k)])
            cols.append(col(nd))
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.75,
                                     capstyle="round", joinstyle="round", zorder=2))
    guides = [[pol(l.R, l.theta), pol(1.0, l.theta)] for l in tips if 1.0 - l.R > 0.01]
    ax.add_collection(LineCollection(guides, colors="#E4E4E4", linewidths=0.25,
                                     linestyles=(0, (1, 2.5)), zorder=1))

    xs, ys = [], []
    for nd in t.preorder_node_iter():
        if nd.is_leaf() or nd.parent_node is None:
            continue
        al, uf = support(nd)
        if uf is not None and uf >= 95 and al is not None and al >= 80:
            x, y = pol(nd.R, nd.theta)
            xs.append(x); ys.append(y)
    ax.scatter(xs, ys, s=2.2, c="#1A1A1A", zorder=3, linewidths=0)

    # ---- support labels: largest clades first, no overlaps.
    # the text runs radially and ends at the node, growing inwards, so two
    # labels clash when their radial bands overlap and the arc gap at the
    # inner tip is smaller than the font height.
    n_lab = 0
    if a.support != "none":
        cand = []
        for nd in t.preorder_node_iter():
            if nd.is_leaf() or nd.parent_node is None:
                continue
            k = len(list(nd.leaf_iter()))
            if k < a.min_leaves:
                continue
            al, uf = support(nd)
            if uf is not None:
                cand.append((k, nd, al, uf))
        cand.sort(key=lambda z: -z[0])
        LT, HT = a.font * 0.019, a.font * 0.0055
        placed = []
        for k, nd, al, uf in cand:
            rr = max(nd.R - 0.012, 0.02)
            ri = max(rr - LT, 0.005)
            clash = False
            for pr, pri, pt in placed:
                if rr < pri or ri > pr:
                    continue
                d = abs(((nd.theta - pt + math.pi) % (2 * math.pi)) - math.pi)
                if min(ri, pri) * d < HT * 2.2:
                    clash = True
                    break
            if clash:
                continue
            placed.append((rr, ri, nd.theta))
            txt = (f"{al:g}/{uf:g}" if a.support == "both" else
                   f"{uf:g}" if a.support == "ufboot" else f"{al:g}")
            g = math.degrees(nd.theta) % 360
            flip = 90 < g < 270
            x, y = pol(rr, nd.theta)
            ax.text(x, y, txt, fontsize=a.font, color="#1A1A1A",
                    rotation=(g + 180) if flip else g, rotation_mode="anchor",
                    ha="left" if flip else "right", va="center", zorder=6,
                    path_effects=[pe.withStroke(linewidth=1.1, foreground="white")])
            n_lab += 1

    # ---- rings
    GAPR, H = 0.035, 0.055
    r0 = 1.0 + GAPR
    rings = []
    for name in want:
        if name == "environment" and env is not None:
            m = colour_map(env.values, list(ENV_LABEL))
            keys = [str(env[g]) for g in gen]
            rings.append((name, [m.get(k, EMPTY) for k in keys],
                          [(ENV_LABEL.get(k, k), v) for k, v in m.items()
                           if k in set(keys) and str(k) not in ("", "nan", "desconhecido")]
                          + [("no metadata", EMPTY)]))
        elif name == "country" and country is not None:
            m = colour_map(country.values)
            keys = [str(country[g]) for g in gen]
            rings.append((name, [m.get(k, EMPTY) for k in keys],
                          [(k, v) for k, v in m.items()
                           if k in set(keys) and str(k) not in ("", "nan", "desconhecido")]
                          + [("no metadata", EMPTY)]))
        elif name == "biotin" and biotin is not None:
            cells = [None if pd.isna(biotin.get(g, np.nan)) else
                     ("#1A1A1A" if biotin[g] >= 80 else "#FFFFFF") for g in gen]
            rings.append((name, cells,
                          [("complete (≥ 80%)", "#1A1A1A"),
                           ("incomplete", "#FFFFFF"),
                           ("not in the HQ set", None)]))

    patches, pcols = [], []
    for _, cells, _ in rings:
        for i, c in enumerate(cells):
            if c is None:
                continue
            th = a0 + span * (i + 0.5) / n
            patches.append(Wedge((0, 0), r0 + H, math.degrees(th - dth / 2),
                                 math.degrees(th + dth / 2), width=H))
            pcols.append(c)
        r0 += H + 0.012
    if patches:
        ax.add_collection(PatchCollection(patches, facecolors=pcols,
                                          edgecolors="#B0B0B0", linewidths=0.12, zorder=4))

    lo = hi = None
    if size is not None and size.notna().any():
        HB = 0.16
        lo, hi = np.nanpercentile(size.values.astype(float), [2, 98])
        hi = hi if hi > lo else lo + 1.0
        bars = []
        for i, g in enumerate(gen):
            v = size.get(g, np.nan)
            if pd.isna(v):
                continue
            f = float(np.clip((v - lo) / (hi - lo), 0.03, 1.0))
            th = a0 + span * (i + 0.5) / n
            bars.append(Wedge((0, 0), r0 + HB * f,
                              math.degrees(th - dth / 2 * 0.8),
                              math.degrees(th + dth / 2 * 0.8), width=HB * f))
        ax.add_collection(PatchCollection(bars, facecolors=BAR_COLOUR,
                                          linewidths=0, zorder=4))
        r0 += HB

    if not a.no_scale:
        L = 0.05 * SC
        thg = math.pi / 2
        x1, y1 = pol(0.62, thg)
        x2, y2 = pol(0.62 + L, thg)
        ax.plot([x1, x2], [y1, y2], color="#1A1A1A", lw=1.1, zorder=5)
        for xx, yy in ((x1, y1), (x2, y2)):
            d = 0.012
            ax.plot([xx - d * math.sin(thg), xx + d * math.sin(thg)],
                    [yy + d * math.cos(thg), yy - d * math.cos(thg)],
                    color="#1A1A1A", lw=1.1, zorder=5)
        ax.text(x2 + 0.035, (y1 + y2) / 2, "0.05", fontsize=a.font + 2.5,
                color="#1A1A1A", ha="left", va="center", zorder=5)

    lim = r0 + 0.05
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_aspect("equal"); ax.axis("off")

    # ---- legend panel
    key = []
    if a.colour == "clade":
        key.append(("Clade", "line",
                    [(k, v) for k, v in CLADE_COLOUR.items() if k in set(clade_c)]
                    + [("other clades", OTHER_CLADES)]))
    for name, _, items in rings:
        key.append((RING_TITLE.get(name, name.capitalize()), "square", items))
    if lo is not None:
        key.append((f"Genome size ({lo:.1f}-{hi:.1f} Mb)", "bar",
                    [("bar length proportional to size", BAR_COLOUR)]))

    if not a.no_legend:
        notas = ["Node dots: SH-aLRT >= 80 and UFBoot >= 95"]
        if a.support != "none":
            notas.append(f"Numbers: SH-aLRT/UFBoot (clades >= {a.min_leaves} genomes)")

        def custo(secoes):
            """height, in units of dy, that these sections occupy."""
            return sum(1.18 + len(it) + 0.45 for _, _, it in secoes)

        if COLUNAS == 2:
            # Split the sections between two columns at the cut that minimises
            # the height difference. Stopping at the first point past halfway
            # leaves one column nearly empty when the last section before the
            # secao antes do corte e grande.
            melhor, corte = None, 1
            for i in range(1, len(key)):
                d = abs(custo(key[:i]) - custo(key[i:]))
                if melhor is None or d < melhor:
                    melhor, corte = d, i
            blocos = [key[:corte], key[corte:]]
        else:
            blocos = [key]
        blocos[-1] = list(blocos[-1])

        alto = max(custo(b) for b in blocos) + len(notas) * 1.1 + 0.4
        dy = min(0.0295, 0.955 / max(alto, 1e-9))
        fs = min(a.font + 3.0, max(4.6, (a.font + 3.0) * dy / 0.0295 + 1.6))

        larg_col = (1 - 7.4 / W - 0.03) / len(blocos)
        eixos = []
        for ci in range(len(blocos)):
            lg = fig.add_axes([7.4 / W + 0.015 + ci * larg_col, 0.02,
                               larg_col - 0.012, 0.96])
            lg.set_xlim(0, 1); lg.set_ylim(0, 1); lg.axis("off")
            eixos.append(lg)
        lg = eixos[0]

        y, fundo = 0.97, []
        for ci, bloco in enumerate(blocos):
            lg = eixos[ci]
            y = 0.97
            for title, shape, items in bloco:
                lg.text(0, y, title, fontsize=fs + 0.6, fontweight="bold",
                        color="#1A1A1A", va="top", ha="left")
                y -= dy * 1.18
                for lab, c in items:
                    yc = y - dy * 0.32
                    if shape == "line":
                        lg.plot([0.02, 0.105], [yc, yc], color=c, lw=1.6,
                                solid_capstyle="round")
                    else:
                        h = dy * (0.52 if shape == "square" else 0.34)
                        lg.add_patch(Rectangle((0.02, yc - h / 2), 0.085, h,
                                               facecolor=(c or "none"),
                                               edgecolor="#9A9A9A" if c else "none",
                                               linewidth=0.5, clip_on=False))
                    lg.text(0.135, yc, lab, fontsize=fs, color="#1A1A1A",
                            va="center", ha="left")
                    y -= dy
                y -= dy * 0.45
            fundo.append(y)
        if a.colour == "asr":
            cb = fig.add_axes([7.4 / W + 0.025, 0.055, (1 - 7.4 / W) * 0.52, 0.013])
            cb.imshow(np.linspace(0, 1, 256).reshape(1, -1), aspect="auto",
                      cmap=CMAP_ASR, extent=[0, 1, 0, 1])
            cb.set_yticks([]); cb.set_xticks([0, 0.5, 1])
            cb.set_xticklabels(["0", "0.5", "1"], fontsize=fs - 1)
            cb.set_title(f"Branch colour: P({a.pathway.lower()} present)",
                         fontsize=fs, pad=4, loc="left")
            for sp in cb.spines.values():
                sp.set_linewidth(0.5)
        # The notes are too wide for one column; they go at the foot of the whole
        # panel, in figure coordinates, below the lower of the two columns.
        yf = 0.02 + min(fundo) * 0.96
        for nota in notas:
            fig.text(7.4 / W + 0.015, yf, nota.replace(">=", "\u2265"),
                     fontsize=fs - 0.3, color="#4D4D4D", va="top", ha="left")
            yf -= dy * 1.1 * 0.96
        if yf < 0:
            print(f">> WARNING: the legend still runs off the page (final y {yf:.3f}). "
                  "Reduce --font or use fewer rings.")

    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=600, facecolor="white", transparent=False)
    plt.close(fig)

    rows = [(sec, lab, c) for sec, _, items in key for lab, c in items]
    fk = os.path.join(figdir, "legenda_fig_circular.tsv")
    pd.DataFrame(rows, columns=["section", "category", "colour"]).to_csv(
        fk, sep="\t", index=False)

    print(f">> {out}.png / .pdf  ({n_lab} labelled nodes)")
    print(f">> {fk}")
    if env is not None:
        print("\nEnvironment:\n" + env.value_counts().to_string())
        print("\nEnvironment x clade:\n" + pd.crosstab(clade_c, env).to_string())


if __name__ == "__main__":
    main()
