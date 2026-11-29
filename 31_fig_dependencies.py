#!/usr/bin/env python3
"""31_fig_dependencies.py - Figure: biosynthetic dependencies.

  a) KEGG module completeness per genome, ordered by clade
  b) synthesis against uptake, nutrient by nutrient
  c) superoxide against peroxide

Panels b and c read a curated TSV (dependencies.tsv), because those numbers
came from separate analyses and have no single source file. The same TSV
is also shipped as a supplementary table.

Usage: python 31_fig_dependencies.py [--pan ~/Pan] [--data DIR] [--output DIR]
"""
import argparse, csv, os, sys

PAL = {"sintese": "#D55E00", "captacao": "#0072B2", "presente": "#009E73",
       "C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00", "outro": "#999999"}


def abrir(c):
    with open(c, "rb") as fh:
        if fh.read(2) == b"\x1f\x8b":
            import gzip
            return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def achar_todos(raiz, nomes):
    """every match, so each can be tried in turn until one works."""
    import fnmatch
    saida = []
    for dirpath, dirnames, arqs in os.walk(os.path.expanduser(raiz)):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for n in arqs:
            if any(fnmatch.fnmatch(n, p) for p in nomes):
                saida.append(os.path.join(dirpath, n))
    return saida


def achar(raiz, nomes):
    import fnmatch
    for dirpath, dirnames, arqs in os.walk(os.path.expanduser(raiz)):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for n in arqs:
            if any(fnmatch.fnmatch(n, p) for p in nomes):
                return os.path.join(dirpath, n)
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--data", "--dados", dest="dados")
    p.add_argument("--output", "--saida", dest="saida")
    p.add_argument("--n-modules", "--n-modulos", dest="n_modulos", type=int, default=16)
    a = p.parse_args()
    saida = a.saida or os.path.join(a.pan, "Figuras")
    os.makedirs(saida, exist_ok=True)
    base_dados = a.dados or a.pan

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.patches import Patch
    from matplotlib.colors import LinearSegmentedColormap

    # ------------------------------------------------ dados do painel a
    fmod = achar(a.pan, ["completude_modulos.tsv"])
    fcl = achar(a.pan, ["clados_ml.tsv"]) or achar(a.pan, ["clados.tsv"])
    cand_nomes = achar_todos(a.pan, ["auxotrofias.tsv", "kegg_pathways.tsv",
                                     "modulos_nomes.tsv", "auxotrofias_*.tsv"])
    if not fmod:
        sys.exit("ERROR: completude_modulos.tsv not found")

    with abrir(fmod) as fh:
        r = list(csv.reader(fh, delimiter="\t"))
    genomas = r[0][1:]
    comp = {linha[0]: [float(x) if x not in ("", "NA") else float("nan")
                       for x in linha[1:]] for linha in r[1:] if len(linha) > 1}

    # Some candidates (auxotrofias_curadas.tsv) are indexed by pathway name and
    # not by module; only one that returns M0xxxx accessions will do.
    nome_mod, faux = {}, None
    for cand in cand_nomes:
        tenta = {}
        try:
            with abrir(cand) as fh:
                for linha in csv.DictReader(fh, delimiter="\t"):
                    ch = (linha.get("module") or linha.get("modulo")
                          or linha.get("accession") or "").strip()
                    nm = (linha.get("nome") or linha.get("name")
                          or linha.get("descricao") or "").strip()
                    if ch.startswith("M") and nm:
                        tenta[ch] = nm
        except Exception:
            continue
        if len(tenta) > len(nome_mod):
            nome_mod, faux = tenta, cand
    if nome_mod:
        print(f">> module names: {faux} ({len(nome_mod)} modules)")
    if not nome_mod:
        # Without a name source the panel comes out labelled by bare accession and
        # with central metabolism modules, which is not the subject of the figure.
        # Better to stop than to deliver a figure that looks finished and is not.
        sys.exit(
            "ERROR: no file with KEGG module names found.\n"
            "       Looked for auxotrofias.tsv, auxotrofias_curadas.tsv and\n"
            f"       kegg_pathways.tsv sob {a.pan}.\n"
            "       Without it panel a is labelled by accession (M00091...) and\n"
            "       seleciona metabolismo central em vez de biossintese.\n"
            "       Pass the right path or generate the auxotrophy file.")

    clados = {}
    if fcl:
        with abrir(fcl) as fh:
            next(fh)
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 2:
                    clados[c[0].strip()] = c[1].strip()

    # most informative modules: those that vary most between genomes
    def desvio(v):
        vv = [x for x in v if x == x]
        if len(vv) < 2:
            return -1
        m = sum(vv) / len(vv)
        return (sum((x - m) ** 2 for x in vv) / len(vv)) ** 0.5

    # Candidates: only the modules in the curated auxotrophy list. Ranking by
    # variance over all 234 modules would bring in glycolysis and the like,
    # which is not the subject of this figure.
    cands = [m for m in comp if m in nome_mod]
    if len(cands) < a.n_modulos:
        sys.exit(f"ERROR: only {len(cands)} modules have a name; at least "
                 f"{a.n_modulos}. Confira {faux}.")
    sel = sorted(cands, key=lambda m: -desvio(comp[m]))[:a.n_modulos]
    sel.sort(key=lambda m: -sum(x for x in comp[m] if x == x) / len(comp[m]))

    ordem = sorted(range(len(genomas)),
                   key=lambda i: (clados.get(genomas[i], "Z9"), genomas[i]))
    M = np.array([[comp[m][i] for i in ordem] for m in sel])

    plt.rcParams.update({"font.size": 6.4, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "font.family": "sans-serif", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(7.48, 7.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.5, 0.85, 0.75], hspace=0.40,
                          left=0.30, right=0.90, top=0.965, bottom=0.065)

    # ------------------------------------------------------- a) heatmap
    ax = fig.add_subplot(gs[0])
    cmap = LinearSegmentedColormap.from_list(
        "comp", ["#FFFFFF", "#CFE4F2", "#6BAED6", "#0072B2", "#08306B"])
    im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=100,
                   interpolation="nearest")
    ax.set_yticks(range(len(sel)))
    curto = [nome_mod.get(m, m).split(",")[0].strip()[:40] for m in sel]
    vistos = {}
    for i, c in enumerate(curto):
        vistos.setdefault(c, []).append(i)
    for c, idx in vistos.items():
        if len(idx) > 1 or c.startswith("M0"):      # nome repetido ou sem nome
            for i in idx:
                curto[i] = f"{c} ({sel[i]})" if not c.startswith("M0") else sel[i]
    ax.set_yticklabels(curto)
    ax.set_xticks([])
    ax.set_xlabel("Genomes, ordered by clade")
    # clade band beneath the heatmap, with no text overlaid
    lim = ax.get_ylim()
    alt = (lim[0] - lim[1]) * 0.030
    for i, idx in enumerate(ordem):
        c = clados.get(genomas[idx], "outro")
        ax.add_patch(plt.Rectangle((i - 0.5, lim[0]), 1, alt,
                                   color=PAL.get(c, PAL["outro"]),
                                   clip_on=False, lw=0))
    ax.set_ylim(lim[0] + alt, lim[1])
    cb = fig.colorbar(im, ax=ax, fraction=0.022, pad=0.012)
    cb.set_label("Module completeness (%)", fontsize=6.2)
    cb.ax.tick_params(labelsize=5.8, width=0.5)
    cb.outline.set_linewidth(0.5)
    clades_vistos = [c for c in ("C1", "C2", "C3") if c in clados.values()]
    ax.legend(handles=[Patch(fc=PAL[c], ec="none", label=c) for c in clades_vistos]
              + [Patch(fc=PAL["outro"], ec="none", label="other clades")],
              loc="upper left", bbox_to_anchor=(1.035, 0.03), frameon=False,
              handlelength=1.0, fontsize=6.0, labelspacing=0.3)

    # ---------------------------------------- b and c: curated TSV
    fdep = None
    for nome in ("dependencies.tsv", "dependencias.tsv"):
        cand = (os.path.join(base_dados, nome) if a.dados
                else achar(a.pan, [nome]))
        if cand and os.path.exists(cand):
            fdep = cand
            break
    if not fdep or not os.path.exists(fdep):
        sys.exit("ERROR: dependencies.tsv not found (panels b and c). "
                 "It ships with this script; put it in ~/Pan.")
    linhas = list(csv.DictReader(abrir(fdep), delimiter="\t"))

    # ------------------------------------------- b) sintese x captacao
    ax = fig.add_subplot(gs[1])
    b = [x for x in linhas if x["painel"] == "b"]
    grupos, rot, val, cor, sep = [], [], [], [], []
    for x in b:
        if x["grupo"] not in grupos:
            if grupos:
                sep.append(len(rot))
            grupos.append(x["grupo"])
        rot.append(f'{x["grupo"]}: {x["rotulo"]}')
        val.append(float(x["prevalencia"]))
        cor.append(PAL[x["papel"]])
    yy = range(len(rot))
    ax.barh(list(yy), [v if v > 0 else 0.011 for v in val], color=cor,
            height=0.66, lw=0)
    lim2 = [0] + sep + [len(rot)]
    for k in range(0, len(lim2) - 1, 2):
        ax.axhspan(lim2[k] - 0.5, lim2[k + 1] - 0.5, color="#F6F6F6", zorder=0)
    ax.set_yticks(list(yy)); ax.set_yticklabels(rot)
    ax.set_xlim(0, 1.0); ax.set_xlabel("Prevalence (48 genomes)")
    ax.invert_yaxis(); ax.set_axisbelow(True)
    ax.grid(axis="x", color="#EEEEEE", lw=0.5)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    ax.legend(handles=[Patch(fc=PAL["sintese"], ec="none", label="Biosynthesis"),
                       Patch(fc=PAL["captacao"], ec="none", label="Uptake / salvage")],
              loc="lower right", frameon=False, handlelength=1.0,
              fontsize=6.2, labelspacing=0.3)

    # ------------------------------------------------- c) oxidativo
    ax = fig.add_subplot(gs[2])
    c_ = [x for x in linhas if x["painel"] == "c"]
    rot, val, cor, sep = [], [], [], []
    grupos = []
    for x in c_:
        if x["grupo"] not in grupos:
            if grupos:
                sep.append(len(rot))
            grupos.append(x["grupo"])
        rot.append(x["rotulo"]); val.append(float(x["prevalencia"]))
        cor.append(PAL["presente"] if x["grupo"] == "Superoxide" else "#CC79A7")
    yy = range(len(rot))
    ax.barh(list(yy), [v if v > 0 else 0.011 for v in val], color=cor,
            height=0.66, lw=0)
    lim3 = [0] + sep + [len(rot)]
    for k in range(0, len(lim3) - 1, 2):
        ax.axhspan(lim3[k] - 0.5, lim3[k + 1] - 0.5, color="#F6F6F6", zorder=0)
    ax.set_yticks(list(yy)); ax.set_yticklabels(rot)
    ax.set_xlim(0, 1.0); ax.set_xlabel("Prevalence (48 genomes)")
    ax.invert_yaxis(); ax.set_axisbelow(True)
    ax.grid(axis="x", color="#EEEEEE", lw=0.5)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    ax.legend(handles=[Patch(fc=PAL["presente"], ec="none", label="Superoxide"),
                       Patch(fc="#CC79A7", ec="none", label="Peroxide")],
              loc="lower right", frameon=False, handlelength=1.0,
              fontsize=6.2, labelspacing=0.3)

    for eixo, letra in zip(fig.axes[:1] + fig.axes[2:], "abc"):
        eixo.text(-0.012, 1.0, f"{letra})", transform=eixo.transAxes,
                  ha="right", va="bottom", fontsize=8.5, fontweight="bold")

    alvo = os.path.join(saida, "fig5_dependencies")
    fig.savefig(alvo + ".pdf"); fig.savefig(alvo + ".png", dpi=600)
    print(f">> {alvo}.pdf\n>> {alvo}.png")
    print(f">> panel a: {len(sel)} modules x {len(genomas)} genomes")


if __name__ == "__main__":
    main()
