#!/usr/bin/env python3
"""30_fig_carbon.py - Figura: aquisicao e captacao de carbono.

Tres paineis:
  a) copias por genoma: o modulo TonB-ExbBD e os receptores sao as unicas
     familias multicopia; todo o resto dos paineis e copia unica.
  b) prevalencia por classe funcional, com os zero-hit mostrados em zero,
     para que o bloco de ausencias seja visualmente obvio.
  c) localizacao por peptideo sinal, com os dois controles.

Especificacao Elsevier: 190 mm (duas colunas), PDF vetorial + PNG 600 dpi.
Sem texto sobreposto na area de dados.

Uso:
  python 30_fig_carbon.py
  python 30_fig_carbon.py --pan ~/Pan --saida ~/Pan/Figuras
"""
import argparse, csv, os, sys

PAL = {"captacao": "#0072B2", "mureina": "#009E73", "glucano": "#E69F00",
       "divisao": "#999999", "ausente": "#D55E00", "outro": "#56B4E9"}

# KO -> (short axis label, class)
ROT = {
    "K03832": ("TonB", "captacao"),
    "K03561": ("ExbB", "captacao"),
    "K03559": ("ExbD", "captacao"),
    "K02014": ("TonB-dependent receptor", "captacao"),
    "K01448": ("MurNAc-L-Ala amidase", "mureina"),
    "K01447": ("Muramoyl amidase (variant)", "mureina"),
    "K01207": ("NagZ", "mureina"),
    "K01443": ("NagA", "mureina"),
    "K07106": ("MurQ", "mureina"),
    "K00820": ("GlmS", "mureina"),
    "K03431": ("GlmM", "mureina"),
    "K00688": ("Glycogen phosphorylase", "glucano"),
    "K01176": ("alpha-Amylase", "glucano"),
    "K01051": ("Pectinesterase", "outro"),
    "K01061": ("Halo-aromatic hydrolase", "outro"),
    "K03305": ("Oligopeptide transporter", "outro"),
    "K15580": ("OppA", "outro"),
    "K03587": ("FtsI/PBP3", "divisao"),
    "K03588": ("FtsW", "divisao"),
    "K02563": ("MurG", "divisao"),
    "K01929": ("MurF", "divisao"),
    "K01928": ("MurE", "divisao"),
    "K05366": ("PBP1a", "divisao"),
    "K03569": ("MreB", "divisao"),
    "K03531": ("FtsZ", "divisao"),
    "K08309": ("MltB", "divisao"),
}

# classes do painel b, na ordem de exibicao
GRUPOS = [
    ("TonB-dependent uptake", ["K03832", "K03561", "K03559", "K02014"]),
    ("Murein / amino sugar", ["K01448", "K07106", "K01443", "K01207", "K00820", "K03431"]),
    ("alpha-Glucan (internal)", ["K00688", "K01176"]),
    ("Plant cell wall", ["K01179", "K01181", "K01198", "K01209", "K01728", "K01051"]),
    ("Aromatic ring cleavage", ["K00448", "K00449", "K03381", "K00540"]),
    ("Lytic transglycosylase", ["K08309", "K08307", "K08306", "K01194"]),
]
ROT_EXTRA = {
    "K01179": "Endoglucanase", "K01181": "Endo-1,4-beta-xylanase",
    "K01198": "Xylan 1,4-beta-xylosidase", "K01209": "alpha-L-Arabinofuranosidase",
    "K01728": "Pectate lyase", "K00448": "Protocatechuate 3,4-dioxygenase A",
    "K00449": "Protocatechuate 3,4-dioxygenase B", "K03381": "Catechol 1,2-dioxygenase",
    "K00540": "Aromatic oxidoreductase", "K08307": "MltA", "K08306": "MltC",
    "K01194": "Slt (soluble)",
}


def abrir(c):
    with open(c, "rb") as fh:
        if fh.read(2) == b"\x1f\x8b":
            import gzip
            return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def ler_resumo(caminho):
    """KO -> dict with prev, cp_med, cp_min, cp_max."""
    d = {}
    if not os.path.exists(caminho):
        return d
    with abrir(caminho) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for linha in r:
            try:
                d[linha["KO"]] = {
                    "prev": float(linha["prev"]),
                    "med": float(linha.get("cp_med", 1) or 1),
                    "min": float(linha.get("cp_min", 1) or 1),
                    "max": float(linha.get("cp_max", 1) or 1),
                }
            except (ValueError, KeyError):
                continue
    return d


def ler_classes_hits(caminho):
    """KO -> 'acima' | 'abaixo'. Absent from the dict = no hit."""
    if not os.path.exists(caminho):
        return {}
    est = {}
    with abrir(caminho) as fh:
        for linha in fh:
            if not linha.strip():
                continue
            c = linha.rstrip("\n").split("\t")
            if len(c) < 6:
                c = linha.split()
                if len(c) < 5:
                    continue
                if c[0] not in ("*", "#"):
                    c = [""] + c
            if c[0].startswith("#") or (len(c) > 1 and c[1] == "gene name"):
                continue
            ko = c[2].strip()
            if not ko.startswith("K"):
                continue
            if c[0].strip() == "*":
                est[ko] = "acima"
            else:
                try:
                    if float(c[5]) <= 1e-10:
                        est.setdefault(ko, "abaixo")
                except (ValueError, IndexError):
                    pass
    return est


def ler_sinal(caminho):
    d = {}
    if not os.path.exists(caminho):
        return d
    with abrir(caminho) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for linha in r:
            try:
                d[linha["KO"]] = (int(linha["familias"]), int(linha["com_sinal"]))
            except (ValueError, KeyError):
                continue
    return d


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--data", "--dados", dest="dados", help="folder with carbono.tsv etc (test mode)")
    p.add_argument("--output", "--saida", dest="saida")
    a = p.parse_args()
    saida = a.saida or os.path.join(a.pan, "Figuras")
    os.makedirs(saida, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    if a.dados:
        res = {}
        for nome in ("carbono", "mureina", "divisao"):
            res[nome] = ler_resumo(os.path.join(a.dados, f"{nome}.tsv"))
        sinal = ler_sinal(os.path.join(a.dados, "sinal.tsv"))
        est = {}
        for nome in ("carbono", "mureina", "divisao"):
            for ko in res[nome]:
                est[ko] = "acima"
    else:
        res, est = {}, {}
        for nome in ("carbono", "mureina", "divisao"):
            res[nome] = ler_resumo(os.path.join(a.pan, "paineis", nome, "resumo.tsv"))
            est.update(ler_classes_hits(
                os.path.join(a.pan, "paineis", nome, "hits_detalhe.txt")))
        sinal = ler_sinal(os.path.join(a.pan, "paineis", "sinal", "resumo_sinal.tsv"))

    todos = {}
    for nome in ("carbono", "mureina", "divisao"):
        for ko, v in res[nome].items():
            if ko not in todos or v["prev"] > todos[ko]["prev"]:
                todos[ko] = v
    if not todos:
        sys.exit(f"ERROR: panel resumo.tsv not found in {a.pan}/paineis/. "
                 "Run 22_panel.sh and 23_summarise_panel.py first.")

    plt.rcParams.update({"font.size": 6.4, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "font.family": "sans-serif", "pdf.fonttype": 42})
    LARG = 7.48                                  # 190 mm
    fig = plt.figure(figsize=(LARG, 8.9))        # ~226 mm, pagina inteira
    gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 1.45, 0.58],
                          hspace=0.30,
                          left=0.255, right=0.985, top=0.982, bottom=0.055)

    # ---------------------------------------------------------- a) copies
    ax = fig.add_subplot(gs[0])
    # below 0.5 prevalence, "1 copy" concerns 1 or 2 genomes and would read
    # as a single-copy gene of the genus; it stays out
    itens = [(ko, v) for ko, v in todos.items()
             if ko in ROT and v["prev"] >= 0.5]
    itens.sort(key=lambda x: (x[1]["med"], x[1]["max"]))
    y = range(len(itens))
    for i, (ko, v) in zip(y, itens):
        cor = PAL[ROT[ko][1]]
        ax.plot([v["min"], v["max"]], [i, i], color=cor, lw=1.1,
                solid_capstyle="round", zorder=2)
        ax.plot([v["med"]], [i], "o", color=cor, ms=4.2, mew=0, zorder=3)
    ax.set_yticks(list(y))
    ax.set_yticklabels([ROT[ko][0] for ko, _ in itens])
    ax.set_xlabel("Gene families per genome (median, range)")
    ax.set_xlim(0, max(v["max"] for _, v in itens) + 0.7)
    ax.axvline(1, color="#BBBBBB", lw=0.6, ls=(0, (3, 3)), zorder=1)
    ax.grid(axis="x", color="#EEEEEE", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    ax.legend(handles=[Patch(fc=PAL[k], ec="none", label=v) for k, v in
                       (("captacao", "TonB-dependent uptake"),
                        ("mureina", "Murein / amino sugar"),
                        ("glucano", "alpha-Glucan"),
                        ("divisao", "Division / wall synthesis"),
                        ("outro", "Other"))],
              loc="lower right", frameon=False, handlelength=1.0,
              handleheight=0.9, borderpad=0.2, labelspacing=0.25, fontsize=6.0,
              ncol=2, columnspacing=1.0)

    # --------------------------------------------- b) prevalencia e ausencias
    ax = fig.add_subplot(gs[1])
    rot, val, cor, sep = [], [], [], []
    for titulo, kos in GRUPOS:
        if rot:
            sep.append(len(rot))
        for ko in kos:
            v = todos.get(ko)
            pv = v["prev"] if v else 0.0
            rot.append(ROT.get(ko, (ROT_EXTRA.get(ko, ko),))[0]
                       if ko in ROT else ROT_EXTRA.get(ko, ko))
            val.append(pv)
            if pv > 0:
                cor.append(PAL[ROT[ko][1]] if ko in ROT else PAL["outro"])
            else:
                cor.append(PAL["ausente"] if ko not in est else "#CCCCCC")
    yy = range(len(rot))
    # A zero-valued bar draws nothing, and the absence - which is the finding -
    # would become white space. A short stub at the axis makes the absence
    # explicit and separates no hit from a hit below threshold.
    TOCO = 0.011
    ax.barh(list(yy), [v if v > 0 else TOCO for v in val],
            color=cor, height=0.66, lw=0)
    lim = [0] + sep + [len(rot)]
    for k in range(0, len(lim) - 1, 2):
        ax.axhspan(lim[k] - 0.5, lim[k + 1] - 0.5, color="#F6F6F6", zorder=0)
    ax.set_yticks(list(yy)); ax.set_yticklabels(rot)
    ax.set_xlim(0, 1.0); ax.set_xlabel("Prevalence (48 genomes)")
    ax.invert_yaxis()
    ax.grid(axis="x", color="#EEEEEE", lw=0.5)
    ax.set_axisbelow(True)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    ax.legend(handles=[Patch(fc=PAL["ausente"], ec="none", label="No hit at all"),
                       Patch(fc="#CCCCCC", ec="none", label="Below threshold only")],
              loc="lower right", frameon=False, handlelength=1.0,
              borderpad=0.2, labelspacing=0.3, fontsize=6.3)

    # ------------------------------------------------- c) peptideo sinal
    ax = fig.add_subplot(gs[2])
    ordem = ["K02014", "K00688", "K01448", "K01051", "K01176", "K01061", "K01207"]
    ordem = [k for k in ordem if k in sinal]
    rot2 = [ROT.get(k, (k,))[0] for k in ordem]
    com = [sinal[k][1] for k in ordem]
    sem = [sinal[k][0] - sinal[k][1] for k in ordem]
    yy = range(len(ordem))
    ax.barh(list(yy), com, color=PAL["captacao"], height=0.66, lw=0)
    ax.barh(list(yy), sem, left=com, color="#CCCCCC", height=0.66, lw=0)
    ax.set_yticks(list(yy)); ax.set_yticklabels(rot2)
    ax.set_xlabel("Gene families")
    ax.invert_yaxis()
    ax.grid(axis="x", color="#EEEEEE", lw=0.5)
    ax.set_axisbelow(True)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    ax.legend(handles=[Patch(fc=PAL["captacao"], ec="none", label="Signal peptide"),
                       Patch(fc="#CCCCCC", ec="none", label="Cytoplasmic")],
              loc="lower right", frameon=False, handlelength=1.0,
              borderpad=0.2, labelspacing=0.3, fontsize=6.3)

    for eixo, letra in zip(fig.axes, "abc"):
        eixo.text(-0.012, 1.0, f"{letra})", transform=eixo.transAxes,
                  ha="right", va="bottom", fontsize=8.5, fontweight="bold")

    base = os.path.join(saida, "fig4_carbon")
    fig.savefig(base + ".pdf")
    fig.savefig(base + ".png", dpi=600)
    print(f">> {base}.pdf\n>> {base}.png")
    print(f">> {len(itens)} KOs in panel a, {len(rot)} in b, {len(ordem)} in c")


if __name__ == "__main__":
    main()
