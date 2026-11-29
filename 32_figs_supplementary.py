#!/usr/bin/env python3
"""32_figs_supplementary.py - supplementary figures, all in one go.

Cada figura le seu arquivo de origem e e pulada com aviso se ele nao existir,
para a corrida nunca morrer no meio. Especificacao Elsevier: 190 mm, PDF
vetorial e PNG 600 dpi, sem texto sobreposto na area de dados.

  S1  qualidade CheckM2: completude x contaminacao, limiares MQ e HQ
  S2  confundidor: tamanho de genoma x completude, e tamanho por clado
  S3  abertura do pangenoma entre conjuntos e limiares de agrupamento
  S4  efeito do filtro de qualidade sobre nucleo e singletons
  S5  fracao acessoria x tamanho de genoma por clado
  S6  reconstrucao ancestral: todas as vias em todos os nos
  S7  resistoma: estrutura por clado

Uso: python 32_figs_supplementary.py [--pan ~/Pan] [--saida PASTA]
"""
import argparse, csv, fnmatch, os

PAL = {"C1": "#0072B2", "C2": "#009E73", "C3": "#D55E00", "C4": "#CC79A7",
       "outro": "#999999", "hq": "#0072B2", "mq": "#56B4E9", "fora": "#CCCCCC"}


def abrir(c):
    with open(c, "rb") as fh:
        if fh.read(2) == b"\x1f\x8b":
            import gzip
            return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def achar(raiz, nomes):
    for dirpath, dirnames, arqs in os.walk(os.path.expanduser(raiz)):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for n in arqs:
            if any(fnmatch.fnmatch(n, p) for p in nomes):
                return os.path.join(dirpath, n)
    return None


def tsv(caminho):
    with abrir(caminho) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")),
                                   delimiter="\t"))


def num(x, pad=float("nan")):
    try:
        return float(str(x).replace(",", "."))
    except (TypeError, ValueError):
        return pad


def salvar(fig, saida, nome):
    alvo = os.path.join(saida, nome)
    fig.savefig(alvo + ".pdf"); fig.savefig(alvo + ".png", dpi=600)
    print(f"   {nome}.pdf / .png")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--output", "--saida", dest="saida")
    a = p.parse_args()
    saida = a.saida or os.path.join(a.pan, "Figuras")
    os.makedirs(saida, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.patches import Patch
    from matplotlib.colors import LinearSegmentedColormap

    plt.rcParams.update({"font.size": 6.6, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "font.family": "sans-serif", "pdf.fonttype": 42})
    L = 7.48
    feitas, puladas = 0, []

    clados = {}
    fcl = achar(a.pan, ["clados_ml.tsv"]) or achar(a.pan, ["clados.tsv"])
    if fcl:
        with abrir(fcl) as fh:
            next(fh)
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 2:
                    clados[c[0].strip()] = c[1].strip()

    def cor_clado(g):
        return PAL.get(clados.get(g, "outro"), PAL["outro"])

    def leg_clados(ax, loc="lower right"):
        vistos = [c for c in ("C1", "C2", "C3") if c in clados.values()]
        ax.legend(handles=[Patch(fc=PAL[c], ec="none", label=c) for c in vistos]
                  + [Patch(fc=PAL["outro"], ec="none", label="other")],
                  loc=loc, frameon=False, handlelength=1.0, fontsize=6.0,
                  labelspacing=0.3)

    def limpa(ax):
        for lado in ("top", "right"):
            ax.spines[lado].set_visible(False)
        ax.grid(color="#EEEEEE", lw=0.5); ax.set_axisbelow(True)

    # ---------------------------------------------------------------- S1
    f = achar(a.pan, ["tabela_qualidade.tsv"])
    if f:
        d = tsv(f)
        fig, ax = plt.subplots(figsize=(L * 0.55, 2.9))
        comp = [num(x.get("comp")) for x in d]
        cont = [num(x.get("cont")) for x in d]
        hq = [str(x.get("HQ", "")).strip().lower() == "true" for x in d]
        mq = [str(x.get("MQ70", "")).strip().lower() == "true" for x in d]
        cor = [PAL["hq"] if h else (PAL["mq"] if m else PAL["fora"])
               for h, m in zip(hq, mq)]
        ax.scatter(comp, cont, c=cor, s=9, lw=0, alpha=0.85)
        ax.axvline(90, color="#888888", lw=0.7, ls=(0, (3, 3)))
        ax.axvline(70, color="#BBBBBB", lw=0.7, ls=(0, (3, 3)))
        ax.axhline(5, color="#888888", lw=0.7, ls=(0, (3, 3)))
        ax.set_xlabel("CheckM2 completeness (%)")
        ax.set_ylabel("CheckM2 contamination (%)")
        limpa(ax)
        ax.legend(handles=[Patch(fc=PAL["hq"], ec="none", label="High quality"),
                           Patch(fc=PAL["mq"], ec="none", label="Medium quality"),
                           Patch(fc=PAL["fora"], ec="none", label="Excluded")],
                  loc="upper right", frameon=False, handlelength=1.0, fontsize=6.0)
        fig.tight_layout(); salvar(fig, saida, "figS1_quality"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S1 (tabela_qualidade.tsv)")

    # ---------------------------------------------------------------- S2
    if f:
        d = [x for x in tsv(f) if str(x.get("HQ", "")).strip().lower() == "true"]
        if d:
            fig, axs = plt.subplots(1, 2, figsize=(L, 2.9))
            tam = [num(x.get("Genome_Size")) / 1e6 for x in d]
            comp = [num(x.get("comp")) for x in d]
            acc = [x.get("acc") or x.get("accession") for x in d]
            axs[0].scatter(comp, tam, c=[cor_clado(g) for g in acc], s=11, lw=0)
            axs[0].set_xlabel("CheckM2 completeness (%)")
            axs[0].set_ylabel("Genome size (Mb)")
            limpa(axs[0]); leg_clados(axs[0], "lower right")
            grupos = sorted({clados.get(g, "other") for g in acc})
            dados = [[t for t, g in zip(tam, acc) if clados.get(g, "other") == k]
                     for k in grupos]
            # 'labels' was removed from boxplot in matplotlib 3.9; setting the
            # tick labels on the axis works in both versions
            bp = axs[1].boxplot(dados, widths=0.55, patch_artist=True,
                                showfliers=False)
            axs[1].set_xticks(range(1, len(grupos) + 1))
            axs[1].set_xticklabels(grupos)
            for caixa, k in zip(bp["boxes"], grupos):
                caixa.set(facecolor=PAL.get(k, PAL["outro"]), lw=0.6, ec="#444444")
            for el in ("whiskers", "caps", "medians"):
                for art in bp[el]:
                    art.set(color="#444444", lw=0.6)
            for i, (k, v) in enumerate(zip(grupos, dados), start=1):
                axs[1].scatter(np.random.normal(i, 0.055, len(v)), v, s=6,
                               c="#333333", alpha=0.5, lw=0, zorder=3)
            axs[1].set_ylabel("Genome size (Mb)"); axs[1].set_xlabel("Clade")
            limpa(axs[1])
            fig.tight_layout(); salvar(fig, saida, "figS2_confounder"); plt.close(fig)
            feitas += 1
    # ---------------------------------------------------------------- S3
    f = achar(a.pan, ["resumo_pangenoma.tsv"])
    if f:
        d = tsv(f)
        fig, axs = plt.subplots(1, 2, figsize=(L, 2.7))
        nomes = [x["conjunto"] for x in d]
        xx = range(len(nomes))
        axs[0].bar(list(xx), [num(x["heaps_gamma"]) for x in d],
                   color=PAL["hq"], width=0.6, lw=0)
        axs[0].axhline(1.0, color="#888888", lw=0.7, ls=(0, (3, 3)))
        axs[0].set_xticks(list(xx)); axs[0].set_xticklabels(nomes, rotation=30,
                                                            ha="right")
        axs[0].set_ylabel("Heaps' exponent"); limpa(axs[0])
        axs[1].bar(list(xx), [num(x["nucleo95_final"]) for x in d],
                   color=PAL["C2"], width=0.6, lw=0)
        axs[1].set_xticks(list(xx)); axs[1].set_xticklabels(nomes, rotation=30,
                                                            ha="right")
        axs[1].set_ylabel("Soft core (>=95%) families"); limpa(axs[1])
        fig.tight_layout(); salvar(fig, saida, "figS3_openness"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S3 (resumo_pangenoma.tsv)")

    # ---------------------------------------------------------------- S4
    f = achar(a.pan, ["efeito_filtro_qualidade.tsv"])
    if f:
        d = tsv(f)
        fig, axs = plt.subplots(1, 3, figsize=(L, 2.6))
        nomes = [x["filtro"] for x in d]
        xx = list(range(len(nomes)))
        for ax, col, rot in zip(axs, ("gamma", "frac_singleton", "nucleo95"),
                                ("Heaps' exponent", "Singleton fraction",
                                 "Soft core families")):
            ax.bar(xx, [num(x.get(col)) for x in d], color=PAL["hq"],
                   width=0.6, lw=0)
            ax.set_xticks(xx); ax.set_xticklabels(nomes, rotation=35, ha="right")
            ax.set_ylabel(rot); limpa(ax)
        fig.tight_layout(); salvar(fig, saida, "figS4_filter"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S4 (efeito_filtro_qualidade.tsv)")

    # ---------------------------------------------------------------- S5
    f = achar(a.pan, ["tamanho_acessorio.tsv"])
    if f:
        d = tsv(f)
        fig, ax = plt.subplots(figsize=(L * 0.55, 2.9))
        ax.scatter([num(x["size_corrected_Mb"]) for x in d],
                   [num(x["accessory_fraction"]) for x in d],
                   c=[PAL.get(x.get("clade"), PAL["outro"]) for x in d],
                   s=11, lw=0)
        ax.set_xlabel("Corrected genome size (Mb)")
        ax.set_ylabel("Accessory fraction")
        limpa(ax); leg_clados(ax, "lower right")
        fig.tight_layout(); salvar(fig, saida, "figS5_accessory"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S5 (tamanho_acessorio.tsv)")

    # ---------------------------------------------------------------- S6
    f = achar(a.pan, ["asr_vias.tsv"])
    if f:
        d = tsv(f)
        nos = [k for k in d[0] if k.startswith("P_present_")]
        nos = ([n for n in nos if n.endswith("raiz")]
               + [n for n in nos if not n.endswith(("raiz", "divergente"))]
               + [n for n in nos if n.endswith("divergente")])
        M = np.array([[num(x[n]) for n in nos] for x in d])
        fig, ax = plt.subplots(figsize=(L * 0.72, 0.26 * len(d) + 1.5))
        cmap = LinearSegmentedColormap.from_list(
            "p", ["#FFFFFF", "#CFE4F2", "#6BAED6", "#0072B2", "#08306B"])
        im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=1)
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels([x["trait"] for x in d])
        # Number of high-quality genomes behind each node, so that a node
        # resting on one genome or on none is not read as a clade-level result.
        fq = achar(a.pan, ["tabela_qualidade.tsv"])
        # Start every clade at zero: a clade with no high-quality genome must
        # print "n = 0", not print nothing, since that is the case the reader
        # most needs to see.
        nhq = {c: 0 for c in set(clados.values())} if clados else {}
        if fq and clados:
            qq = {r["acc"]: r for r in tsv(fq)}
            for g, c in clados.items():
                if str(qq.get(g, {}).get("HQ", "")).strip().lower() == "true":
                    nhq[c] += 1
            nhq["raiz"] = sum(nhq.values())
            # the divergent lineage is a fixed list in 14_asr.py, not a clade
            # of clados_ml.tsv, so it is counted separately
            DIV = ["GCA_060607295.1", "GCA_062000976.1", "GCA_062001003.1"]
            nhq["divergente"] = sum(
                1 for g in DIV
                if str(qq.get(g, {}).get("HQ", "")).strip().lower() == "true")
        def rot(n):
            k = n.replace("P_present_", "")
            return f"{k}\nn = {nhq[k]}" if k in nhq else k
        ax.set_xticks(range(len(nos)))
        ax.set_xticklabels([rot(n) for n in nos], rotation=45, ha="right",
                           fontsize=5.8)
        ax.set_xlabel("Reconstructed node")
        cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
        cb.set_label("P(pathway present)", fontsize=6.2)
        cb.ax.tick_params(labelsize=5.8, width=0.5); cb.outline.set_linewidth(0.5)
        fig.tight_layout(); salvar(fig, saida, "figS6_asr"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S6 (asr_vias.tsv)")

    # ---------------------------------------------------------------- S7
    f = achar(a.pan, ["asr_resistoma.tsv"])
    if f:
        d = sorted(tsv(f), key=lambda x: -num(x.get("clade_range", 0)))
        fig, ax = plt.subplots(figsize=(L * 0.72, 0.185 * len(d) + 1.3))
        yy = list(range(len(d)))
        for col, c, rot in (("P_C1", PAL["C1"], "C1"), ("P_C2", PAL["C2"], "C2"),
                            ("P_C3", PAL["C3"], "C3")):
            if col in d[0]:
                ax.scatter([num(x[col]) for x in d], yy, s=10, lw=0,
                           color=c, label=rot, alpha=0.9)
        ax.set_yticks(yy)
        ax.set_yticklabels([x.get("annotation", x.get("family", ""))[:40]
                            for x in d])
        ax.set_xlabel("Reconstructed probability of presence")
        ax.set_xlim(-0.02, 1.02); ax.invert_yaxis(); limpa(ax)
        ax.legend(loc="lower right", frameon=False, fontsize=6.0,
                  handlelength=1.0, labelspacing=0.3, markerscale=1.2)
        fig.tight_layout(); salvar(fig, saida, "figS7_resistome"); plt.close(fig)
        feitas += 1
    else:
        puladas.append("S7 (asr_resistoma.tsv)")

    print(f"\n>> {feitas} figures in {saida}")
    if puladas:
        print(">> skipped for want of the source file:")
        for x in puladas:
            print(f"     {x}")


if __name__ == "__main__":
    main()
