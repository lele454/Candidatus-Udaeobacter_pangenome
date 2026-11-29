#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
17_asr_resistome.py - o repertorio de resistencia e estruturado por clado?

O manuscrito afirma que o resistoma e "um nucleo minimo sobre um repertorio
variable that differs between lineages". "Differs between lineages" was never
testado. Este script aplica as familias de efluxo e resistencia a mesma
reconstrucao ancestral ja validada para as vias biossinteticas, e separa as
que sao de fato estruturadas por clado das que sao ruido.

O painel de KOs e definido a priori, nao a partir dos dados. Se existir um
arquivo kofam com coluna de descricao, o script amplia o painel por
palavra-chave e informa quantas familias isso acrescentou.

Saidas (em resultados_asr/): asr_resistoma.tsv e Figuras/fig_resistoma.png

Uso:
  python3 17_asr_resistome.py --base ~/Pan
"""
import argparse, importlib.util, os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
from asr_core import Arvore, asr_binaria

CMAP = LinearSegmentedColormap.from_list("asr", ["#D55E00", "#F2F2F2", "#0072B2"])

# painel a priori: ortologos KEGG de efluxo e resistencia a antibioticos
PAINEL = {
    "K05595": "MarC, multiple antibiotic resistance protein",
    "K03585": "AcrA/MexA, RND membrane fusion",
    "K18138": "AcrB, RND permease",
    "K03296": "RND multidrug efflux permease",
    "K12340": "TolC, outer membrane channel",
    "K03327": "MATE multidrug efflux",
    "K03297": "EmrE, SMR multidrug efflux",
    "K08151": "MFS multidrug efflux (MdfA/Cmr)",
    "K03543": "EmrA, MFS membrane fusion",
    "K07552": "Bcr/CflA, MFS drug efflux",
    "K01990": "ABC-2 type transport, ATP-binding",
    "K01992": "ABC-2 type transport, permease",
    "K06147": "ABC transporter subfamily B, multidrug",
    "K05685": "MacA, macrolide efflux",
    "K05684": "MacB, macrolide efflux ATPase",
    "K06153": "BacA, undecaprenyl kinase (bacitracin)",
    "K01467": "AmpC, class C beta-lactamase",
    "K17836": "class A beta-lactamase",
    "K18766": "metallo-beta-lactamase",
    "K03325": "ArsB, arsenite efflux",
    "K00537": "ArsC, arsenate reductase",
    "K03699": "MgtE/CorC, divalent cation efflux",
}
CHAVES = ["efflux", "multidrug", "beta-lactamase", "antibiotic resistance",
          "tetracycline", "macrolide", "aminoglycoside", "vancomycin",
          "chloramphenicol", "fluoroquinolone", "bacitracin"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--kofam", default=None, help="tsv with a KO description column")
    ap.add_argument("--min-prev", type=float, default=0.05)
    ap.add_argument("--max-prev", type=float, default=0.98,
                    help="above this the family is invariant and is not reconstructed")
    a = ap.parse_args()
    base = a.base

    sp = importlib.util.spec_from_file_location("a14", os.path.join(AQUI, "14_asr.py"))
    a14 = importlib.util.module_from_spec(sp); sp.loader.exec_module(a14)

    arv = next((p for p in (
        os.path.join(base, "filogenia", "arvore2.treefile"),
        os.path.join(base, "filogenia", "arvore2.tre"),
        os.path.join(base, "arvore2.tre")) if os.path.exists(p)), None)
    t = a14.carregar_arvore(arv); T = Arvore(t)
    pontas = [T.rotulo[i] for i in range(T.n) if T.folha[i]]
    q = pd.read_csv(os.path.join(base, "udaeobacter", "tabela_qualidade.tsv"),
                    sep="\t", low_memory=False).set_index("acc")
    hq = sorted(set(q.index[q.HQ]) & set(pontas))
    clados = pd.read_csv(os.path.join(base, "clados_ml.tsv"),
                         sep="\t").set_index("genoma").clado.reindex(pontas)
    chave, folhas_de = a14.nos_chave(T, clados,
                                     [d for d in a14.DIVERGENTE if d in pontas])

    ko = pd.read_csv(os.path.join(base, "resultados", "ko_por_familia.tsv"), sep="\t")
    rtp = os.path.join(base, "pangenoma", "hq_id05", "flat",
                       "gene_presence_absence.Rtab")
    rt = pd.read_csv(rtp if os.path.exists(rtp) else
                     os.path.join(base, "hq_id05_Rtab"), sep="\t", index_col=0)
    rt = rt[[c for c in rt.columns if c in hq]]

    sel = ko[ko.KO.isin(PAINEL)].copy()
    sel["rotulo"] = sel.KO.map(PAINEL)
    n_painel = len(sel)
    if a.kofam and os.path.exists(a.kofam):
        kf = pd.read_csv(a.kofam, sep="\t")
        desc = next((c for c in kf.columns
                     if kf[c].astype(str).str.len().mean() > 20), None)
        fam = next((c for c in kf.columns if "fam" in c.lower()
                    or "gene" in c.lower()), kf.columns[0])
        if desc:
            m = kf[kf[desc].astype(str).str.lower().str.contains(
                "|".join(CHAVES), na=False)]
            extra = m[[fam, desc]].rename(columns={fam: "familia", desc: "rotulo"})
            extra = extra[~extra.familia.isin(sel.familia)]
            sel = pd.concat([sel[["familia", "rotulo"]], extra], ignore_index=True)
            print(f">> kofam added {len(extra)} families to the a priori panel")
    sel = sel[sel.familia.isin(rt.index)].drop_duplicates("familia")
    print(f">> {len(sel)} resistance or efflux families ({n_painel} from the KEGG panel)")

    linhas = []
    cols_no = [c for c in ["raiz", "C1", "C2", "C3"] if c in chave]
    for _, r in sel.iterrows():
        v = rt.loc[r.familia]
        prev = float(v.gt(0).mean())
        if prev < a.min_prev or prev > a.max_prev:
            continue
        est = {g: (1 if v.get(g, 0) > 0 else 0) if g in v.index else None
               for g in pontas}
        res = asr_binaria(T, est)
        P = {c: float(res["marginal"][chave[c]][1]) for c in cols_no}
        amp = max(P.values()) - min(P.values())
        linhas.append({"family": r.familia, "annotation": r.rotulo,
                       "prevalence": round(prev, 3),
                       **{f"P_{c}": round(P[c], 3) for c in cols_no},
                       "clade_range": round(amp, 3),
                       "clade_structured": amp >= 0.30})
    tab = pd.DataFrame(linhas).sort_values("clade_range", ascending=False)
    out = os.path.join(base, "resultados_asr"); os.makedirs(out, exist_ok=True)
    tab.to_csv(os.path.join(out, "asr_resistoma.tsv"), sep="\t", index=False)
    print(f"\n>> {len(tab)} variable families reconstructed; "
          f"{int(tab.clade_structured.sum())} clade-structured "
          f"(range between nodes >= 0.30)")
    print(tab.head(12).to_string(index=False))

    if len(tab):
        figdir = os.path.join(base, "Figuras"); os.makedirs(figdir, exist_ok=True)
        D = tab[[f"P_{c}" for c in cols_no]].values
        fig, ax = plt.subplots(figsize=(5.6, 0.30 * len(tab) + 1.4))
        for k in range(len(tab)):
            y = len(tab) - 1 - k
            ax.plot(range(len(cols_no)), [y] * len(cols_no), color="#E8E8E8", lw=0.6)
            ax.scatter(range(len(cols_no)), [y] * len(cols_no), c=D[k], cmap=CMAP,
                       norm=Normalize(0, 1), s=110, edgecolors="#9A9A9A",
                       linewidths=0.4, zorder=2)
        ax.set_yticks(range(len(tab)))
        ax.set_yticklabels([f"{r.annotation[:44]}  ({r.prevalence:.2f})"
                            for r in tab.itertuples()][::-1], fontsize=6.5)
        ax.set_xticks(range(len(cols_no)))
        ax.set_xticklabels(["genus\nroot" if c == "raiz" else c for c in cols_no],
                           fontsize=8)
        ax.set_xlim(-0.6, len(cols_no) - 0.4); ax.set_ylim(-0.7, len(tab) - 0.3)
        ax.tick_params(length=0)
        for s in ("top", "right", "left", "bottom"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(figdir, f"fig_resistoma.{ext}"), dpi=600,
                        facecolor="white")
        plt.close(fig)
        print(f">> {figdir}/fig_resistoma.png / .pdf")


if __name__ == "__main__":
    main()
