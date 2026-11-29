#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
19_summarise_verification.py - le os hits do 18 e converte em prevalencia por genoma.

Contagem de familias nao responde a pergunta: tres familias de catalase podem
estar nos mesmos dois genomas ou em quarenta. Este script junta os hits com a
matriz de presenca e ausencia e reporta, por KO, em que fracao dos genomas a
funcao esta presente, separando hits acima e abaixo do limiar adaptativo.

Uso:
  python3 19_summarise_verification.py --base ~/Pan
"""
import argparse, os, re
import pandas as pd

NOMES = {
    "K03781": "katE catalase", "K03782": "katG catalase-peroxidase",
    "K03386": "ahpC peroxirredoxina", "K03387": "ahpF",
    "K00432": "gpx glutationa peroxidase", "K24119": "peroxirredoxina",
    "K05916": "rubreritrina", "K03564": "bcp peroxirredoxina",
    "K04564": "sodA/B SOD Mn/Fe", "K04565": "sodC SOD Cu/Zn",
    "K00425": "cydA citocromo bd", "K00426": "cydB citocromo bd",
    "K00404": "ccoN cbb3", "K00405": "ccoO", "K00407": "ccoP",
    "K02297": "cyoA bo3", "K02298": "cyoB",
    "K03895": "iucA/iucC sideroforo", "K04783": "sideroforo NRPS-like",
    "K02013": "ABC Fe3+ ATPase", "K02016": "ABC ferrico ligante",
    "K06281": "hidrogenase [NiFe] subunidade grande",
    "K01582": "descarboxilase de lisina",
}


def ler_hits(f):
    """formato detail do KofamScan; o '*' desloca os campos."""
    linhas = []
    for ln in open(f, errors="ignore"):
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        p = ln.split()
        acima = p[0] == "*"
        if acima:
            p = p[1:]
        if len(p) < 5 or not re.match(r"^K\d{5}$", p[1]):
            continue
        try:
            ev = float(p[4])
        except ValueError:
            continue
        linhas.append({"familia": p[0], "KO": p[1], "evalue": ev,
                       "acima_limiar": acima})
    return pd.DataFrame(linhas)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--hits", default=None)
    ap.add_argument("--evalue", type=float, default=1e-10)
    a = ap.parse_args()
    base = a.base
    hits = a.hits or os.path.join(base, "verificacao", "hits_detalhe.txt")
    d = ler_hits(hits)
    if not len(d):
        raise SystemExit(f"ERROR: no hit read from {hits}")

    rtp = os.path.join(base, "pangenoma", "hq_id05", "flat",
                       "gene_presence_absence.Rtab")
    rt = pd.read_csv(rtp if os.path.exists(rtp) else
                     os.path.join(base, "hq_id05_Rtab"), sep="\t", index_col=0)
    G = rt.shape[1]
    fcl = os.path.join(base, "clados_ml.tsv")
    cl = (pd.read_csv(fcl, sep="\t").set_index("genoma").clado
          if os.path.exists(fcl) else pd.Series(dtype=str))

    print(f">> {len(d)} hits read; {rt.shape[0]} families x {G} genomes\n")
    linhas = []
    for ko, g in d.groupby("KO"):
        for rot, sub in (("above threshold", g[g.acima_limiar]),
                         (f"below, E<={a.evalue:g}",
                          g[~g.acima_limiar & (g.evalue <= a.evalue)])):
            fam = [f for f in sub.familia.unique() if f in rt.index]
            if not fam:
                continue
            pres = rt.loc[fam].gt(0).any()
            reg = {"KO": ko, "funcao": NOMES.get(ko, ko), "conjunto": rot,
                   "familias": len(fam), "genomas": int(pres.sum()),
                   "prevalencia": round(float(pres.mean()), 3)}
            for c in ("C1", "C2", "C3"):
                alvo = [x for x in pres.index if cl.get(x) == c]
                reg[c] = round(float(pres[alvo].mean()), 2) if alvo else None
            linhas.append(reg)
    t = pd.DataFrame(linhas).sort_values(["conjunto", "prevalencia"],
                                         ascending=[True, False])
    print(t.to_string(index=False))

    out = os.path.join(base, "verificacao", "resumo_por_ko.tsv")
    t.to_csv(out, sep="\t", index=False)
    print(f"\n>> {out}")

    vistos = set(t.KO)
    falta = [k for k in NOMES if k not in vistos]
    if falta:
        print("\nNO HIT AT ALL (confident absence):")
        for k in falta:
            print(f"  {k}  {NOMES[k]}")


if __name__ == "__main__":
    main()
