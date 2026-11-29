#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
13_chain_anchors.py - encadeia as ancoras do promer em blocos colineares.

Cada ancora do promer tem ~1,5 kb, o tamanho de um gene: a tabela de
alinhamento mede conservacao de sequencia, nao sintenia. Sintenia e saber se
ancoras vizinhas num genoma continuam vizinhas e na mesma ordem no outro.
Este script faz esse encadeamento (ideia do DAGchainer/MCScanX, na forma
gulosa) e responde se existe bloco colinear longo o bastante para merecer
figura.

Uma cadeia que termina na borda de um contig NAO e ponto de quebra: e buraco
de montagem. O script separa as duas coisas.

Saida: Figuras/sintenia_cadeias.tsv (uma linha por cadeia) e um resumo no
terminal com o veredito.

Uso:
  python3 13_chain_anchors.py --base ~/Pan
"""
import argparse, glob, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd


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


def encadear(d, max_gap):
    """greedy collinear chains, per contig pair and per orientation."""
    chains = []
    for (cr, cq), g in d.groupby(["cr", "cq"]):
        g = g.copy()
        g["ori"] = np.sign(g.e2 - g.s2) * np.sign(g.e1 - g.s1)
        for ori in (1, -1):
            h = g[g.ori == ori].sort_values("s1").reset_index(drop=True)
            if not len(h):
                continue
            atual = [0]
            for i in range(1, len(h)):
                p, c = h.loc[atual[-1]], h.loc[i]
                gap_r = c.s1 - max(p.s1, p.e1)
                qp = max(p.s2, p.e2) if ori > 0 else min(p.s2, p.e2)
                qc = min(c.s2, c.e2) if ori > 0 else max(c.s2, c.e2)
                gap_q = (qc - qp) if ori > 0 else (qp - qc)
                if 0 <= gap_r <= max_gap and 0 <= gap_q <= max_gap:
                    atual.append(i)
                else:
                    chains.append((cr, cq, ori, h.loc[atual]))
                    atual = [i]
            chains.append((cr, cq, ori, h.loc[atual]))
    linhas = []
    for cr, cq, ori, h in chains:
        linhas.append({
            "contig_ref": cr, "contig_query": cq,
            "orientation": "same" if ori > 0 else "inverted",
            "anchors": len(h),
            "ref_start": int(h[["s1", "e1"]].values.min()),
            "ref_end": int(h[["s1", "e1"]].values.max()),
            "query_start": int(h[["s2", "e2"]].values.min()),
            "query_end": int(h[["s2", "e2"]].values.max()),
            "anchor_bp": int(h.len.sum()),
            "identity": round(float((h.idy * h.len).sum() / h.len.sum()), 2)})
    t = pd.DataFrame(linhas)
    if len(t):
        t["ref_span_bp"] = t.ref_end - t.ref_start + 1
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--dir", default="sintenia")
    ap.add_argument("--max-gap", type=int, default=20000,
                    help="largest gap between consecutive anchors, in bp")
    ap.add_argument("--min-ancoras", type=int, default=3)
    ap.add_argument("--borda", type=int, default=5000,
                    help="distance from the contig edge to treat the chain "
                         "as limited by the assembly")
    a = ap.parse_args()

    base = a.base
    sd = os.path.join(base, a.dir)
    figdir = os.path.join(base, "Figuras")
    os.makedirs(figdir, exist_ok=True)
    arquivos = sorted(glob.glob(os.path.join(sd, "coords", "*.coords.tsv")))
    if not arquivos:
        raise SystemExit(f"ERROR: no .coords.tsv in {sd}/coords.")

    fcl = os.path.join(base, "clados_ml.tsv")
    clade = (pd.read_csv(fcl, sep="\t").set_index("genoma").clado
             if os.path.exists(fcl) else pd.Series(dtype=str))
    comp = {}
    for f in glob.glob(os.path.join(sd, "*.lengths.tsv")):
        acc = os.path.basename(f).replace(".lengths.tsv", "")
        comp[acc] = dict(pd.read_csv(f, sep="\t", names=["c", "l"]).values)

    todas, resumo = [], []
    for f in arquivos:
        A, B = os.path.basename(f).replace(".coords.tsv", "").split("__")
        d = ler_coords(f)
        if not len(d):
            continue
        t = encadear(d, a.max_gap)
        if not len(t):
            continue
        t.insert(0, "ref", A); t.insert(1, "query", B)
        ca, cb = clade.get(A, ""), clade.get(B, "")
        t["comparison"] = "within-clade" if ca == cb else "between-clade"

        # chain touching the contig edge = limited by the assembly
        LA, LB = comp.get(A, {}), comp.get(B, {})
        t["ref_at_edge"] = [(r.ref_start <= a.borda) or
                            (LA.get(r.contig_ref, 0) - r.ref_end <= a.borda)
                            for r in t.itertuples()]
        t["query_at_edge"] = [(r.query_start <= a.borda) or
                              (LB.get(r.contig_query, 0) - r.query_end <= a.borda)
                              for r in t.itertuples()]
        todas.append(t)

        s = t[t.anchors >= a.min_ancoras]
        resumo.append({
            "ref": A, "query": B, "comparison": t.comparison.iloc[0],
            "chains_total": len(t),
            f"chains_>={a.min_ancoras}": len(s),
            "max_anchors": int(t.anchors.max()),
            "max_span_kb": round(t.ref_span_bp.max() / 1000, 1),
            "median_span_kb_sel": round(s.ref_span_bp.median() / 1000, 1) if len(s) else 0.0,
            "bp_in_sel_chains": int(s.anchor_bp.sum()) if len(s) else 0,
            "singleton_anchors": int((t.anchors == 1).sum()),
            "pct_anchors_in_sel": round(100 * s.anchors.sum() / t.anchors.sum(), 1) if len(s) else 0.0,
            "longest_chain_at_edge": bool(t.loc[t.anchors.idxmax()].ref_at_edge)})

    if not todas:
        raise SystemExit("ERROR: no chain built.")
    T = pd.concat(todas, ignore_index=True)
    ft = os.path.join(figdir, "sintenia_cadeias.tsv")
    T.to_csv(ft, sep="\t", index=False)
    R = pd.DataFrame(resumo).sort_values(["comparison", "ref", "query"])
    print(R.to_string(index=False))
    print(f"\n>> {ft}  ({len(T)} cadeias)")

    # --- veredito
    sel = T[T.anchors >= a.min_ancoras]
    ent = sel[sel.comparison == "between-clade"]
    print("\n--- veredito ---")
    print(f"chains with >= {a.min_ancoras} anchors: {len(sel)} of {len(T)}")
    print(f"ancoras isoladas (cadeia de 1): {(T.anchors == 1).sum()} "
          f"({100 * (T.anchors == 1).sum() / len(T):.0f}% of chains)")
    if len(ent):
        print(f"between clades, longest chain: {int(ent.anchors.max())} anchors, "
              f"{ent.ref_span_bp.max() / 1000:.1f} kb")
        liv = ent[~ent.ref_at_edge & ~ent.query_at_edge]
        print(f"between clades, chains away from contig edges: {len(liv)}"
              + (f", longest with {int(liv.anchors.max())} anchors" if len(liv) else ""))
    mx = int(sel.anchors.max()) if len(sel) else 0
    print()
    if mx >= 20 and len(ent) and int(ent.anchors.max()) >= 15:
        print("Blocos colineares longos existem: macrossintenia merece figura.")
    elif mx >= 8:
        print("Intermediate blocks: good for a sentence in the Results, not a figure.")
    else:
        print("No appreciable collinear block: gene order is not conserved")
        print("at a useful scale in these genomes. Macrosynteny should be dropped.")


if __name__ == "__main__":
    main()
