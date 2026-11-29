#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
14_asr.py - reconstrucao ancestral em quatro camadas.

  1. vias que variam entre clados (biotina, tiamina, pantotenato)
  2. vias que variam entre genomas mas nao entre clados - controle negativo
  3. tamanho do genoma: sinal filogenetico, estados ancestrais, PGLS
  4. ganho e perda de familias em todo o pangenoma (parcimonia de Dollo)

Ausencia de via so e interpretavel nos genomas HQ: a completude mediana do
conjunto MQ e 85,5%, e ali uma ausencia pode ser buraco de montagem. Por isso
as camadas 1 e 2 rodam sobre as 160 pontas com os genomas nao-HQ codificados
como DADO FALTANTE, em vez de podar a arvore: a topologia inteira continua
informando as taxas e nenhuma ausencia nao verificada entra como ausencia.

Uso:
  python3 14_asr.py --base ~/Pan
"""
import argparse, os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import dendropy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from asr_core import (Arvore, asr_binaria, _vcv, lambda_pagel, pgls,
                      estado_ancestral_bm)

OUTGRUPOS = ["GCA_988141115.1", "GCF_001613545.1", "GCF_004341915.1", "GCF_900105685.1"]
DIVERGENTE = ["GCA_060607295.1", "GCA_062000976.1", "GCA_062001003.1"]
LIMIAR = 80.0          # completude de modulo para chamar via presente

# pathways the manuscript reports as clade-varying, and the controls
ALVO = ["Biotin", "Thiamine", "Pantothenate"]
CONTROLE = ["Lysine", "Riboflavin", "Lipoic acid", "Menaquinone", "NAD",
            "Molybdenum cofactor", "Tetrahydrofolate", "Threonine",
            "Tryptophan", "Proline"]


def carregar_arvore(caminho):
    t = dendropy.Tree.get(path=caminho, schema="newick", preserve_underscores=True)
    t.is_rooted = True
    rot = {n.taxon.label for n in t.leaf_node_iter()}
    og = [o for o in OUTGRUPOS if o in rot]
    if og:
        m = t.mrca(taxon_labels=og) if len(og) > 1 else t.find_node_with_taxon_label(og[0])
        t.reroot_at_edge(m.edge, update_bipartitions=False)
        t.prune_taxa_with_labels(og)
    return t


def tabela_vias(base, genomas_hq):
    """completeness per end product: max over alternative routes to the same product."""
    cm = pd.read_csv(os.path.join(base, "resultados", "completude_modulos.tsv"),
                     sep="\t", index_col=0)
    kp = pd.read_csv(os.path.join(base, "resultados", "kegg_pathways.tsv"), sep="\t")
    nome = kp.drop_duplicates("module_accession").set_index("module_accession").pathway_name
    prod = nome.reindex(cm.index).astype(str).str.split(",").str[0].str.strip()
    prod = prod.str.replace(" biosynthesis", "", regex=False).str.strip()
    g = cm.groupby(prod.values).max()
    return g.loc[:, [c for c in g.columns if c in genomas_hq]]


def nos_chave(T, clados, divergentes):
    """index of the crown node of each clade and of the divergent lineage."""
    folhas_de = {}
    for i in T.posordem:
        folhas_de[i] = ([T.rotulo[i]] if T.folha[i]
                        else [x for c in T.filhos[i] for x in folhas_de[c]])
    saida = {}
    grupos = {c: set(clados.index[clados == c]) for c in sorted(set(clados.dropna()))}
    grupos["divergente"] = set(divergentes)
    grupos["raiz"] = set(clados.index)
    for nome, alvo in grupos.items():
        if not alvo:
            continue
        cand = [i for i in range(T.n) if alvo <= set(folhas_de[i])]
        if cand:
            saida[nome] = min(cand, key=lambda i: len(folhas_de[i]))
    return saida, folhas_de


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=".")
    ap.add_argument("--arvore", default=None)
    ap.add_argument("--drop", action="append", default=None,
                    help="tip to prune before reconstruction; repeatable")
    ap.add_argument("--drop-divergent", action="store_true",
                    help="prune the three genomes of the divergent lineage. Their "
                         "genus membership rests only on the AAI criterion of this "
                         "work, and their closest relative sits below the range of "
                         "every GTDB reference, so the rank of the lineage is "
                         "undetermined. Use this to test whether the reconstructed "
                         "root depends on including it.")
    ap.add_argument("--output", "--saida", dest="saida", default=None)
    a = ap.parse_args()
    base = a.base
    arv = a.arvore or next((p for p in (
        os.path.join(base, "filogenia", "arvore2.treefile"),
        os.path.join(base, "filogenia", "arvore2.tre"),
        os.path.join(base, "arvore2.tre")) if os.path.exists(p)), None)
    if not arv:
        raise SystemExit("ERROR: tree not found.")
    out = a.saida or os.path.join(base, "resultados_asr")
    os.makedirs(out, exist_ok=True)

    t = carregar_arvore(arv)
    cortar = list(a.drop or [])
    if a.drop_divergent:
        cortar += DIVERGENTE
    if cortar:
        tem = {n.taxon.label for n in t.leaf_node_iter()}
        achados = [x for x in dict.fromkeys(cortar) if x in tem]
        if achados:
            t.prune_taxa_with_labels(achados)
            print(f">> pruned {len(achados)} tips: {', '.join(achados)}")
        faltam = [x for x in dict.fromkeys(cortar) if x not in tem]
        if faltam:
            print(f"   WARNING: not on the tree: {', '.join(faltam)}")
    T = Arvore(t)
    pontas = [T.rotulo[i] for i in range(T.n) if T.folha[i]]
    print(f">> tree: {len(pontas)} tips")

    q = pd.read_csv(os.path.join(base, "udaeobacter", "tabela_qualidade.tsv"),
                    sep="\t", low_memory=False).set_index("acc")
    hq = set(q.index[q.HQ]) & set(pontas)
    clados = pd.read_csv(os.path.join(base, "clados_ml.tsv"),
                         sep="\t").set_index("genoma").clado.reindex(pontas)
    chave, folhas_de = nos_chave(T, clados, [d for d in DIVERGENTE if d in pontas])
    print(f">> {len(hq)} HQ genomes scored, {len(pontas) - len(hq)} as missing")
    print(f">> nos chave: " + ", ".join(f"{k}(n={len(folhas_de[v])})"
                                        for k, v in chave.items()))

    vias = tabela_vias(base, hq)
    print(f">> {vias.shape[0]} end products x {vias.shape[1]} HQ genomes")

    # ---------------- camadas 1 e 2
    linhas, marg = [], {}
    for grupo, lista in (("clade-varying", ALVO), ("control", CONTROLE)):
        for alvo in lista:
            bate = [p for p in vias.index if p.lower().startswith(alvo.lower())]
            if not bate:
                print(f"   WARNING: pathway '{alvo}' not found")
                continue
            v = vias.loc[bate].max()
            est = {g: (1 if v[g] >= LIMIAR else 0) if g in v.index else None
                   for g in pontas}
            if len(set(x for x in est.values() if x is not None)) < 2:
                print(f"   {alvo}: invariante nos HQ, pulado")
                continue
            r = asr_binaria(T, est)
            marg[alvo] = r
            reg = {"trait": alvo, "group": grupo, "present": r["n1"], "absent": r["n0"],
                   "model": r["modelo"], "p_ARD": round(r["p_ARD"], 4),
                   "q_gain": round(r["q01"], 4), "q_loss": round(r["q10"], 4),
                   "loss_gain_ratio": round(r["q10"] / r["q01"], 2) if r["q01"] > 0 else np.nan,
                   "expected_gains": round(r["ganhos_esperados"], 2),
                   "expected_losses": round(r["perdas_esperadas"], 2)}
            for k, i in chave.items():
                reg[f"P_present_{k}"] = round(float(r["marginal"][i][1]), 3)
            linhas.append(reg)
            print(f"   {alvo:<22} {r['modelo']:<4} perdas/ganhos="
                  f"{reg['loss_gain_ratio']}  ganhos_esp={reg['expected_gains']}"
                  f"  perdas_esp={reg['expected_losses']}")
    tab1 = pd.DataFrame(linhas)
    tab1.to_csv(os.path.join(out, "asr_vias.tsv"), sep="\t", index=False)

    # ---------------- camada 3
    print("\n>> layer 3: genome size")
    g3 = sorted(hq)
    V = _vcv(T, g3)
    tam = (q.Genome_Size.reindex(g3) / (q.comp.reindex(g3) / 100) / 1e6).values
    lam, ll, ll0, p = lambda_pagel(V, tam)
    print(f"   lambda de Pagel = {lam:.3f}  (p = {p:.2e})")

    anc, mu = estado_ancestral_bm(T, g3, tam, {k: v for k, v in chave.items()})
    print("   reconstructed ancestral size (Mb): " +
          ", ".join(f"{k}={v:.2f}" for k, v in sorted(anc.items())))

    # size ~ biotin: is loss of the pathway associated with a smaller genome?
    linhas3 = []
    if "Biotin" in marg:
        bio_est = {}
        bate = [pp for pp in vias.index if pp.lower().startswith("biotin")]
        v = vias.loc[bate].max()
        bio = np.array([1.0 if v[g] >= LIMIAR else 0.0 for g in g3])
        r = pgls(V, tam, bio, lam=lam)
        linhas3.append(("size ~ biotin present", r))
        print(f"   PGLS size ~ biotin present: b={r['coef'][1]:+.3f} Mb "
              f"p={r['p'][1]:.3g}")

    # C1 contra o resto
    emC1 = np.array([1.0 if clados.get(g) == "C1" else 0.0 for g in g3])
    r = pgls(V, tam, emC1, lam=lam)
    linhas3.append(("size ~ in C1", r))
    print(f"   PGLS size ~ membership of C1: b={r['coef'][1]:+.3f} Mb "
          f"p={r['p'][1]:.3g}")

    # accessory fraction, not count: count against size is tautological
    rtp = os.path.join(base, "pangenoma", "hq_id05", "flat",
                       "gene_presence_absence.Rtab")
    rt = pd.read_csv(rtp if os.path.exists(rtp) else
                     os.path.join(base, "hq_id05_Rtab"), sep="\t", index_col=0)
    m = rt.values > 0
    pres = m.sum(1)
    nucleo = pres >= np.ceil(0.95 * m.shape[1])
    acc = pd.Series({g: int((m[:, j] & ~nucleo).sum())
                     for j, g in enumerate(rt.columns)}).reindex(g3).values.astype(float)
    tot = pd.Series({g: int(m[:, j].sum())
                     for j, g in enumerate(rt.columns)}).reindex(g3).values.astype(float)
    frac = acc / tot
    r = pgls(V, frac, tam, lam=lam)
    linhas3.append(("accessory fraction ~ size", r))
    print(f"   PGLS accessory fraction ~ size: b={r['coef'][1]:+.4f} per Mb "
          f"p={r['p'][1]:.3g} r2={r['r2']:.2f}")

    pd.DataFrame({"genome": g3, "size_corrected_Mb": tam.round(3),
                  "clade": [clados.get(g, "") for g in g3],
                  "families": tot.astype(int), "accessory": acc.astype(int),
                  "accessory_fraction": frac.round(4)}).to_csv(
        os.path.join(out, "tamanho_acessorio.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "asr_tamanho.txt"), "w") as fh:
        fh.write(f"n = {len(g3)} HQ genomes\n")
        fh.write(f"lambda de Pagel = {lam:.4f}  p = {p:.3e}\n")
        fh.write(f"phylogenetic mean (root) = {mu:.3f} Mb\n")
        for k, v in sorted(anc.items()):
            fh.write(f"ancestral size {k} = {v:.3f} Mb\n")
        for nome, r in linhas3:
            fh.write(f"PGLS {nome}: b = {r['coef'][1]:.4g}, se = {r['se'][1]:.4g}, "
                     f"t = {r['t'][1]:.2f}, p = {r['p'][1]:.4g}, "
                     f"R2 = {r['r2']:.3f}, gl = {r['gl']}\n")
        fh.write("NOTE: number of accessory families against genome size is\n"
                 "tautological (a larger genome has more genes); the FRACTION is reported.\n")

    # ---------------- camada 4
    print("\n>> layer 4: family gain and loss (Dollo)")
    MINPREV = 4
    sub = dendropy.Tree(t)
    sub.retain_taxa_with_labels(g3)
    S = Arvore(sub)
    ordem = [S.rotulo[i] for i in range(S.n) if S.folha[i]]
    Mf = (rt[ordem].values > 0)
    manter = Mf.sum(1) >= MINPREV
    Mf = Mf[manter]
    nf = Mf.shape[0]
    print(f"   {nf} families present in >= {MINPREV} genomes "
          f"(of {manter.size}); singletons and rare families excluded, because under")
    print(f"   Dollo each family is gained exactly once and rare ones yield only losses")

    ini = np.zeros(S.n, dtype=int); fim = np.zeros(S.n, dtype=int)
    cont = [0]
    def numerar(i):
        ini[i] = cont[0]; cont[0] += 1
        for c in S.filhos[i]:
            numerar(c)
        fim[i] = cont[0] - 1
    sys.setrecursionlimit(10000); numerar(S.raiz)

    def dollo(Mat):
        P = np.zeros((S.n, Mat.shape[0]), dtype=bool)
        pos = {r: i for i, r in enumerate(S.rotulo) if r is not None}
        for j2, g in enumerate(ordem):
            P[pos[g]] = Mat[:, j2]
        for i in S.posordem:
            if not S.folha[i]:
                for c in S.filhos[i]:
                    P[i] |= P[c]
        nfl = np.zeros((S.n, Mat.shape[0]), dtype=np.int8)
        for i in range(S.n):
            for c in S.filhos[i]:
                nfl[i] += P[c]
        ram = nfl >= 2
        mrca = np.full(Mat.shape[0], -1, dtype=int)
        for i in S.preordem:
            livre = (mrca < 0) & ram[i]
            mrca[livre] = i
        gan = np.zeros(S.n); per = np.zeros(S.n)
        dentro = np.zeros((S.n, S.n), dtype=bool)
        for r0 in range(S.n):
            dentro[r0] = (ini >= ini[r0]) & (ini <= fim[r0])
        for f in range(Mat.shape[0]):
            r0 = mrca[f]
            if r0 < 0:
                continue
            gan[r0] += 1
            perdeu = (~P[:, f]) & dentro[r0]
            perdeu[S.raiz] = False
            pai_ok = np.zeros(S.n, dtype=bool)
            for i in range(S.n):
                if i != S.raiz and perdeu[i] and P[S.pai[i], f]:
                    pai_ok[i] = True
            per += pai_ok
        return gan, per

    ganhos, perdas = dollo(Mf)
    cl = clados.reindex(ordem)
    folhas_s = {}
    for i in S.posordem:
        folhas_s[i] = ([S.rotulo[i]] if S.folha[i]
                       else [x for c in S.filhos[i] for x in folhas_s[c]])
    reg = []
    for i in range(S.n):
        if i == S.raiz:
            continue
        gs = folhas_s[i]
        cs = set(cl.reindex(gs).dropna())
        reg.append({"node": i, "n_tips": len(gs),
                    "clade": (list(cs)[0] if len(cs) == 1 else "mixed"),
                    "is_tip": bool(S.folha[i]),
                    "gains": int(ganhos[i]), "losses": int(perdas[i]),
                    "net": int(ganhos[i] - perdas[i]),
                    "branch_length": round(float(S.ramo[i]), 5)})
    t4 = pd.DataFrame(reg)
    t4.to_csv(os.path.join(out, "ganho_perda_ramos.tsv"), sep="\t", index=False)
    interno = t4[~t4.is_tip]
    print(f"   {int(ganhos.sum())} ganhos e {int(perdas.sum())} perdas")
    print("   balance per clade, summing internal branches only:")
    print(interno.groupby("clade")[["gains", "losses", "net"]].sum().to_string())

    # tip-shuffling null: do the losses per clade exceed chance?
    rng = np.random.default_rng(1)
    obs = interno.groupby("clade").losses.sum()
    nulo = {c: [] for c in obs.index}
    B = 30
    for b in range(B):
        perm = rng.permutation(Mf.shape[1])
        gan2, per2 = dollo(Mf[:, perm])
        tt = pd.DataFrame({"clade": t4.clade.values, "is_tip": t4.is_tip.values,
                           "losses": [per2[i] for i in range(S.n) if i != S.raiz]})
        ss = tt[~tt.is_tip].groupby("clade").losses.sum()
        for c in obs.index:
            nulo[c].append(float(ss.get(c, 0.0)))
    print(f"\n   against a null of {B} tip shuffles:")
    linhas4 = []
    for c in obs.index:
        mn, sd = np.mean(nulo[c]), np.std(nulo[c]) or 1.0
        z = (obs[c] - mn) / sd
        linhas4.append({"clade": c, "observed_losses": int(obs[c]),
                        "null_mean": round(mn, 1), "null_sd": round(sd, 1),
                        "z": round(float(z), 2)})
        print(f"     {c:<6} observado {int(obs[c]):>6}  nulo {mn:>8.0f} +- {sd:<6.0f}  z = {z:+.1f}")
    pd.DataFrame(linhas4).to_csv(os.path.join(out, "ganho_perda_nulo.tsv"),
                                 sep="\t", index=False)

    print(f"\n>> resultados em {out}/")


if __name__ == "__main__":
    main()
