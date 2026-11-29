#!/usr/bin/env python3
"""26_receptor_auxotrophy.py - o receptor acompanha a auxotrofia?

Se a expansao de receptores dependentes de TonB e um sistema de captacao de
micronutriente, e nao de carbono, a distribuicao de cada familia de receptor
deve acompanhar a distribuicao da auxotrofia correspondente: uma familia
presente onde falta a sintese de biotina e candidata a transportador de
biotina. Se as familias se distribuem independentemente das perdas
biossinteticas, a leitura de micronutriente esta errada.

Teste exato de Fisher por familia x via, com correcao de Benjamini-Hochberg.
Sem dependencia externa: Fisher implementado com math.comb.

Uso:
  python 26_receptor_auxotrophy.py
  python 26_receptor_auxotrophy.py --ko K02014 --ko K02013 --limiar 80
"""
import argparse, fnmatch, os, sys
from math import comb
from collections import defaultdict

VIAS = {"M00123": "biotin", "M00119": "pantothenate", "M00577": "biotin (BioW)",
        "M00122": "cobalamina", "M00127": "tiamina", "M00573": "sideroforo"}


def abrir(c):
    with open(c, "rb") as fh:
        if fh.read(2) == b"\x1f\x8b":
            import gzip
            return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def varrer(raiz, padroes, prof=6):
    saida, raiz = [], os.path.expanduser(raiz)
    for dirpath, dirnames, nomes in os.walk(raiz):
        rel = os.path.relpath(dirpath, raiz)
        if rel != "." and rel.count(os.sep) + 1 > prof:
            dirnames[:] = []
            continue
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for n in nomes:
            if any(fnmatch.fnmatch(n, p) for p in padroes):
                saida.append(os.path.join(dirpath, n))
    return saida


def fisher(a, b, c, d):
    """two-sided Fisher exact test for a 2x2 table."""
    n, r1, c1 = a + b + c + d, a + b, a + c
    if min(r1, n - r1, c1, n - c1) < 0 or n == 0:
        return 1.0
    def pr(k):
        return comb(r1, k) * comb(n - r1, c1 - k) / comb(n, c1)
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    p0 = pr(a)
    return min(1.0, sum(pr(k) for k in range(lo, hi + 1) if pr(k) <= p0 * (1 + 1e-9)))


def phi(a, b, c, d):
    den = ((a + b) * (c + d) * (a + c) * (b + d)) ** 0.5
    return (a * d - b * c) / den if den else 0.0


def bh(ps):
    """Benjamini-Hochberg; returns q in input order."""
    m = len(ps)
    ordem = sorted(range(m), key=lambda i: ps[i])
    q = [0.0] * m
    menor = 1.0
    for pos in range(m - 1, -1, -1):
        i = ordem[pos]
        menor = min(menor, ps[i] * m / (pos + 1))
        q[i] = min(1.0, menor)
    return q


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--ko", action="append", default=None)
    p.add_argument("--threshold", "--limiar", dest="limiar", type=float, default=80.0,
                   help="completeness %% to call the pathway complete")
    p.add_argument("--rtab"); p.add_argument("--modules", "--modulos", dest="modulos"); p.add_argument("--clades", "--clados", dest="clados")
    a = p.parse_args()
    kos = a.ko or ["K02014"]

    # --- families of the target KOs
    fam_ko = {}
    for h in varrer(os.path.join(a.pan, "paineis"), ["hits_detalhe.txt"]) + \
             varrer(os.path.join(a.pan, "anotacao"), ["kofam.tsv"]):
        with abrir(h) as fh:
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 3 and c[0].strip() == "*" and c[2].strip() in kos:
                    fam_ko[c[1].strip()] = c[2].strip()
    if not fam_ko:
        sys.exit(f"ERROR: no family of {', '.join(kos)} found under {a.pan}")

    # --- Rtab
    rtab = a.rtab
    if not rtab:
        cands = [c for c in varrer(a.pan, ["*Rtab*", "gene_presence_absence.Rtab"])]
        cands.sort(key=lambda c: (-("hq" in os.path.basename(c).lower()),
                                  -("id05" in os.path.basename(c).lower())))
        if not cands:
            sys.exit("ERROR: Rtab not found. Pass --rtab")
        rtab = cands[0]
    with abrir(rtab) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        genomas = cab[1:]
        pres = {}
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if len(c) > 1 and c[0] in fam_ko:
                pres[c[0]] = {g for g, v in zip(genomas, c[1:])
                              if v.strip() not in ("", "0")}
    print(f">> Rtab: {rtab} ({len(genomas)} genomes)")
    print(f">> {len(pres)} families of {', '.join(kos)} in the Rtab")

    # --- completude de modulos
    mod = a.modulos or (varrer(a.pan, ["completude_modulos.tsv"]) or [None])[0]
    if not mod:
        sys.exit("ERROR: completude_modulos.tsv not found. Pass --modulos")
    completo = {}
    with abrir(mod) as fh:
        cabm = fh.readline().rstrip("\n").split("\t")
        gm = cabm[1:]
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if c[0] in VIAS:
                vals = {}
                for g, v in zip(gm, c[1:]):
                    try:
                        vals[g] = float(v)
                    except ValueError:
                        pass
                completo[c[0]] = {g for g, v in vals.items() if v >= a.limiar}
    print(f">> modules: {mod}")

    clados = {}
    cl = a.clados or (varrer(a.pan, ["clados_ml.tsv"]) or [None])[0]
    if cl:
        with abrir(cl) as fh:
            fh.readline()
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 2:
                    clados[c[0].strip()] = c[1].strip()

    uteis = []
    for m, nome in VIAS.items():
        if m not in completo:
            continue
        n = len(completo[m] & set(genomas))
        if 3 <= n <= len(genomas) - 3:
            uteis.append(m)
        else:
            print(f"   {m} ({nome}): complete in {n} of {len(genomas)} - invariant, not testable")
    if not uteis:
        sys.exit("ERROR: no pathway varies enough to test.")
    print()

    linhas, ps = [], []
    for m in uteis:
        tem_via = completo[m] & set(genomas)
        for fam in sorted(pres):
            tem_rec = pres[fam]
            # a = receptor present AND pathway ABSENT (hypothesis: it compensates the loss)
            a_ = len([g for g in genomas if g in tem_rec and g not in tem_via])
            b_ = len([g for g in genomas if g in tem_rec and g in tem_via])
            c_ = len([g for g in genomas if g not in tem_rec and g not in tem_via])
            d_ = len([g for g in genomas if g not in tem_rec and g in tem_via])
            if (a_ + b_) == 0 or (a_ + b_) == len(genomas):
                continue
            pv = fisher(a_, b_, c_, d_)
            linhas.append((m, fam, a_, b_, c_, d_, phi(a_, b_, c_, d_), pv))
            ps.append(pv)
    if not linhas:
        sys.exit("ERROR: no variable family to test.")
    qs = bh(ps)

    print(f"{'via':16} {'familia':28} {'rec+/via-':>9} {'rec+/via+':>9} "
          f"{'phi':>6} {'p':>8} {'q':>8}")
    for (m, fam, a_, b_, c_, d_, ph, pv), q in sorted(
            zip(linhas, qs), key=lambda x: x[1]):
        marca = ""
        if q < 0.05:
            marca = "  <<< candidato" if ph > 0 else "  <<< inverso"
        print(f"{VIAS[m][:16]:16} {fam[:28]:28} {a_:9d} {b_:9d} "
              f"{ph:6.2f} {pv:8.4f} {q:8.4f}{marca}")
    print("\nrec+/via- = genomes with the receptor and WITHOUT the pathway (the hypothesis predicts an excess here)."
          "\nphi > 0 = receptor associated with ABSENCE of the pathway, as the hypothesis predicts."
          "\nphi < 0 = the opposite. q = Benjamini-Hochberg over all tests.")

    if clados:
        print("\n--- distribution by clade ---")
        gr = [c for c in ("C1", "C2") if sum(1 for g in genomas if clados.get(g) == c) >= 3]
        print(f"{'familia':28} " + " ".join(f"{c:>6}" for c in gr))
        for fam in sorted(pres):
            cols = []
            for c in gr:
                tot = [g for g in genomas if clados.get(g) == c]
                cols.append(f"{len([g for g in tot if g in pres[fam]])/len(tot):6.2f}")
            print(f"{fam[:28]:28} " + " ".join(cols))

    saida = os.path.join(a.pan, "paineis", "receptor_auxotrophy.tsv")
    os.makedirs(os.path.dirname(saida), exist_ok=True)
    with open(saida, "w") as fh:
        fh.write("via\tmodulo\tfamilia\trec_sem_via\trec_com_via\tsemrec_sem_via\t"
                 "semrec_com_via\tphi\tp\tq\n")
        for (m, fam, a_, b_, c_, d_, ph, pv), q in zip(linhas, qs):
            fh.write(f"{VIAS[m]}\t{m}\t{fam}\t{a_}\t{b_}\t{c_}\t{d_}\t"
                     f"{ph:.4f}\t{pv:.6f}\t{q:.6f}\n")
    print(f"\n>> {saida}")


if __name__ == "__main__":
    main()
