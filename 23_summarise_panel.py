#!/usr/bin/env python3
"""23_summarise_panel.py - resume a varredura dirigida do 22_panel.sh.

Le a saida '-f detail' do KofamScan, junta as familias ao Rtab e reporta
prevalencia por genoma e por clado. Separa hits acima e abaixo do limiar
adaptativo: KO sem hit nenhum, nem abaixo do limiar, e ausencia com boa
confianca; KO so abaixo do limiar e candidato divergente, nao ausencia.

O parsing nao usa awk de proposito. Em '-f detail' o '*' dos hits acima do
limiar e um campo proprio, e desloca todos os outros - foi o que estragou a
contagem na primeira versao do 18.

Uso:
  python 23_summarise_panel.py pgp
  python 23_summarise_panel.py carbono --pan ~/Pan
  python 23_summarise_panel.py pgp --hits /caminho/hits.txt --rotulos /caminho/rot.tsv
"""
import argparse, os, sys, csv

EVMAX = 1e-10   # teto de E-value para considerar um hit abaixo do limiar


def abrir(caminho):
    """opens text, decompressing if gzipped. Invalid bytes do not kill it."""
    with open(caminho, "rb") as fh:
        magico = fh.read(2)
    if magico == b"\x1f\x8b":
        import gzip
        return gzip.open(caminho, "rt", encoding="utf-8", errors="replace")
    return open(caminho, encoding="utf-8", errors="replace")


def ler_hits(caminho):
    """returns (above, below): dict KO -> set of families."""
    acima, abaixo = {}, {}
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
            marca, fam, ko = c[0].strip(), c[1].strip(), c[2].strip()
            if not fam or not ko.startswith("K"):
                continue
            if marca == "*":
                acima.setdefault(ko, set()).add(fam)
            else:
                try:
                    ev = float(c[5])
                except (ValueError, IndexError):
                    continue
                if ev <= EVMAX:
                    abaixo.setdefault(ko, set()).add(fam)
    return acima, abaixo


def ler_rtab(caminho):
    """returns (genomes, dict family -> set of genomes where it is present)."""
    with abrir(caminho) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        genomas = cab[1:]
        pres = {}
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if len(c) < 2:
                continue
            pres[c[0]] = {g for g, v in zip(genomas, c[1:]) if v.strip() not in ("", "0")}
    return genomas, pres


def ler_clados(caminho):
    cl = {}
    if not os.path.exists(caminho):
        return cl
    with abrir(caminho) as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r, None)
        for linha in r:
            if len(linha) >= 2:
                cl[linha[0].strip()] = linha[1].strip()
    return cl


def _cands(raiz, padroes, prof=6):
    """files under 'raiz' whose name matches a pattern, shallow and deep."""
    import fnmatch
    achados = []
    raiz = os.path.expanduser(raiz)
    for dirpath, dirnames, nomes in os.walk(raiz):
        rel = os.path.relpath(dirpath, raiz)
        if rel != "." and rel.count(os.sep) + 1 > prof:
            dirnames[:] = []
            continue
        dirnames[:] = [d for d in dirnames
                       if not d.startswith(".") and d not in
                       ("tmp", "node_modules", "profiles", "__pycache__")]
        for n in nomes:
            if any(fnmatch.fnmatch(n, pad) for pad in padroes):
                achados.append(os.path.join(dirpath, n))
    return achados


def _ncols(caminho):
    """number of header columns; 0 if the file is not readable."""
    try:
        with abrir(caminho) as fh:
            cab = fh.readline().rstrip("\n")
    except Exception:
        return 0
    if not cab:
        return 0
    n = len(cab.split("\t"))
    if n == 1 and "," in cab:          # matrix.csv do PPanGGOLiN
        n = len(cab.split(","))
    return n


def achar_rtab(explicito, pan):
    """finds the HQ pangenome Rtab. Prefers a name with hq+id05 and ~49 columns."""
    if explicito:
        if not os.path.exists(explicito):
            sys.exit(f"ERROR: --rtab {explicito} does not exist")
        return explicito
    pads = ["*Rtab*", "gene_presence_absence.Rtab", "*presence_absence*.Rtab"]
    vistos, cands = set(), []
    for raiz in (pan, os.path.expanduser("~")):
        for c in _cands(raiz, pads):
            rc = os.path.realpath(c)
            if rc not in vistos:
                vistos.add(rc)
                cands.append(c)
        if cands and raiz == pan:
            break
    if not cands:
        sys.exit("ERROR: no file matching *Rtab* found under "
                 f"{pan} nem sob {os.path.expanduser('~')}.\n"
                 "       Pass --rtab /path/to/Rtab")

    cands = [c for c in cands if _ncols(c) > 1]
    if not cands:
        sys.exit("ERROR: found *Rtab* files but none readable as a table.\n"
                 "       Pass --rtab /path/to/Rtab")

    def nota(c):
        b = os.path.basename(c).lower()
        n = _ncols(c)
        return (("hq" in b) + ("id05" in b) + ("05" in b),
                1 if 40 <= n <= 60 else 0, n)

    cands.sort(key=nota, reverse=True)
    melhor = cands[0]
    if len(cands) > 1:
        print(">> candidate Rtab files found:")
        for c in cands[:6]:
            print(f"     {c}  ({_ncols(c)-1} genomes)")
    print(f">> using Rtab: {melhor}  ({_ncols(melhor)-1} genomes)")
    return melhor


def achar_clados(explicito, pan):
    if explicito:
        return explicito
    for raiz in (pan, os.path.expanduser("~")):
        c = _cands(raiz, ["clados_ml.tsv", "clados.tsv"])
        if c:
            c.sort(key=lambda x: 0 if "clados_ml" in os.path.basename(x) else 1)
            print(f">> using clades: {c[0]}")
            return c[0]
    print("   WARNING: clados_ml.tsv not found; per-clade prevalence will be empty")
    return os.path.join(pan, "clados_ml.tsv")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("painel", help="panel name: the folder "
                   "paineis/<panel>/ containing hits_detalhe.txt")
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--hits"); p.add_argument("--labels", "--rotulos", dest="rotulos")
    p.add_argument("--rtab"); p.add_argument("--clades", "--clados", dest="clados")
    p.add_argument("--min-prev", type=float, default=0.0)
    a = p.parse_args()

    base = os.path.join(a.pan, "paineis", a.painel)
    hits = a.hits or os.path.join(base, "hits_detalhe.txt")
    rots = a.rotulos or os.path.join(base, "rotulos.tsv")
    if not os.path.exists(hits):
        sys.exit(f"ERROR: hits_detalhe.txt not found at {hits}")
    rtab = achar_rtab(a.rtab, a.pan)
    clad = achar_clados(a.clados, a.pan)

    rotulo = {}
    if os.path.exists(rots):
        with open(rots) as fh:
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 2:
                    rotulo[c[0]] = c[1]

    acima, abaixo = ler_hits(hits)
    genomas, pres = ler_rtab(rtab)
    clados = ler_clados(clad)
    ng = len(genomas)
    if not ng:
        sys.exit("ERROR: Rtab has no genome columns")

    grandes = [c for c in ("C1", "C2", "C3") if sum(1 for g in genomas if clados.get(g) == c) >= 3]
    tam = {c: sum(1 for g in genomas if clados.get(g) == c) for c in grandes}

    print(f">> {ng} genomes in the Rtab; clades used: "
          + (", ".join(f"{c} (n={tam[c]})" for c in grandes) or "nenhum"))
    orfas = sum(1 for f in set().union(*acima.values()) if f not in pres) if acima else 0
    if orfas:
        print(f"   WARNING: {orfas} families with a hit are absent from the Rtab (different sets?)")
    print()

    todos_ko = [k for k in rotulo] or sorted(set(acima) | set(abaixo))
    linhas, ausentes, so_abaixo = [], [], []

    for ko in todos_ko:
        fams = sorted(acima.get(ko, ()))
        nfab = len(abaixo.get(ko, ()))
        if not fams:
            (so_abaixo if nfab else ausentes).append((ko, rotulo.get(ko, ""), nfab))
            continue
        gens = set()
        for f in fams:
            gens |= pres.get(f, set())
        prev = len(gens) / ng
        if prev < a.min_prev:
            continue
        pc = {}
        for c in grandes:
            n = sum(1 for g in gens if clados.get(g) == c)
            pc[c] = n / tam[c] if tam[c] else float("nan")
        # copies per genome: how many families of this KO each genome carries.
        # Prevalence is a union over families and says nothing about copy
        # number; without this one cannot speak of an expanded repertoire.
        cont = [sum(1 for f in fams if g in pres.get(f, ())) for g in genomas]
        pos = sorted(c for c in cont if c > 0)
        med = (pos[len(pos) // 2] if len(pos) % 2 else
               (pos[len(pos) // 2 - 1] + pos[len(pos) // 2]) / 2) if pos else 0
        linhas.append((ko, rotulo.get(ko, ""), len(fams), len(gens), prev, pc,
                       med, min(pos) if pos else 0, max(pos) if pos else 0, nfab))

    linhas.sort(key=lambda x: -x[4])

    cab = (["KO", "anotacao", "fam", "gen", "prev"]
           + [f"prev_{c}" for c in grandes]
           + ["cp_med", "cp_min", "cp_max", "fam_abaixo"])
    print("\t".join(cab))
    for ko, rot, nf, ngen, prev, pc, med, mn, mx, nfab in linhas:
        print("\t".join([ko, rot, str(nf), str(ngen), f"{prev:.3f}"]
                        + [f"{pc[c]:.3f}" for c in grandes]
                        + [f"{med:g}", str(mn), str(mx), str(nfab)]))
    print("\ncp_med/min/max = families of this KO per genome, among those that have it."
          "\nA high 'fam' with cp_med ~1 means a fragmented family or divergent alleles,"
          "\nnao expansao de repertorio.")

    os.makedirs(base, exist_ok=True)
    saida = os.path.join(base, "resumo.tsv")
    with open(saida, "w") as fh:
        fh.write("\t".join(cab) + "\n")
        for ko, rot, nf, ngen, prev, pc, med, mn, mx, nfab in linhas:
            fh.write("\t".join([ko, rot, str(nf), str(ngen), f"{prev:.4f}"]
                               + [f"{pc[c]:.4f}" for c in grandes]
                               + [f"{med:g}", str(mn), str(mx), str(nfab)]) + "\n")

    if so_abaixo:
        print("\nBELOW THRESHOLD ONLY (divergent candidate, not an absence):")
        for ko, rot, nfab in so_abaixo:
            print(f"  {ko}  {rot}  ({nfab} families, E <= {EVMAX:g})")
    if ausentes:
        print("\nNO HIT AT ALL (confident absence):")
        for ko, rot, _ in ausentes:
            print(f"  {ko}  {rot}")

    print(f"\n>> {saida}")


if __name__ == "__main__":
    main()
