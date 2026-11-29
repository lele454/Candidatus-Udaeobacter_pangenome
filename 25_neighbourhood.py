#!/usr/bin/env python3
"""25_neighbourhood.py - what does the amidase keep company with?

A amidase de muramoil esta em 5 copias por genoma e majoritariamente
exported, but "expanded for what" is not settled by localisation: a Sec signal
em Gram-negativo leva ao periplasma, que e onde atuam tambem as amidases de
manutencao da propria parede. O que separa as leituras e a companhia.

Se os genes da amidase ficam ao lado de receptor dependente de TonB ou de
transportador, e um sistema de captacao coeso. Se ficam ao lado de maquinaria
de divisao e de sintese de parede, e manutencao.

Adjacencia vem da numeracao dos CDS, o mesmo recurso que recuperou a
subunidade grande da hidrogenase. Comparamos o observado contra o esperado
por acaso dada a densidade de cada KO no genoma, porque sem isso 'ficou perto'
nao quer dizer nada.

Uso:
  python 25_neighbourhood.py
  python 25_neighbourhood.py --alvo K01448 --janela 5
  python 25_neighbourhood.py --mapa /caminho/gene_families.tsv
"""
import argparse, fnmatch, os, re, sys
from collections import defaultdict

GENE = re.compile(r"^(.*?)_CDS_(\d+)$")


def abrir(c):
    with open(c, "rb") as fh:
        m = fh.read(2)
    if m == b"\x1f\x8b":
        import gzip
        return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def varrer(raiz, padroes, prof=6):
    saida = []
    raiz = os.path.expanduser(raiz)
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


def ler_kos(pan):
    """family -> KO and KO -> label, from every panel plus the general annotation."""
    fam_ko, rot = {}, {}
    hits = varrer(os.path.join(pan, "paineis"), ["hits_detalhe.txt"])
    hits += varrer(os.path.join(pan, "anotacao"), ["kofam.tsv"])
    hits += varrer(os.path.join(pan, "verificacao"), ["hits_detalhe.txt"])
    for h in hits:
        with abrir(h) as fh:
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
                if c[0].strip() == "*" and c[2].strip().startswith("K"):
                    fam_ko[c[1].strip()] = c[2].strip()
    for r in varrer(os.path.join(pan, "paineis"), ["rotulos.tsv"]):
        with abrir(r) as fh:
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) >= 2:
                    rot.setdefault(c[0], c[1])
    return fam_ko, rot, sorted(set(hits))


def ler_mapa(caminho):
    """family -> list of genes. Accepts gene_families.tsv or matrix.csv."""
    pares = []
    base = os.path.basename(caminho).lower()
    with abrir(caminho) as fh:
        if base.endswith(".csv") or "matrix" in base:
            import csv
            r = csv.reader(fh)
            cab = next(r, None)
            if not cab:
                return pares
            # genome columns: everything after the fixed Roary-format columns
            ini = 14 if len(cab) > 14 else 1
            for linha in r:
                if not linha:
                    continue
                fam = linha[0].strip().strip('"')
                for cel in linha[ini:]:
                    for g in re.split(r"[\s;,]+", cel.strip().strip('"')):
                        if GENE.match(g):
                            pares.append((fam, g))
        else:
            for linha in fh:
                c = linha.rstrip("\n").split("\t")
                if len(c) < 2:
                    continue
                if c[0].lower() in ("family", "familia", "#family"):
                    continue
                fam, g = c[0].strip(), c[1].strip()
                if GENE.match(g):
                    pares.append((fam, g))
    return pares


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--map", "--mapa", dest="mapa")
    p.add_argument("--target", "--alvo", dest="alvo", action="append", default=None,
                   help="KO alvo; repetivel. Padrao: K01448 e K02014")
    p.add_argument("--window", "--janela", dest="janela", type=int, default=5, help="CDS on each side")
    p.add_argument("--show", "--mostrar", dest="mostrar", type=int, default=12, help="agrupamentos a listar")
    a = p.parse_args()
    alvos = a.alvo or ["K01448", "K02014"]

    fam_ko, rot, usados = ler_kos(a.pan)
    if not fam_ko:
        sys.exit(f"ERROR: no family with a KO found under {a.pan}. "
                 "Run 22_panel.sh first.")
    print(f">> {len(fam_ko)} families with a KO, from {len(usados)} annotation files")

    mapa = a.mapa
    if not mapa:
        cands = varrer(a.pan, ["gene_families.tsv", "matrix.csv",
                               "gene_presence_absence.csv"])
        # prefere o pangenoma hq_id05
        cands.sort(key=lambda c: (0 if "hq_id05" in c else 1,
                                  0 if "families" in os.path.basename(c) else 1))
        if not cands:
            sys.exit("ERROR: neither gene_families.tsv nor matrix.csv found.\n"
                     "       Produce one with: ppanggolin write -p pangenoma/hq_id05/pangenome.h5 \\\n"
                     "                   --families_tsv --output pangenoma/hq_id05/flat\n"
                     "       or pass --mapa /path/file")
        if len(cands) > 1:
            print(">> candidate family->gene maps:")
            for c in cands[:5]:
                print(f"     {c}")
        mapa = cands[0]
    pares = ler_mapa(mapa)
    if not pares:
        sys.exit(f"ERROR: could not read family->gene pairs from {mapa}")
    print(f">> map: {mapa} ({len(pares)} genes)")

    # genome -> {CDS number: (gene, family, ko)}
    genomas = defaultdict(dict)
    for fam, g in pares:
        m = GENE.match(g)
        if not m:
            continue
        gen, n = m.group(1), int(m.group(2))
        genomas[gen][n] = (g, fam, fam_ko.get(fam, ""))
    ng = len(genomas)
    tot = sum(len(v) for v in genomas.values())
    print(f">> {ng} genomes, {tot} genes mapped")

    # is CDS numbering global per genome? if it restarts per contig,
    # adjacencia numerica atravessa fronteira e o resultado fica otimista.
    folgas = [max(v) - len(v) for v in genomas.values() if v]
    if folgas:
        med = sorted(folgas)[len(folgas) // 2]
        print(f">> median gap between highest CDS number and genes mapped: {med}")
        if med > 0.2 * (tot / max(ng, 1)):
            print("   WARNING: large gap. Numbering may restart per contig,"
                  "\n   e adjacencia numerica pode atravessar fronteira de contig.")

    obs = defaultdict(int)       # KO vizinho -> contagem observada
    esp = defaultdict(float)     # KO vizinho -> esperado por acaso
    n_alvo = 0
    exemplos = []

    for gen, genes in genomas.items():
        nums = sorted(genes)
        if not nums:
            continue
        dens = defaultdict(int)
        for n in nums:
            if genes[n][2]:
                dens[genes[n][2]] += 1
        L = len(nums)
        pos = {n: i for i, n in enumerate(nums)}
        for n in nums:
            if genes[n][2] not in alvos:
                continue
            n_alvo += 1
            i = pos[n]
            viz = [genes[nums[j]] for j in range(max(0, i - a.janela),
                                                 min(L, i + a.janela + 1))
                   if j != i]
            anot = [(v[2], v[0]) for v in viz if v[2]]
            for ko, _ in anot:
                obs[ko] += 1
            for ko, c in dens.items():
                esp[ko] += min(2 * a.janela, L - 1) * c / max(L - 1, 1)
            if anot:
                exemplos.append((gen, genes[n][0], genes[n][2], anot))

    if not n_alvo:
        sys.exit("ERROR: no gene of the target KOs (" + ", ".join(alvos) +
                 ") was found in the map.")
    print(f">> {n_alvo} genes alvo ({', '.join(alvos)}), janela +/-{a.janela} CDS\n")

    print(f"{'KO':8} {'anotacao':40} {'obs':>5} {'esp':>7} {'obs/esp':>8}")
    for ko in sorted(obs, key=lambda k: -(obs[k] / max(esp[k], 1e-9))):
        if obs[ko] < 2:
            continue
        r = obs[ko] / esp[ko] if esp[ko] > 0 else float("inf")
        marca = "  <<<" if r >= 3 and obs[ko] >= 5 else ""
        print(f"{ko:8} {rot.get(ko, '')[:40]:40} {obs[ko]:5d} {esp[ko]:7.1f} "
              f"{r:8.1f}{marca}")
    print("\nobs = times the KO appears in the window of a target gene."
          "\nesp = expected by chance, given the density of that KO in the genome."
          "\nobs/esp near 1 = no association; high = real clustering.")

    if exemplos:
        print(f"\n--- agrupamentos (primeiros {a.mostrar}) ---")
        for gen, g, ko, anot in exemplos[:a.mostrar]:
            viz = ", ".join(f"{k}" for k, _ in anot)
            print(f"  {g}  [{ko}]  vizinhos: {viz}")

    saida = os.path.join(a.pan, "paineis", "neighbourhood.tsv")
    os.makedirs(os.path.dirname(saida), exist_ok=True)
    with open(saida, "w") as fh:
        fh.write("KO_vizinho\tanotacao\tobservado\tesperado\trazao\n")
        for ko in sorted(obs, key=lambda k: -obs[k]):
            r = obs[ko] / esp[ko] if esp[ko] > 0 else ""
            fh.write(f"{ko}\t{rot.get(ko,'')}\t{obs[ko]}\t{esp[ko]:.2f}\t"
                     f"{r if r == '' else format(r, '.3f')}\n")
    print(f"\n>> {saida}")


if __name__ == "__main__":
    main()
