#!/usr/bin/env python3
"""
AAI with DIAMOND, using the proteins CheckM2 already predicted (replaces EzAAI).

Gera udaeobacter/aai/ref_vs_ref.tsv e extra_vs_ref.tsv no mesmo formato do EzAAI,
so that 01d_decide_extras.py runs unchanged.

AAI = mean identity of reciprocal-best-hit (RBH) pairs between two genomes.
Per-protein-pair filters: e-value <= 1e-5, identity >= 30%, coverage >= 50%
of the shorter of the two lengths; a genome pair needs >= 20 RBH.

Usage (from the Pan folder):
  python3 01e_aai_diamond.py [--threads 4] [--ref-n 40] [--diamond "micromamba run -n checkm2 diamond"]
"""
import argparse, glob, os, re, subprocess, sys
import pandas as pd

U = "udaeobacter"
AAI_DIR = f"{U}/aai"
PROT = f"{U}/checkm2/protein_files"
COLS = ["q", "s", "pident", "alen", "qlen", "slen", "evalue", "bits"]


def sh(cmd, log):
    with open(log, "ab") as fh:
        r = subprocess.run(cmd, shell=True, stdout=fh, stderr=fh)
    if r.returncode:
        sys.exit(f"ERROR in command:\n  {cmd}\nSee {log}")


def mapa_proteinas():
    """accession -> caminho do .faa do CheckM2"""
    m = {}
    for p in glob.glob(f"{PROT}/*"):
        b = os.path.basename(p)
        mt = re.match(r"(GC[AF]_\d+\.\d+)", b)
        if mt and b.endswith((".faa", ".fa", ".fasta", ".protein.faa")):
            m[mt.group(1)] = p
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ref-n", type=int, default=40)
    ap.add_argument("--diamond", default=None, help="diamond command")
    ap.add_argument("--min-rbh", type=int, default=20)
    a = ap.parse_args()
    os.makedirs(AAI_DIR, exist_ok=True)
    log = "logs/01e_diamond.log"
    os.makedirs("logs", exist_ok=True)

    dmd = a.diamond
    if not dmd:
        for c in ["diamond", "micromamba run -n checkm2 diamond", "conda run -n checkm2 diamond"]:
            if subprocess.run(f"{c} --version", shell=True, capture_output=True).returncode == 0:
                dmd = c; break
    if not dmd:
        sys.exit("diamond not found. Pass --diamond \"<command>\" "
                 "(e.g. 'micromamba run -n checkm2 diamond').")
    print(f">> diamond: {dmd}")

    prot = mapa_proteinas()
    if not prot:
        sys.exit(f"No .faa in {PROT}. Did CheckM2 store the proteins elsewhere?")

    # same lists as 01d: sampled references (seed 42) and MQ70 extras
    q = pd.read_csv(f"{U}/checkm2/quality_report.tsv", sep="\t")
    ok = set(q.loc[(q.Completeness >= 70) & (q.Contamination <= 10), "Name"])
    gtdb = [l.strip() for l in open(f"{U}/acc_gtdb.txt") if l.strip() and l.strip() in ok]
    refs = sorted(pd.Series(gtdb).sample(min(a.ref_n, len(gtdb)), random_state=42))
    extras = [l.strip() for l in open(f"{U}/acc_extra_manter.txt") if l.strip() and l.strip() in ok]
    falta = [g for g in refs + extras if g not in prot]
    if falta:
        print(f">> WARNING: no .faa for {len(falta)} genomes; they will be ignored")
        refs = [g for g in refs if g in prot]; extras = [g for g in extras if g in prot]
    open(f"{AAI_DIR}/refs_usadas.txt", "w").write("\n".join(refs) + "\n")
    open(f"{AAI_DIR}/extras_testar.txt", "w").write("\n".join(extras) + "\n")
    todos = refs + extras
    print(f">> {len(refs)} references + {len(extras)} extras = {len(todos)} genomes")

    # single FASTA, header <accession>|<protein id>
    comb = f"{AAI_DIR}/todas_proteinas.faa"
    if not os.path.exists(comb) or os.path.getsize(comb) == 0:
        print(">> concatenating proteins...")
        n = 0
        with open(comb, "w") as out:
            for g in todos:
                for linha in open(prot[g]):
                    if linha.startswith(">"):
                        out.write(f">{g}|{linha[1:].split()[0]}\n"); n += 1
                    else:
                        # Writing the raw line propagates a .faa that ends without a
                        # newline: the next header is glued onto the end of the last
                        # sequence and a ">" appears inside it. diamond does not
                        # complain about this, it hangs at "Loading sequences". Normalising
                        # here makes the gluing impossible.
                        seq = linha.strip()
                        if seq:
                            out.write(seq + "\n")
        print(f"   {n} proteins")
    db = f"{AAI_DIR}/todas.dmnd"
    if not os.path.exists(db):
        print(">> diamond makedb...")
        sh(f'{dmd} makedb --in "{comb}" -d "{AAI_DIR}/todas" --threads {a.threads}', log)

    # search genome by genome, to keep memory low and show progress
    # only the reduced table (best hit per target genome) is kept for each genome;
    # the raw diamond output is deleted so it does not take several GB
    best = []
    for i, g in enumerate(todos, 1):
        red = f"{AAI_DIR}/bh_{g}.tsv.gz"
        if not os.path.exists(red):
            bruto = f"{AAI_DIR}/.hits_{g}.tsv"
            print(f"\r   diamond {i}/{len(todos)} ({g})      ", end="", flush=True)
            sh(f'{dmd} blastp -q "{prot[g]}" -d "{AAI_DIR}/todas" -o "{bruto}" '
               f'--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore '
               f'--max-target-seqs 200 --evalue 1e-5 --threads {a.threads} --quiet', log)
            d = pd.read_csv(bruto, sep="\t", names=COLS)
            os.remove(bruto)
            if not d.empty:
                d["sg"] = d.s.str.split("|").str[0]
                d = d[(d.pident >= 30) &
                      (d.alen >= 0.5 * d[["qlen", "slen"]].min(axis=1)) & (d.sg != g)]
                d = d.sort_values("bits").groupby(["q", "sg"], observed=True).tail(1)
                d["s"] = d.s.str.rsplit("|", n=1).str[-1]   # protein id, without the genome
                d = d.assign(qg=g)[["qg", "q", "sg", "s", "pident"]]
            else:
                d = pd.DataFrame(columns=["qg", "q", "sg", "s", "pident"])
            d.to_csv(red, sep="\t", index=False)
        d = pd.read_csv(red, sep="\t")
        if len(d):
            d["s"] = d.s.astype(str).str.rsplit("|", n=1).str[-1]  # idempotent
            best.append(d)
    print(f"\r   diamond {len(todos)}/{len(todos)} done{' ' * 20}")

    b = pd.concat(best, ignore_index=True)
    b["pident"] = b.pident.astype("float32")
    print(f">> {len(b)} best hits; computing pairwise RBH...")

    # pairwise RBH: the best of q in B is s, and the best of s in A is q.
    # Done per genome pair to keep memory use low.
    grupos = {k: v for k, v in b.groupby(["qg", "sg"], observed=True)}
    linhas = []
    for n, (A, B) in enumerate(((x, y) for i, x in enumerate(todos) for y in todos[i + 1:]), 1):
        x, y = grupos.get((A, B)), grupos.get((B, A))
        if x is None or y is None:
            continue
        m = x.merge(y, left_on=["q", "s"], right_on=["s", "q"], suffixes=("_x", "_y"))
        if len(m) >= a.min_rbh:
            v = float((m.pident_x + m.pident_y).mean() / 2)
            linhas += [(A, B, v, len(m)), (B, A, v, len(m))]   # both orientations
    par = pd.DataFrame(linhas, columns=["qg", "sg", "mean", "size"])
    print(f">> {len(par) // 2} genome pairs with >= {a.min_rbh} RBH")

    sref, sext = set(refs), set(extras)
    def grava(sel, nome):
        t = par[sel].rename(columns={"qg": "Label 1", "sg": "Label 2", "mean": "AAI"})
        t = t.assign(**{"ID 1": t["Label 1"], "ID 2": t["Label 2"]})
        t[["ID 1", "ID 2", "Label 1", "Label 2", "AAI"]].to_csv(
            f"{AAI_DIR}/{nome}", sep="\t", index=False)
        print(f"   {AAI_DIR}/{nome}: {len(t)} pairs")
    grava(par.qg.isin(sref) & par.sg.isin(sref), "ref_vs_ref.tsv")
    grava(par.qg.isin(sext) & par.sg.isin(sref), "extra_vs_ref.tsv")
    print("\nNow run:  python3 01d_decide_extras.py | tee logs/01d_decision.log")


if __name__ == "__main__":
    main()
