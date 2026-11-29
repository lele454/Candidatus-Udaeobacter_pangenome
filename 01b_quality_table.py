#!/usr/bin/env python3
"""Auxiliar do 01_download_qc.sh.
  listas : acc_todos.txt / acc_gtdb.txt / acc_extra_ncbi.txt
  final  : tabela_qualidade.tsv, lista_MQ70.txt, lista_HQ.txt, duplicatas.tsv
"""
import argparse, os, re
import pandas as pd

ANI_DUP, AF_DUP = 99.9, 90.0   # mesmo MAG depositado duas vezes (ex.: GCA e GCF, rebinning)


def nucleo(acc):  # GB_GCA_012345678.1 / GCF_012345678.2 -> 012345678
    m = re.search(r"GC[AF]_(\d{9})", str(acc))
    return m.group(1) if m else None


def limpa(acc):
    return re.sub(r"^(RS_|GB_)", "", str(acc))


def ler_ncbi(path):
    if not path or not os.path.exists(path):
        return pd.DataFrame(columns=["acc"])
    n = pd.read_csv(path, sep="\t", dtype=str)
    n = n.rename(columns={n.columns[0]: "acc"})
    return n


def listas(a):
    g = pd.read_csv(a.gtdb, sep="\t", dtype=str)
    gacc = [limpa(x) for x in g.accession]
    vistos = {nucleo(x) for x in gacc}
    n = ler_ncbi(a.ncbi)
    # between GCA/GCF of the same assembly, keep only one (the first)
    extra = []
    for x in n.acc:
        k = nucleo(x)
        if k and k not in vistos:
            extra.append(x); vistos.add(k)
    os.makedirs(a.out, exist_ok=True)
    for nome, l in [("acc_gtdb", gacc), ("acc_extra_ncbi", extra), ("acc_todos", gacc + extra)]:
        with open(os.path.join(a.out, nome + ".txt"), "w") as fh:
            fh.write("\n".join(l) + ("\n" if l else ""))
    print(f">> GTDB: {len(gacc)} | NCBI-only extras: {len(extra)} | total: {len(gacc)+len(extra)}")
    if extra:
        print("   extras have no GTDB classification: run GTDB-Tk on them before the pangenome")


def final(a):
    q = pd.read_csv(os.path.join(a.out, "checkm2", "quality_report.tsv"), sep="\t")
    q = q.rename(columns={"Name": "acc", "Completeness": "comp", "Contamination": "cont"})
    q["score"] = q.comp - 5 * q.cont
    g = pd.read_csv(a.gtdb, sep="\t", dtype=str)
    g["acc_nucleo"] = g.accession.map(nucleo)
    keep = [c for c in ["acc_nucleo", "accession", "gtdb_taxonomy", "especie",
                        "ncbi_isolation_source", "ncbi_country",
                        "checkm2_completeness", "checkm2_contamination"] if c in g]
    q["acc_nucleo"] = q.acc.map(nucleo)
    t = q.merge(g[keep], on="acc_nucleo", how="left")
    t["origem"] = t.accession.notna().map({True: "GTDB", False: "so_NCBI"})
    acf = os.path.join(a.out, "acc_extra_aceitos.txt")
    if os.path.exists(acf):  # NCBI extras enter only if validated by 01d (AAI/ANI)
        aceitos = {l.strip() for l in open(acf) if l.strip()}
        fora = (t.origem == "so_NCBI") & ~t.acc.isin(aceitos)
        print(f">> NCBI extras discarded (not validated as Udaeobacter): {int(fora.sum())}")
        t = t[~fora].copy()
    else:
        print(">> WARNING: no acc_extra_aceitos.txt; NCBI extras included without validation (run 01d)")

    # duplicatas: ANI>=99.9 e AF>=90 nos dois sentidos -> fica o de maior score
    dup = set(); pares = []
    e = os.path.join(a.out, "skani_triangle.tsv")
    if os.path.exists(e) and os.path.getsize(e):
        s = pd.read_csv(e, sep="\t")
        s["r"] = s.Ref_file.map(lambda p: os.path.basename(p).removesuffix(".fna"))
        s["qy"] = s.Query_file.map(lambda p: os.path.basename(p).removesuffix(".fna"))
        s = s[(s.ANI >= ANI_DUP) & (s.Align_fraction_ref >= AF_DUP) & (s.Align_fraction_query >= AF_DUP)]
        sc = dict(zip(t.acc, t.score))
        for r, qy, ani in zip(s.r, s.qy, s.ANI):
            perde = r if sc.get(r, -1e9) < sc.get(qy, -1e9) else qy
            dup.add(perde); pares.append((r, qy, ani, perde))
    pd.DataFrame(pares, columns=["g1", "g2", "ANI", "removido"]).to_csv(
        os.path.join(a.out, "duplicatas.tsv"), sep="\t", index=False)

    t["duplicata"] = t.acc.isin(dup)
    t["MQ70"] = (t.comp >= 70) & (t.cont <= 10) & ~t.duplicata
    t["HQ"] = (t.comp >= 90) & (t.cont <= 5) & ~t.duplicata
    t.sort_values("score", ascending=False).to_csv(
        os.path.join(a.out, "tabela_qualidade.tsv"), sep="\t", index=False)
    for col in ["MQ70", "HQ"]:
        with open(os.path.join(a.out, f"lista_{col}.txt"), "w") as fh:
            fh.write("\n".join(t.loc[t[col], "acc"]) + "\n")

    print(f"Genomes assessed: {len(t)}  (GTDB {int((t.origem=='GTDB').sum())}, "
          f"NCBI only {int((t.origem=='so_NCBI').sum())})")
    print(f"Duplicatas removidas: {len(dup)}")
    for col in ["MQ70", "HQ"]:
        sub = t[t[col]]
        print(f"{col}: {len(sub)} genomes | GTDB {int((sub.origem=='GTDB').sum())} | "
              f"GTDB species {sub.especie.nunique()} | "
              f"median size {sub.Genome_Size.median()/1e6:.2f} Mb | "
              f"median completeness {sub.comp.median():.1f}%")
    if "ncbi_isolation_source" in t:
        print("\nFontes de isolamento (MQ70, top 10):")
        print(t[t.MQ70].ncbi_isolation_source.fillna("NA").str.lower()
              .value_counts().head(10).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("modo", choices=["listas", "final"])
    ap.add_argument("--gtdb", required=True)
    ap.add_argument("--ncbi")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    listas(a) if a.modo == "listas" else final(a)
