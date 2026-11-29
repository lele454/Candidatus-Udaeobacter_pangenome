#!/usr/bin/env python3
"""
Viabilidade de pangenoma: Ca. Udaeobacter, Ca. Methylomirabilis, Eremiobacterota/Vulcanimicrobiota.

Fontes:
  1) GTDB metadata (bac120_metadata) -> CheckM2, species cluster, NCBI category
  2) NCBI datasets CLI (opcional) -> genomas depositados depois do release do GTDB

Uso:
  python3 00_feasibility.py                  # release 226 (default)
  python3 00_feasibility.py --release 232    # if a newer release exists
  python3 viabilidade_pangenoma.py --sem-ncbi       # pula o datasets CLI

Requisitos: pandas; para a parte NCBI, `datasets` e `dataformat`
  (conda install -c conda-forge ncbi-datasets-cli)
Outputs in ./viabilidade/: resumo.tsv, <group>_genomas.tsv, eremio_por_genero.tsv, <group>_ncbi.tsv
"""
import argparse, gzip, os, shutil, subprocess, sys, urllib.request
import pandas as pd

GRUPOS = {
    # name: (GTDB taxonomy patterns, NCBI taxon names)
    "Udaeobacter":     (["g__Udaeobacter;", "g__AV55;"], ["Candidatus Udaeobacter"]),
    "Methylomirabilis": (["g__Methylomirabilis;"], ["Candidatus Methylomirabilis"]),
    "Eremiobacterota": (["p__Eremiobacterota;", "p__Vulcanimicrobiota;"],
                        ["Vulcanimicrobiota", "Candidatus Eremiobacterota",
                         "Candidatus Eremiobacteraeota"]),
}
COLS = ["accession", "gtdb_taxonomy", "checkm2_completeness", "checkm2_contamination",
        "genome_size", "contig_count", "n50_contigs", "ncbi_genome_category",
        "gtdb_genome_representative", "gtdb_representative", "ncbi_isolation_source",
        "ncbi_country", "ncbi_assembly_level"]


def baixar_metadata(rel, outdir):
    fn = f"bac120_metadata_r{rel}.tsv.gz"
    path = os.path.join(outdir, fn)
    if os.path.exists(path):
        try:  # valida o gzip inteiro; se truncado, apaga e baixa de novo
            with gzip.open(path, "rb") as fh:
                while fh.read(1 << 24):
                    pass
            return path
        except (EOFError, OSError):
            print(f"{fn} truncado/corrompido; baixando de novo", file=sys.stderr)
            os.remove(path)
    url = f"https://data.gtdb.ecogenomic.org/releases/release{rel}/{rel}.0/{fn}"
    print(f"Baixando {url} (~centenas de MB)...", file=sys.stderr)
    if shutil.which("wget"):  # com progresso e retomada
        subprocess.run(["wget", "-c", "-O", path + ".part", url], check=True)
    else:
        urllib.request.urlretrieve(url, path + ".part")
    os.replace(path + ".part", path)  # becomes the final file only if the download finished
    return path


def filtrar_gtdb(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    usar = [c for c in COLS if c in header]
    padroes = [p for pads, _ in GRUPOS.values() for p in pads]
    partes = []
    for ch in pd.read_csv(path, sep="\t", usecols=usar, chunksize=100_000,
                          low_memory=False, dtype=str):
        m = ch["gtdb_taxonomy"].str.contains("|".join(padroes), regex=True, na=False)
        if m.any():
            partes.append(ch[m])
    df = pd.concat(partes) if partes else pd.DataFrame(columns=usar)
    for c in ["checkm2_completeness", "checkm2_contamination", "genome_size",
              "contig_count", "n50_contigs"]:
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    tax = df["gtdb_taxonomy"].str.split(";", expand=True)
    df["genero"] = tax[5].str.replace("g__", "", regex=False)
    df["especie"] = tax[6].str.replace("s__", "", regex=False)
    df["HQ"] = (df.checkm2_completeness >= 90) & (df.checkm2_contamination <= 5)
    df["MQ70"] = (df.checkm2_completeness >= 70) & (df.checkm2_contamination <= 10)
    return df


def resumir(nome, d):
    hq = d[d.HQ]
    sp_hq = hq.groupby("especie").size()
    return {
        "grupo": nome,
        "genomas_total": len(d),
        "isolados": int((d.get("ncbi_genome_category", pd.Series(dtype=str))
                         .fillna("").str.contains("none|isolate", case=False)).sum())
                    if "ncbi_genome_category" in d else "NA",
        "MQ70_(>=70/<=10)": int(d.MQ70.sum()),
        "HQ_(>=90/<=5)": int(d.HQ.sum()),
        "especies_GTDB": d.especie.nunique(),
        "generos_GTDB": d.genero.nunique(),
        "especies_com_>=5_HQ": int((sp_hq >= 5).sum()),
        "max_HQ_numa_especie": int(sp_hq.max()) if len(sp_hq) else 0,
        "tamanho_mediano_Mb_HQ": round(hq.genome_size.median() / 1e6, 2) if len(hq) else "NA",
    }


def ncbi(nome, taxons, outdir):
    if not shutil.which("datasets") or not shutil.which("dataformat"):
        print("  datasets/dataformat not found; skipping NCBI", file=sys.stderr)
        return None
    campos = ("accession,organism-name,assminfo-level,assminfo-release-date,"
              "checkm-completeness,checkm-contamination,assmstats-total-sequence-len,"
              "assmstats-contig-n50")
    for t in taxons:
        cmd = (f'datasets summary genome taxon "{t}" --as-json-lines | '
               f'dataformat tsv genome --fields {campos}')
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.count("\n") > 1:
            out = os.path.join(outdir, f"{nome}_ncbi.tsv")
            open(out, "w").write(r.stdout)
            n = r.stdout.count("\n") - 1
            print(f"  NCBI '{t}': {n} assemblies -> {out}", file=sys.stderr)
            return n
    print(f"  NCBI: none of the names {taxons} returned genomes", file=sys.stderr)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", default="226")
    ap.add_argument("--sem-ncbi", action="store_true")
    ap.add_argument("--outdir", default="viabilidade")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    df = filtrar_gtdb(baixar_metadata(a.release, a.outdir))
    linhas = []
    for nome, (pads, taxons) in GRUPOS.items():
        d = df[df.gtdb_taxonomy.str.contains("|".join(pads), regex=True)]
        d.to_csv(os.path.join(a.outdir, f"{nome}_genomas.tsv"), sep="\t", index=False)
        lin = resumir(nome, d)
        lin["NCBI_assemblies"] = "NA" if a.sem_ncbi else ncbi(nome, taxons, a.outdir)
        linhas.append(lin)
        if nome == "Eremiobacterota" and len(d):
            g = (d.groupby("genero")
                   .agg(genomas=("accession", "size"), HQ=("HQ", "sum"),
                        MQ70=("MQ70", "sum"), especies=("especie", "nunique"))
                   .sort_values("HQ", ascending=False))
            g.to_csv(os.path.join(a.outdir, "eremio_por_genero.tsv"), sep="\t")
            print("\nEremiobacterota/Vulcanimicrobiota - top 10 genera by number of HQ:")
            print(g.head(10).to_string())

    res = pd.DataFrame(linhas)
    res.to_csv(os.path.join(a.outdir, "resumo.tsv"), sep="\t", index=False)
    print(f"\nResumo (GTDB R{a.release}):")
    print(res.T.to_string(header=False))


if __name__ == "__main__":
    main()
