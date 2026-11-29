#!/usr/bin/env python3
"""
Passo 4 - de KOs a auxotrofias e resistoma.

Entradas:  anotacao/kofam.tsv  (KofamScan -f detail-tsv)
           pangenoma/hq_id05/flat/gene_presence_absence.Rtab
           anotacao/amr.tsv    (AMRFinderPlus, opcional)
Outputs in resultados/:
  ko_por_familia.tsv        family -> KO (best significant hit)
  completude_modulos.tsv    module x genome, completeness in %
  auxotrofias.tsv           classification per biosynthetic module
  resistoma.tsv             resistance genes by pangenome partition

Uso: python3 04_auxotrophies.py [--completo 80] [--prevalente 0.9]
"""
import argparse, os, subprocess, sys, tempfile
import pandas as pd

KOFAM = "anotacao/kofam.tsv"
RTAB = "pangenoma/hq_id05/flat/gene_presence_absence.Rtab"
AMR = "anotacao/amr.tsv"
OUT = "resultados"


def le_kofam(path):
    """KofamScan detail-tsv; keeps only hits marked with * and the best per family."""
    linhas = []
    with open(path) as fh:
        for l in fh:
            if l.startswith("#") or not l.strip():
                continue
            c = l.rstrip("\n").split("\t")
            if len(c) < 5 or c[0].strip() != "*":
                continue
            try:
                score = float(c[4])
            except ValueError:
                continue
            linhas.append((c[1].strip(), c[2].strip(), score))
    d = pd.DataFrame(linhas, columns=["familia", "KO", "score"])
    if d.empty:
        sys.exit("No significant hit in kofam.tsv (column 1 with '*').")
    return d.sort_values("score").groupby("familia").tail(1)[["familia", "KO"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--completo", type=float, default=80.0,
                    help="minimum completeness (%%) to call the module present")
    ap.add_argument("--prevalente", type=float, default=0.9,
                    help="fraction of genomes to call a trait genus-wide")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    ko = le_kofam(KOFAM)
    ko.to_csv(f"{OUT}/ko_por_familia.tsv", sep="\t", index=False)
    print(f">> {len(ko)} families with a KO ({ko.KO.nunique()} distinct KOs)")

    pa = pd.read_csv(RTAB, sep="\t", index_col=0)
    pa.index = pa.index.astype(str)
    mapa = dict(zip(ko.familia.astype(str), ko.KO))
    genomas = list(pa.columns)
    print(f">> {pa.shape[0]} families x {len(genomas)} genomes")

    # set of KOs per genome
    linhas_ko = {}
    for g in genomas:
        fams = pa.index[pa[g].to_numpy() > 0]
        linhas_ko[g] = sorted({mapa[f] for f in fams if f in mapa})
    cob = sum(len(v) for v in linhas_ko.values()) / len(genomas)
    print(f">> KOs per genome: median {pd.Series({k: len(v) for k, v in linhas_ko.items()}).median():.0f}")

    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as tf:
        for g, kos in linhas_ko.items():
            tf.write(g + "\t" + "\t".join(kos) + "\n")
        entrada = tf.name
    try:
        import kegg_pathways_completeness  # noqa: F401
    except ImportError:
        sys.exit("Missing the KEGG definitions package. Install it in the SAME python that runs this\n"
                 "script:  python3 -m pip install kegg-pathways-completeness")
    print(">> computing KEGG module completeness...")
    args = ["-i", entrada, "-o", OUT, "-r", "kegg", "--add-per-contig"]
    # calling it as a module uses the same interpreter that has the package; the
    # console script may not be on the environment PATH
    r = subprocess.run([sys.executable, "-m",
                        "kegg_pathways_completeness.bin.give_completeness"] + args,
                       capture_output=True, text=True)
    if r.returncode:
        r2 = subprocess.run(["give_completeness"] + args, capture_output=True, text=True)
        if r2.returncode:
            sys.exit(f"give_completeness falhou:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    os.unlink(entrada)

    alvo = [p for p in os.listdir(OUT) if p.startswith("kegg") and "contig" in p]
    if not alvo:
        sys.exit(f"per-genome output not found in {OUT}: {os.listdir(OUT)}")
    comp = pd.read_csv(f"{OUT}/{alvo[0]}", sep="\t")
    print(f">> per-genome output: {alvo[0]} | columns {list(comp.columns)[:6]}")

    cg = next(c for c in comp.columns if c.lower() in ("contig", "genome", "name"))
    cm = next(c for c in comp.columns if "module" in c.lower() and "name" not in c.lower())
    cc = next(c for c in comp.columns if "completeness" in c.lower())
    M = comp.pivot_table(index=cm, columns=cg, values=cc, aggfunc="max").fillna(0)
    M.to_csv(f"{OUT}/completude_modulos.tsv", sep="\t")

    from importlib.resources import files
    tab = pd.read_csv(files("kegg_pathways_completeness") / "pathways_data" / "modules_table.tsv",
                      sep="\t").set_index("module")

    # POSITIVE CONTROL: pathways any free-living heterotroph must have.
    # If these come out incomplete the annotation is underestimating, and every
    # "auxotrophy" found below is suspect rather than biology.
    CTRL = {"M00001": "glycolysis", "M00002": "glycolysis (core)", "M00009": "citrate cycle",
            "M00004": "pentose phosphate pathway", "M00007": "pentose phosphate (non-oxidative)",
            "M00005": "PRPP biosynthesis", "M00048": "IMP (purines)",
            "M00051": "UMP (pyrimidines)", "M00083": "fatty acid elongation"}
    ctrl = M.reindex([m for m in CTRL if m in M.index])
    if len(ctrl):
        cm_med = ctrl.median(axis=1)
        print("\nPositive control (pathways that must be present):")
        for m, v in cm_med.items():
            print(f"   {CTRL[m]:32s} median completeness {v:5.1f}%")
        mediana_ctrl = cm_med.median()
        print(f"   -> overall control median: {mediana_ctrl:.1f}%")
        if mediana_ctrl < 80:
            print("   WARNING: control below 80%. The annotation is underestimating\n"
                  "   pathway completeness, so the auxotrophies below may be an artefact\n"
                  "   of KEGG coverage rather than real gene absence.")
    bios = tab[(tab["class"].str.contains("Amino acid metabolism|cofactor and vitamin",
                                          case=False, na=False))
               & tab["name"].str.contains("biosynthesis", case=False, na=False)]
    sel = M.reindex(bios.index).dropna(how="all")
    n = sel.shape[1]
    frac = (sel >= a.completo).sum(axis=1) / n
    res = pd.DataFrame({
        "nome": bios.name.reindex(sel.index),
        "classe": bios["class"].reindex(sel.index).str.split(";").str[1].str.strip(),
        "completude_mediana": sel.median(axis=1).round(1),
        "genomas_completos": (sel >= a.completo).sum(axis=1),
        "frac_completos": frac.round(3),
    })
    if not 0.5 < a.prevalente < 1:
        sys.exit("--prevalente must be between 0.5 and 1")
    res["situacao"] = pd.cut(frac, [-0.01, 0.10, 0.50, a.prevalente, 1.01],
                             labels=["genus-wide auxotrophy", "predominant auxotrophy",
                                     "clade-varying", "pathway present in the genus"])
    res.sort_values(["situacao", "frac_completos"]).to_csv(f"{OUT}/auxotrofias.tsv", sep="\t")

    # KEGG carries alternative modules for the same product (e.g. 4 biotin routes).
    # Scored separately, the absent routes become false auxotrophies. We group by
    # product and keep the best route in each genome.
    produto = bios.name.reindex(sel.index).str.split(",").str[0].str.strip()
    porprod = sel.groupby(produto.values).max()
    fr = (porprod >= a.completo).sum(axis=1) / n
    rp = pd.DataFrame({"rotas": produto.value_counts().reindex(porprod.index),
                       "completude_mediana": porprod.median(axis=1).round(1),
                       "genomas_completos": (porprod >= a.completo).sum(axis=1),
                       "frac_completos": fr.round(3)})
    rp["situacao"] = pd.cut(fr, [-0.01, 0.10, 0.50, a.prevalente, 1.01],
                            labels=["genus-wide auxotrophy", "predominant auxotrophy",
                                    "clade-varying", "pathway present in the genus"])
    rp.sort_values(["situacao", "frac_completos"]).to_csv(
        f"{OUT}/auxotrofias_por_produto.tsv", sep="\t")
    print("\nGrouping alternative routes by end product:")
    print(rp.situacao.value_counts().to_string())
    aux = rp[rp.situacao.isin(["genus-wide auxotrophy", "predominant auxotrophy"])]
    print("\nProducts the genus does not synthesise (candidates for the medium):")
    print(aux[["rotas", "frac_completos", "completude_mediana"]].to_string()
          if len(aux) else "   nenhum")
    print("\nBiosynthetic modules, by status:")
    print(res.situacao.value_counts().to_string())
    print("\nGenus-wide auxotrophies (targets for the culture medium):")
    g0 = res[res.situacao == "genus-wide auxotrophy"]
    print(g0[["nome", "completude_mediana"]].to_string() if len(g0) else "   nenhuma")
    print("\nClade-varying (most informative for ecology):")
    gv = res[res.situacao == "clade-varying"].nlargest(12, "frac_completos")
    print(gv[["nome", "frac_completos", "completude_mediana"]].to_string() if len(gv) else "   nenhuma")

    if os.path.exists(AMR):
        amr = pd.read_csv(AMR, sep="\t")
        cid = next((c for c in amr.columns if c.lower() in
                    ("protein identifier", "protein_id", "name", "contig id")), amr.columns[0])
        freq = pa.sum(axis=1) / n
        part = pd.cut(freq, [-0.01, 0.15, 0.95, 1.01], labels=["cloud", "shell", "core"])
        amr["familia"] = amr[cid].astype(str)
        amr["particao"] = amr.familia.map(part.to_dict())
        amr["prevalencia"] = amr.familia.map(freq.to_dict())
        amr.to_csv(f"{OUT}/resistoma.tsv", sep="\t", index=False)
        print(f"\nResistoma: {len(amr)} acertos")
        print(amr.particao.value_counts().to_string())
    print(f"\n-> tudo em {OUT}/")


if __name__ == "__main__":
    main()
