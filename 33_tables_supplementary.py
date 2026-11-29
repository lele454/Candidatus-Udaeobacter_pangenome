#!/usr/bin/env python3
"""33_tables_supplementary.py - builds the supplementary table workbook.

Uma aba por tabela, mais uma aba de indice. Tabela cujo arquivo de origem nao
existir e simplesmente omitida, com aviso, e o indice registra a omissao.

Uso: python 33_tables_supplementary.py [--pan ~/Pan] [--saida ARQ.xlsx]
"""
import argparse, fnmatch, os, sys

# (sheet, file pattern, title for the index)
MANIFESTO = [
    ("S1_genomes",      ["tabela_qualidade.tsv"],
     "All genomes retrieved, with CheckM2 metrics, BioSample metadata and quality class"),
    ("S2_clades",       ["clados_ml.tsv"],
     "Clade assignment per genome from the maximum-likelihood tree"),
    ("S3_statistics", ["gstats.tsv"],
     "Assembly statistics per genome"),
    ("S4_pangenome",    ["resumo_pangenoma.tsv"],
     "Pangenome summary for each genome set and clustering identity"),
    ("S5_quality_filter",       ["efeito_filtro_qualidade.tsv"],
     "Effect of the assembly quality filter on pangenome statistics"),
    ("S6_auxotrophies",  ["auxotrofias_curadas.tsv"],
     "Biosynthetic pathways, median module completeness and curated classification"),
    ("S7_modules",      ["completude_modulos.tsv"],
     "KEGG module completeness per genome, all modules"),
    ("S8_pathways_by_clade",   ["vias_por_clado.tsv"],
     "Pathway completeness by clade"),
    ("S9_asr_pathways",     ["asr_vias.tsv"],
     "Ancestral state reconstruction: model, rate test and probability at each node"),
    ("S10_asr_gain_loss", ["ganho_perda_ramos.tsv"],
     "Gene family gain and loss per branch under Dollo parsimony, with clade, tip count and branch length"),
    ("S11_asr_genome_size", ["tamanho_acessorio.tsv"],
     "Corrected genome size, family counts and accessory fraction per genome"),
    ("S12_resistome",   ["asr_resistoma.tsv"],
     "Resistance and efflux families, prevalence by clade and phylogenetic structure"),
    ("S13_amr",         ["amr.tsv"],
     "AMRFinderPlus output against the curated resistance gene database"),
    ("S14_plant_growth",         ["paineis/pgp/resumo.tsv", "pgp_resumo.tsv"],
     "Plant-growth-promoting function panel"),
    ("S15_carbon",     ["paineis/carbono/resumo.tsv", "carbono_resumo.tsv"],
     "Carbon acquisition and uptake panel"),
    ("S16_murein",     ["paineis/mureina/resumo.tsv", "mureina_resumo.tsv"],
     "Murein processing panel"),
    ("S17_cell_division",     ["paineis/divisao/resumo.tsv", "divisao_resumo.tsv"],
     "Cell division and wall synthesis panel"),
    ("S18_signal_peptide",       ["resumo_sinal.tsv"],
     "Signal peptide prediction per family, with the controls"),
    ("S19_dependencies", ["dependencies.tsv", "dependencias.tsv"],
     "Biosynthesis against uptake, and oxidative stress enzymes, with the source of each value"),
    ("S20_receptor_aux", ["receptor_auxotrophy.tsv"],
     "Association between receptor families and auxotrophies (test not valid, non-independence; see Discussion)"),
    ("S21_synteny",    ["sintenia_resumo.tsv", "synteny_summary.tsv"],
     "Pairwise macrosynteny summary (analysis discarded; see Methods)"),
    ("S22_environment",    ["ambiente_*.tsv", "classificacao_ambiente.tsv"],
     "Automatic environment classification per genome"),
    ("S23_ph",          ["soilgrids*.tsv", "ph_*.tsv"],
     "Modelled soil pH per site from SoilGrids"),
    ("S24_asr_null",    ["ganho_perda_nulo.tsv"],
     "Tip-shuffling null for gene family loss: observed losses, null mean and sd, and z per clade")
]


def achar(raiz, padroes):
    raiz = os.path.expanduser(raiz)
    for pad in padroes:
        if "/" in pad:
            direto = os.path.join(raiz, pad)
            if os.path.exists(direto):
                return direto
    for dirpath, dirnames, arqs in os.walk(raiz):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for pad in padroes:
            alvo = pad.split("/")[-1]
            for n in arqs:
                if fnmatch.fnmatch(n, alvo):
                    return os.path.join(dirpath, n)
    return None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--output", "--saida", dest="saida")
    p.add_argument("--max-rows", "--max-linhas", dest="max_linhas", type=int, default=100000)
    a = p.parse_args()
    saida = a.saida or os.path.join(a.pan, "Supplementary_tables.xlsx")

    try:
        import pandas as pd
    except ImportError:
        sys.exit("ERROR: pandas and openpyxl are required.\n"
                 "  micromamba install -n pan -c conda-forge pandas openpyxl")
    try:
        import openpyxl  # noqa: F401
    except ImportError:
        sys.exit("ERROR: openpyxl is required.\n"
                 "  micromamba install -n pan -c conda-forge openpyxl")
    from openpyxl.styles import Font, Alignment
    from openpyxl.utils import get_column_letter

    indice, abas, faltando = [], [], []
    for aba, padroes, titulo in MANIFESTO:
        f = achar(a.pan, padroes)
        if not f:
            faltando.append((aba, titulo, padroes[0]))
            indice.append((aba, titulo, "not found", ""))
            continue
        try:
            df = pd.read_csv(f, sep="\t", nrows=a.max_linhas,
                             dtype=str, keep_default_na=False)
        except Exception:
            # some files (gstats.tsv) carry parameter lines with '#' before the
            # header, which break the read
            try:
                df = pd.read_csv(f, sep="\t", nrows=a.max_linhas, dtype=str,
                                 keep_default_na=False, comment="#")
            except Exception as e:
                faltando.append((aba, titulo, f"erro: {e}"))
                indice.append((aba, titulo, "erro ao ler",
                               os.path.relpath(f, os.path.expanduser(a.pan))))
                continue
        if df.shape[1] == 1:          # talvez virgula
            try:
                d2 = pd.read_csv(f, nrows=a.max_linhas, dtype=str,
                                 keep_default_na=False)
                if d2.shape[1] > 1:
                    df = d2
            except Exception:
                pass
        abas.append((aba, df))
        indice.append((aba, titulo, f"{df.shape[0]} linhas x {df.shape[1]} colunas",
                       os.path.relpath(f, os.path.expanduser(a.pan))))

    if not abas:
        sys.exit(f"ERROR: no table found under {a.pan}")

    idx = pd.DataFrame(indice, columns=["Aba", "Conteudo", "Dimensoes",
                                        "Source file"])
    with pd.ExcelWriter(saida, engine="openpyxl") as w:
        idx.to_excel(w, sheet_name="Indice", index=False)
        for aba, df in abas:
            df.to_excel(w, sheet_name=aba[:31], index=False)

        wb = w.book
        for nome in wb.sheetnames:
            ws = wb[nome]
            ws.freeze_panes = "A2"
            for cel in ws[1]:
                cel.font = Font(bold=True)
                cel.alignment = Alignment(vertical="center", wrap_text=False)
            for col in range(1, min(ws.max_column, 60) + 1):
                larg = 10
                for linha in range(1, min(ws.max_row, 200) + 1):
                    v = ws.cell(row=linha, column=col).value
                    if v is not None:
                        larg = max(larg, min(len(str(v)) + 2, 52))
                ws.column_dimensions[get_column_letter(col)].width = larg

    print(f">> {saida}")
    print(f">> {len(abas)} tabelas: " + ", ".join(a_ for a_, _ in abas))
    if faltando:
        print(">> no source file, omitted:")
        for aba, titulo, pad in faltando:
            print(f"     {aba}  ({pad})")


if __name__ == "__main__":
    main()
