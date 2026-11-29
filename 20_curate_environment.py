#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
20_curate_environment.py - curadoria do ambiente por BioProject, nao por genoma.

Classificar 211 linhas a mao e lento e inconsistente. Os genomas vem de ~20
BioProjects; decidir por projeto da o mesmo resultado com uma fracao do
trabalho, e impede que genomas do mesmo projeto recebam rotulos diferentes.

  preparar  -> escreve curadoria.tsv, uma linha por projeto, com a evidencia
               textual e a classificacao automatica, e a coluna a preencher
  aplicar   -> le o curadoria.tsv preenchido e escreve metadados_curados.tsv

Uso:
  python3 20_curate_environment.py preparar --dir udaeobacter
  # edite udaeobacter/curadoria.tsv, preencha 'ambiente_curado'
  python3 20_curate_environment.py aplicar --dir udaeobacter

Classes sugeridas (use exatamente estas, ou crie as suas):
  pastagem_natural  pastagem_manejada  agricola  floresta
  tundra_permafrost  zona_umida  deserto_arido  solo_outro  desconhecido
"""
import argparse, os, sys
import pandas as pd

CLASSES = ["pastagem_natural", "pastagem_manejada", "agricola", "floresta",
           "tundra_permafrost", "zona_umida", "deserto_arido", "solo_outro",
           "desconhecido"]


def chave_grupo(d):
    """a single-site project groups by project; multi-site, by project+site.
    Achatar um projeto de 36 sitios num rotulo so nao e curadoria, e perda de
    informacao."""
    d = d.copy()
    d["bioproject"] = d.bioproject.fillna("sem_projeto").astype(str)
    ll = d.lat_lon.astype(str).str.strip()
    d["sitio"] = ll.where((ll != "nan") & (ll != ""), "")
    n = d.groupby("bioproject").sitio.nunique()
    multi = set(n.index[n > 1])
    d["grupo"] = [f"{b}|{s}" if b in multi and s else b
                  for b, s in zip(d.bioproject, d.sitio)]
    return d


def preparar(base, entrada, saida):
    d = chave_grupo(pd.read_csv(entrada, sep="\t"))
    linhas = []
    for bp, sub in d.groupby("grupo"):
        ll = sub.lat_lon.astype(str)
        ll = ll[(ll != "nan") & (ll.str.strip() != "")]
        amb = sub.ambiente_auto.value_counts()
        linhas.append({
            "grupo": bp,
            "bioproject": sub.bioproject.iloc[0],
            "sitio": sub.sitio.iloc[0] if sub.sitio.nunique() == 1 else "varios",
            "titulo": str(sub.titulo_bioproject.dropna().iloc[0])[:110]
                      if sub.titulo_bioproject.notna().any() else "",
            "n_genomas": len(sub),
            "n_sitios": int(ll.nunique()),
            "ambiente_auto": amb.index[0],
            "conflito": "SIM" if len(amb) > 1 else "",
            "auto_detalhe": "; ".join(f"{k}={v}" for k, v in amb.items())
                            if len(amb) > 1 else "",
            "evidencia": str(sub.evidencia.dropna().iloc[0])[:220]
                         if sub.evidencia.notna().any() else "",
            "ambiente_curado": ""})
    t = pd.DataFrame(linhas).sort_values("n_genomas", ascending=False)
    t.to_csv(saida, sep="\t", index=False)
    print(f">> {saida}  ({len(t)} projects, {t.n_genomas.sum()} genomes)")
    print(f">> {int((t.conflito == 'SIM').sum())} projects whose automatic "
          f"classification conflicts between genomes\n")
    print(t[["bioproject", "sitio", "n_genomas", "ambiente_auto",
             "conflito"]].head(12).to_string(index=False))
    print("\nFill the 'ambiente_curado' column. Leaving it blank keeps the "
          "automatico.\nClasses sugeridas: " + ", ".join(CLASSES))
    print("Os quatro primeiros projetos cobrem a maior parte do conjunto; "
          "start with those.")


def aplicar(base, entrada, cur, saida):
    d = chave_grupo(pd.read_csv(entrada, sep="\t"))
    c = pd.read_csv(cur, sep="\t", dtype={"ambiente_curado": "string"})
    c["ambiente_curado"] = c.ambiente_curado.fillna("").astype(str).str.strip()
    # only what was actually filled in overrides; the rest stays as it came
    mapa = {g: v for g, v in zip(c.grupo.astype(str), c.ambiente_curado) if v}
    d["ambiente_curado"] = [mapa.get(g, a)
                            for g, a in zip(d.grupo, d.ambiente_auto)]
    d = d.drop(columns=["grupo", "sitio"])
    mudou = int((d.ambiente_curado != d.ambiente_auto).sum())
    d.to_csv(saida, sep="\t", index=False)
    print(f">> {saida}")
    print(f">> {mudou} of {len(d)} genomes had their environment changed\n")
    print(pd.crosstab(d.ambiente_auto, d.ambiente_curado).to_string())
    print("\ndistribuicao final:")
    print(d.ambiente_curado.value_counts().to_string())
    n_vazio = int((c.ambiente_curado == "").sum())
    if n_vazio:
        print(f"\nWARNING: {n_vazio} of {len(c)} groups not curated; those "
              f"genomes kept exactly their own automatic label.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("modo", choices=["preparar", "aplicar"])
    ap.add_argument("--dir", default="udaeobacter")
    a = ap.parse_args()
    ent = os.path.join(a.dir, "metadados_classificados.tsv")
    if not os.path.exists(ent):
        sys.exit(f"ERROR: {ent} not found")
    cur = os.path.join(a.dir, "curadoria.tsv")
    if a.modo == "preparar":
        if os.path.exists(cur):
            sys.exit(f"ERROR: {cur} already exists; delete or rename it to redo.")
        preparar(a.dir, ent, cur)
    else:
        if not os.path.exists(cur):
            sys.exit(f"ERROR: {cur} not found. Run the 'preparar' mode first.")
        aplicar(a.dir, ent, cur, os.path.join(a.dir, "metadados_curados.tsv"))


if __name__ == "__main__":
    main()
