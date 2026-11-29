#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
21_classify_environment.py - classificacao ambiental automatica, sem etapa manual.

Melhora a classificacao do 06 de tres formas:

  1. PRIORIDADE DE CAMPO. O 06 concatenava tudo e pegava a primeira palavra que
     casasse, entao um titulo generico de BioProject podia vencer um campo MIxS
     especifico. Aqui env_local_scale vence isolation_source, que vence
     env_broad_scale, que vence env_medium, que vence o titulo do projeto.
  2. REGRAS ORDENADAS DENTRO DO CAMPO, com manejo antes de natural: um solo
     described as "grazed grassland" is managed pasture, not natural.
  3. INSUFFICIENT EVIDENCE BECOMES 'desconhecido'. Matching a word only in the
     projeto nao basta; o 06 aceitava, e era de onde vinha boa parte do inflado.

Depois classifica por sitio: genomas da mesma coordenada recebem o rotulo
majoritario daquele sitio, o que remove conflitos internos sem achatar
projetos multi-sitio.

Continua sendo classificacao por palavra-chave, com os limites disso.

Uso:
  python3 21_classify_environment.py --dir udaeobacter
"""
import argparse, os, sys
import pandas as pd

# (classe, palavras) na ordem de teste; manejado antes de natural
REGRAS = [
    ("tundra_permafrost", ["tundra", "permafrost", "cryosol", "arctic", "alpine"]),
    ("zona_umida", ["wetland", "peat", "bog", "fen", "marsh", "paddy", "riparian",
                    "floodplain", "mangrove", "swamp"]),
    ("deserto_arido", ["desert", "arid", "xeric", "dune", "semiarid", "semi-arid"]),
    ("floresta", ["forest", "woodland", "taiga", "rainforest", "boreal forest",
                  "tree plantation", "eucalypt", "coniferous", "deciduous"]),
    ("pastagem_manejada", ["pasture", "grazed", "grazing", "managed grassland",
                           "improved grassland", "hayfield", "sown grassland",
                           "livestock", "rangeland"]),
    ("agricola", ["agricultur", "cropland", "crop ", "arable", "farmland",
                  "farm soil", "field soil", "fertiliz", "maize", "wheat",
                  "rice field", "soybean", "sugarcane", "tilled", "cultivated",
                  "orchard", "vineyard", "cover crop", "monoculture",
                  "polyculture", "intercropping", "managed aquifer"]),
    ("pastagem_natural", ["meadow", "grassland", "prairie", "steppe", "savanna",
                          "pampa", "native grass", "campo"]),
    ("solo_outro", ["soil", "rhizospher", "sediment", "topsoil", "subsoil",
                    "terrestrial"]),
]

# em ordem de confianca decrescente
CAMPOS = ["env_local_scale", "isolation_source", "isolation source",
          "cur_land_use", "land_use", "cur_vegetation", "env_broad_scale",
          "env_medium", "env_feature", "env_biome", "soil_type"]
FRACO = ["titulo_bioproject", "titulo_biosample"]


def classificar(linha, campos, fracos):
    """the first reliable field that matches decides; the title only breaks ties."""
    for c in campos:
        txt = str(linha.get(c, "") or "").lower()
        if not txt or txt == "nan":
            continue
        for classe, chaves in REGRAS:
            for k in chaves:
                if k in txt:
                    return classe, c, k
    # project title: accepted only for specific classes, never for
    # 'solo_outro', which would amount to saying "it is soil"
    for c in fracos:
        txt = str(linha.get(c, "") or "").lower()
        if not txt or txt == "nan":
            continue
        for classe, chaves in REGRAS:
            if classe == "solo_outro":
                continue
            for k in chaves:
                if k in txt:
                    return classe, c + " (fraco)", k
    return "desconhecido", "", ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="udaeobacter")
    ap.add_argument("--no-site-consensus", "--sem-consenso-sitio", dest="sem_consenso_sitio", action="store_true",
                    help="do not harmonise genomes from the same coordinate")
    a = ap.parse_args()
    base = a.dir
    fb = os.path.join(base, "metadados_brutos.tsv")
    fc = os.path.join(base, "metadados_classificados.tsv")
    for f in (fb, fc):
        if not os.path.exists(f):
            sys.exit(f"ERROR: {f} not found. Run 06_metadata.py first.")
    B = pd.read_csv(fb, sep="\t", low_memory=False)
    C = pd.read_csv(fc, sep="\t")
    B = B.rename(columns={"acc": "genoma"})
    d = C.merge(B, on="genoma", how="left", suffixes=("", "_bruto"))

    campos = [c for c in CAMPOS if c in d.columns]
    fracos = [c for c in FRACO if c in d.columns]
    print(f">> campos confiaveis usados: {', '.join(campos) or 'nenhum'}")
    print(f">> weak fields (tie-break only): {', '.join(fracos) or 'none'}")

    res = [classificar(r, campos, fracos) for _, r in d.iterrows()]
    d["ambiente_curado"] = [x[0] for x in res]
    d["campo_decisor"] = [x[1] for x in res]
    d["palavra_decisora"] = [x[2] for x in res]

    if not a.sem_consenso_sitio:
        ll = d.lat_lon.astype(str).str.strip()
        d["_sitio"] = ll.where((ll != "nan") & (ll != ""), "")
        mudou = 0
        for s, sub in d.groupby("_sitio"):
            if not s or len(sub) < 2:
                continue
            maj = sub.ambiente_curado.value_counts()
            if len(maj) > 1:
                alvo = maj.index[0]
                mudou += int((sub.ambiente_curado != alvo).sum())
                d.loc[sub.index, "ambiente_curado"] = alvo
        print(f">> consensus per site: {mudou} genomes harmonised")
        d = d.drop(columns=["_sitio"])

    cols = [c for c in C.columns if c != "ambiente_curado"] + \
           ["ambiente_curado", "campo_decisor", "palavra_decisora"]
    out = os.path.join(base, "metadados_curados.tsv")
    d[cols].to_csv(out, sep="\t", index=False)

    print(f"\n>> {out}")
    print("\nbefore (06) x after (this script):")
    print(pd.crosstab(d.ambiente_auto, d.ambiente_curado).to_string())
    print("\ndistribuicao final:")
    print(d.ambiente_curado.value_counts().to_string())
    print("\nfield that decided:")
    print(d.campo_decisor.replace("", "nenhum").value_counts().to_string())


if __name__ == "__main__":
    main()
