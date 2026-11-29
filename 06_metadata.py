#!/usr/bin/env python3
"""
06_metadata.py - coleta e classifica a procedencia ambiental dos genomas.

Usa o NCBI Datasets CLI para puxar os atributos do BioSample (campos MIxS
env_broad_scale / env_local_scale / env_medium, isolation_source, geo_loc_name,
lat_lon, depth, collection_date) e o titulo do BioProject de cada montagem.

Saidas (em udaeobacter/):
  metadados_brutos.tsv        - todos os atributos encontrados, formato largo
  metadados_classificados.tsv - uma linha por genoma com a classificacao automatica
                                e a evidencia textual usada; CURAR ESTE ARQUIVO
                                e salvar como metadados_curados.tsv

Uso:
  python3 06_metadata.py                      # usa udaeobacter/acc_todos.txt
  python3 06_metadata.py --accs lista.txt
"""
import argparse, json, os, subprocess, sys, shutil
import pandas as pd

CHAVES = ["ph", "pH", "soil_ph", "soil pH", "ph_value",
          "env_broad_scale", "env_local_scale", "env_medium", "isolation_source",
          "isolation source", "geo_loc_name", "geographic location (country and/or sea)",
          "lat_lon", "latitude and longitude", "depth", "collection_date", "host",
          "soil_type", "land_use", "cur_land_use", "cur_vegetation", "samp_mat_process",
          "env_biome", "env_feature", "env_material", "metagenome_source"]

# order matters: the first rule that matches wins
REGRAS = [
    ("tundra_permafrost", ["tundra", "permafrost", "alpine", "arctic", "cryosol"]),
    ("floresta",          ["forest", "woodland", "taiga", "rainforest", "boreal",
                           "floresta", "tree plantation", "eucalypt"]),
    ("pastagem_manejada", ["pasture", "grazed", "grazing", "managed grassland",
                           "improved grassland", "hayfield", "sown grassland",
                           "pastagem", "livestock"]),
    ("agricola",          ["agricultur", "cropland", "crop ", "arable", "farmland",
                           "farm soil", "field soil", "fertiliz", "maize", "wheat",
                           "rice paddy", "paddy", "soybean", "sugarcane", "tilled",
                           "cultivated"]),
    ("pastagem_natural",  ["meadow", "grassland", "prairie", "steppe", "savanna",
                           "pampa", "campo natural", "native grass"]),
    ("deserto_arido",     ["desert", "arid", "xeric", "dune"]),
    ("zona_umida",        ["wetland", "peat", "bog", "fen", "marsh", "paludal"]),
    ("solo_outro",        ["soil", "rhizospher", "sediment", "topsoil", "subsoil",
                           "terrestrial"]),
]


def rodar_datasets(accs, saida, lote=100):
    exe = shutil.which("datasets")
    if not exe:
        sys.exit("ERROR: the NCBI Datasets CLI ('datasets') is not on PATH.\n"
                 "      Activate the environment where it was installed and run again.")
    linhas = []
    for i in range(0, len(accs), lote):
        bloco = accs[i:i + lote]
        cmd = [exe, "summary", "genome", "accession", *bloco, "--as-json-lines"]
        print(f">> datasets: {i + 1}-{i + len(bloco)} de {len(accs)}", flush=True)
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            print(f"   WARNING: batch failed ({p.stderr.strip()[:200]})", file=sys.stderr)
            continue
        linhas.extend(l for l in p.stdout.splitlines() if l.strip())
    with open(saida, "w") as fh:
        fh.write("\n".join(linhas))
    return linhas


def extrair(linha):
    d = json.loads(linha)
    acc = d.get("accession", "")
    ai = d.get("assembly_info", {}) or {}
    bs = ai.get("biosample", {}) or {}
    reg = {"acc": acc,
           "biosample": bs.get("accession", ""),
           "bioproject": ai.get("bioproject_accession", ""),
           "titulo_biosample": (bs.get("description", {}) or {}).get("title", ""),
           "nome_montagem": ai.get("assembly_name", ""),
           "submissor": ai.get("submitter", "")}
    titulos = []
    for lin in ai.get("bioproject_lineage", []) or []:
        for bp in lin.get("bioprojects", []) or []:
            if bp.get("title"):
                titulos.append(bp["title"])
    reg["titulo_bioproject"] = " | ".join(dict.fromkeys(titulos))
    for a in bs.get("attributes", []) or []:
        nome = (a.get("name") or "").strip()
        val = (a.get("value") or "").strip()
        if nome and val and val.lower() not in {"na", "n/a", "none", "missing",
                                                "not applicable", "not collected",
                                                "not provided", "unknown", "-"}:
            reg[nome] = val
    return reg


def classificar(reg):
    partes = [str(reg.get(k, "")) for k in CHAVES]
    partes += [str(reg.get("titulo_biosample", "")), str(reg.get("titulo_bioproject", ""))]
    texto = " ; ".join(p for p in partes if p and p != "nan").lower()
    for cat, chaves in REGRAS:
        for ch in chaves:
            if ch in texto:
                return cat, ch, texto[:300]
    return "desconhecido", "", texto[:300]


def ph(reg):
    """pH do solo, do pacote MIxS; aceita faixas e virgula decimal."""
    import re as _re
    for k in ("ph", "pH", "soil_ph", "soil pH", "ph_value"):
        v = str(reg.get(k, "")).strip()
        if not v or v.lower() in ("nan", ""):
            continue
        m = _re.findall(r"\d+[.,]?\d*", v.replace(",", "."))
        if m:
            try:
                x = float(m[0])
                if 0 < x < 14:
                    return x
            except ValueError:
                pass
    return ""


def pais(reg):
    for k in ("geo_loc_name", "geographic location (country and/or sea)", "ncbi_country"):
        v = str(reg.get(k, "")).strip()
        if v and v.lower() != "nan":
            return v.split(":")[0].strip()
    return ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="udaeobacter")
    ap.add_argument("--accs", default=None, help="file with one accession per line")
    ap.add_argument("--jsonl", default=None, help="reuse a jsonl already downloaded")
    a = ap.parse_args()

    base = a.dir
    os.makedirs(base, exist_ok=True)
    alvo = a.accs or os.path.join(base, "acc_todos.txt")
    if not os.path.exists(alvo):
        sys.exit(f"ERROR: {alvo} not found. Pass --accs with the accession list.")
    accs = [l.strip() for l in open(alvo) if l.strip()]
    print(f">> {len(accs)} accessions")

    jl = a.jsonl or os.path.join(base, "biosample.jsonl")
    if a.jsonl and os.path.exists(a.jsonl):
        linhas = [l for l in open(a.jsonl) if l.strip()]
        print(f">> reusing {len(linhas)} records from {a.jsonl}")
    else:
        linhas = rodar_datasets(accs, jl)
    if not linhas:
        sys.exit("ERROR: datasets returned no record.")

    regs = [extrair(l) for l in linhas]
    bruto = pd.DataFrame(regs)
    f_bruto = os.path.join(base, "metadados_brutos.tsv")
    bruto.to_csv(f_bruto, sep="\t", index=False)

    saida = []
    for r in regs:
        cat, chave, ev = classificar(r)
        saida.append({"genoma": r["acc"], "ambiente_auto": cat, "palavra_chave": chave,
                      "ph": ph(r), "pais": pais(r), "lat_lon": r.get("lat_lon", ""),
                      "bioproject": r.get("bioproject", ""),
                      "titulo_bioproject": r.get("titulo_bioproject", "")[:120],
                      "evidencia": ev})
    cls = pd.DataFrame(saida).sort_values(["ambiente_auto", "bioproject", "genoma"])
    cls["ambiente_curado"] = ""
    f_cls = os.path.join(base, "metadados_classificados.tsv")
    cls.to_csv(f_cls, sep="\t", index=False)

    print(f"\n>> {f_bruto}  ({bruto.shape[0]} x {bruto.shape[1]})")
    print(f">> {f_cls}")
    print("\nCoverage of the key fields:")
    for k in CHAVES:
        if k in bruto.columns:
            n = bruto[k].notna().sum()
            if n:
                print(f"  {k:<48} {n:>4}/{len(bruto)}")
    com_ph = cls[cls.ph != ""]
    print(f"\n>> soil pH recovered for {len(com_ph)} of {len(cls)} genomes")
    if len(com_ph):
        v = pd.to_numeric(com_ph.ph, errors="coerce").dropna()
        print(f"   range {v.min():.1f}-{v.max():.1f}  median {v.median():.2f}")
        print(f"   below 5.5: {(v < 5.5).sum()}  |  5.5-7: "
              f"{((v >= 5.5) & (v < 7)).sum()}  |  7 or more: {(v >= 7).sum()}")
    else:
        print("   no BioSample carries pH; the pH question cannot be addressed "
              "with these genomes")

    print("\nClassificacao automatica:")
    print(cls.ambiente_auto.value_counts().to_string())
    print("\nBioprojects (the real origin of the MAG batches):")
    print(cls.groupby(["bioproject", "titulo_bioproject"]).size()
             .sort_values(ascending=False).head(20).to_string())
    print("\n>> Review metadados_classificados.tsv, fill the 'ambiente_curado' column")
    print("   where you disagree, and save as udaeobacter/metadados_curados.tsv")


if __name__ == "__main__":
    main()
