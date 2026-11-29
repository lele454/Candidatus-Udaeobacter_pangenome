#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
16_soilgrids.py - pH do solo por coordenada, via SoilGrids (ISRIC).

Nenhum BioSample do conjunto registra pH. As coordenadas, porem, existem para
all 211 genomes, across 65 distinct sites. SoilGrids provides estimated pH
por modelo numa grade de 250 m, o que permite um gradiente grosso.

ATENCAO AO QUE ISSO E E AO QUE NAO E: pH MODELADO, nao medido na amostra. O
erro num ponto pode passar de meia unidade. Serve para ordenar sitios ao longo
de um gradiente amplo; nao serve para afirmar um otimo estreito.

A consulta e por SITIO, nao por genoma, para nao repetir a mesma chamada 63
vezes e para deixar claro que a unidade de replicacao e o sitio.

Saidas (em udaeobacter/):
  sitios_soilgrids.tsv    - uma linha por sitio, com pH, carbono e argila
  metadados_com_ph.tsv    - os metadados classificados mais as colunas do solo

Uso:
  python3 16_soilgrids.py
  python3 16_soilgrids.py --pausa 2.0
"""
import argparse, json, os, re, sys, time, urllib.request, urllib.error
import pandas as pd
import numpy as np

URL = ("https://rest.isric.org/soilgrids/v2.0/properties/query"
       "?lon={lon}&lat={lat}"
       "&property=phh2o&property=soc&property=clay"
       "&depth=0-5cm&depth=5-15cm&value=mean")


def para_decimal(s):
    """'39.74 N 123.63 W' -> (39.74, -123.63); aceita sinal direto."""
    s = str(s).strip()
    if not s or s.lower() == "nan":
        return None
    m = re.findall(r"(-?\d+(?:[.,]\d+)?)\s*([NSEWnsew])?", s)
    vals = []
    for num, hemi in m:
        if num == "":
            continue
        x = float(num.replace(",", "."))
        if hemi and hemi.upper() in ("S", "W"):
            x = -abs(x)
        vals.append(x)
    if len(vals) < 2:
        return None
    lat, lon = vals[0], vals[1]
    if not (-90 <= lat <= 90 and -180 <= lon <= 180):
        return None
    return round(lat, 5), round(lon, 5)


def consultar(lat, lon, tentativas=3, pausa=1.5):
    for k in range(tentativas):
        try:
            req = urllib.request.Request(
                URL.format(lat=lat, lon=lon),
                headers={"User-Agent": "udaeobacter-pangenome/1.0",
                         "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            if k == tentativas - 1:
                print(f"   falhou em {lat},{lon}: {e}", file=sys.stderr)
                return None
            time.sleep(pausa * (k + 2))
    return None


def extrair(js):
    """returns {property_depth: value} already in the usual unit."""
    out = {}
    if not js:
        return out
    for lay in (js.get("properties", {}) or {}).get("layers", []) or []:
        nome = lay.get("name")
        fator = (lay.get("unit_measure", {}) or {}).get("d_factor", 1) or 1
        for d in lay.get("depths", []) or []:
            rot = d.get("label")
            v = (d.get("values", {}) or {}).get("mean")
            if v is not None:
                out[f"{nome}_{rot}"] = v / fator
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="udaeobacter")
    ap.add_argument("--input", "--entrada", dest="entrada", default=None)
    ap.add_argument("--pausa", type=float, default=1.5,
                    help="seconds between queries; SoilGrids rate-limits")
    ap.add_argument("--cache", default=None)
    a = ap.parse_args()

    base = a.dir
    ent = a.entrada or os.path.join(base, "metadados_classificados.tsv")
    if not os.path.exists(ent):
        sys.exit(f"ERROR: {ent} not found. Run 06_metadata.py first.")
    d = pd.read_csv(ent, sep="\t")
    d["coord"] = d.lat_lon.apply(para_decimal)
    sem = d.coord.isna().sum()
    print(f">> {len(d)} genomes, {len(d) - sem} with usable coordinates")

    sitios = sorted({c for c in d.coord.dropna()})
    print(f">> {len(sitios)} distinct sites; querying SoilGrids")

    cache = a.cache or os.path.join(base, "soilgrids_cache.json")
    feito = {}
    if os.path.exists(cache):
        feito = {tuple(json.loads(k)): v for k, v in json.load(open(cache)).items()}
        print(f"   {len(feito)} sites already cached")

    linhas = []
    for i, (lat, lon) in enumerate(sitios, 1):
        if (lat, lon) in feito:
            vals = feito[(lat, lon)]
        else:
            vals = extrair(consultar(lat, lon, pausa=a.pausa))
            feito[(lat, lon)] = vals
            time.sleep(a.pausa)
        if i % 10 == 0 or i == len(sitios):
            print(f"   {i}/{len(sitios)}", flush=True)
        linhas.append({"lat": lat, "lon": lon, **vals})
        with open(cache, "w") as fh:
            json.dump({json.dumps(list(k)): v for k, v in feito.items()}, fh)

    S = pd.DataFrame(linhas)
    col_ph = [c for c in S.columns if c.startswith("phh2o")]
    if col_ph:
        S["pH"] = S[col_ph].mean(axis=1).round(2)
    col_soc = [c for c in S.columns if c.startswith("soc")]
    if col_soc:
        S["soc"] = S[col_soc].mean(axis=1).round(2)
    col_cl = [c for c in S.columns if c.startswith("clay")]
    if col_cl:
        S["clay"] = S[col_cl].mean(axis=1).round(1)
    S.to_csv(os.path.join(base, "sitios_soilgrids.tsv"), sep="\t", index=False)

    mapa = {(r.lat, r.lon): r for r in S.itertuples()}
    for col in ("pH", "soc", "clay"):
        if col in S.columns:
            d[col] = [getattr(mapa[c], col, np.nan) if c in mapa else np.nan
                      for c in d.coord]
    d.drop(columns=["coord"]).to_csv(
        os.path.join(base, "metadados_com_ph.tsv"), sep="\t", index=False)

    print(f"\n>> {base}/sitios_soilgrids.tsv  ({len(S)} sites)")
    print(f">> {base}/metadados_com_ph.tsv")
    if "pH" not in S.columns or S.pH.isna().all():
        sys.exit("\nERROR: SoilGrids returned no pH; check the network.")
    v = S.pH.dropna()
    print(f"\npH per SITE (n = {len(v)}): range {v.min():.1f}-{v.max():.1f}, "
          f"median {v.median():.2f}")
    print(f"  < 5,5: {(v < 5.5).sum()}  |  5,5-7: {((v >= 5.5) & (v < 7)).sum()}"
          f"  |  >= 7: {(v >= 7).sum()}")

    # what really limits this: how many sites the HQ genomes cover
    tq = os.path.join(base, "tabela_qualidade.tsv")
    if os.path.exists(tq):
        q = pd.read_csv(tq, sep="\t", low_memory=False).set_index("acc")
        hq = set(q.index[q.HQ])
        dh = d[d.genoma.isin(hq) & d.pH.notna()]
        print(f"\nHQ genomes with pH: {len(dh)}; distinct sites: "
              f"{dh.coord.nunique()}")
        if len(dh):
            vv = dh.drop_duplicates("coord").pH
            print(f"  pH at those sites: range {vv.min():.1f}-{vv.max():.1f}, "
                  f"median {vv.median():.2f}")
        fcl = "clados_ml.tsv"
        for alt in (fcl, os.path.join("..", fcl)):
            if os.path.exists(alt):
                cl = pd.read_csv(alt, sep="\t").set_index("genoma").clado
                dd = d[d.pH.notna()].copy()
                dd["clado"] = cl.reindex(dd.genoma).values
                print("\npH per clade (one point per genome; note pseudoreplication):")
                print(dd.groupby("clado").pH.agg(["size", "median", "min", "max"])
                        .round(2).to_string())
                break
    print("\nREMINDER: pH modelled by SoilGrids, not measured in the sample. "
          "The unit of replication is the site, not the genome.")


if __name__ == "__main__":
    main()
