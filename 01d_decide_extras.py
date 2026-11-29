#!/usr/bin/env python3
"""Decides which NCBI extras are accepted as Ca. Udaeobacter. Called by 01d_validate_extras.sh."""
import os
import pandas as pd

U = "udaeobacter"
base = lambda p: os.path.basename(str(p)).removesuffix(".fna").removesuffix(".db")


def ler_aai(path):
    d = pd.read_csv(path, sep="\t")
    cols = {c.lower().strip(): c for c in d.columns}
    l1 = next(cols[c] for c in cols if c.startswith("label 1") or c == "label1")
    l2 = next(cols[c] for c in cols if c.startswith("label 2") or c == "label2")
    aai = next(cols[c] for c in cols if c.startswith("aai"))
    d = d.rename(columns={l1: "a", l2: "b", aai: "aai"})[["a", "b", "aai"]]
    d["aai"] = pd.to_numeric(d.aai, errors="coerce")
    d[["a", "b"]] = d[["a", "b"]].map(base)
    return d[d.a != d.b]


_rf = f"{U}/aai/refs_usadas.txt"
ref = set(l.strip() for l in open(_rf if os.path.exists(_rf) else f"{U}/acc_gtdb.txt") if l.strip())
testar = [l.strip() for l in open(f"{U}/aai/extras_testar.txt") if l.strip()]

# threshold: 5th percentile of the AAI distribution over ALL pairs among the references.
# (using the P5 of per-genome means was too strict: means have little variance and the
#  threshold sat on the median, rejecting legitimate members.)
rr = ler_aai(f"{U}/aai/ref_vs_ref.tsv")
pares_ref = rr.aai
lim = pares_ref.quantile(0.05)
# every reference has at least one close relative in the genus; we keep that distribution
max_ref = rr.groupby("a").aai.max()

er = ler_aai(f"{U}/aai/extra_vs_ref.tsv")
er = er[er.b.isin(ref)]
res = er.groupby("a").aai.agg(aai_media="mean", aai_max="max").reindex(testar)

# ANI (skani) against some GTDB Udaeobacter
s = pd.read_csv(f"{U}/skani_triangle.tsv", sep="\t")
s["r"], s["q"] = s.Ref_file.map(base), s.Query_file.map(base)
s2 = pd.concat([s[["r", "q", "ANI", "Align_fraction_ref", "Align_fraction_query"]],
                s.rename(columns={"r": "q", "q": "r", "Align_fraction_ref": "Align_fraction_query",
                                  "Align_fraction_query": "Align_fraction_ref"})
                 [["r", "q", "ANI", "Align_fraction_ref", "Align_fraction_query"]]])
s2 = s2[s2.r.isin(testar) & s2.q.isin(ref)]
s2 = s2[(s2.Align_fraction_ref >= 50) & (s2.Align_fraction_query >= 50)]
ani = s2.sort_values("ANI").groupby("r").tail(1).set_index("r")
res["ani_max"] = ani.ANI
res["vizinho_ani"] = ani.q

res["mesma_especie"] = res.ani_max >= 95
# a true member is at least as similar to its closest relative in the genus
# as the most divergent pair among the references
res["dentro_genero"] = res.aai_max >= lim
res["aceito"] = res.mesma_especie.fillna(False) | res.dentro_genero.fillna(False)
res.to_csv(f"{U}/extras_validacao.tsv", sep="\t")
ac = res.index[res.aceito].tolist()
open(f"{U}/acc_extra_aceitos.txt", "w").write("\n".join(ac) + ("\n" if ac else ""))

print(f"AAI between reference pairs (n={len(pares_ref)}): median {pares_ref.median():.1f}% | "
      f"range {pares_ref.min():.1f}-{pares_ref.max():.1f}% | P5 = {lim:.1f}% (threshold)")
print(f"AAI to the closest relative, per reference: median {max_ref.median():.1f}% | "
      f"minimum {max_ref.min():.1f}%")
print("For context, the genus boundary in the literature sits around 60-65% AAI.")
print(f"Extras testados: {len(testar)} | aceitos: {len(ac)} "
      f"(same species by ANI: {int(res.mesma_especie.fillna(False).sum())})")
print("\nMean AAI of the extras against GTDB Udaeobacter:")
print(res[["aai_media", "aai_max", "ani_max", "aceito"]].round(1)
      .sort_values("aai_media", ascending=False).to_string())
