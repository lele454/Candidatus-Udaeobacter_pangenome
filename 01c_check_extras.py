#!/usr/bin/env python3
"""Where, in the full GTDB, are the genomes labelled 'Ca. Udaeobacter' at NCBI that did not fall into g__Udaeobacter?
Usage: python3 01c_check_extras.py [release]   (default 232)
Output: udaeobacter/extras_status.tsv  and  udaeobacter/acc_extra_manter.txt
"""
import re, sys
import pandas as pd

rel = sys.argv[1] if len(sys.argv) > 1 else "232"
meta = f"viabilidade/bac120_metadata_r{rel}.tsv.gz"
extras = [l.strip() for l in open("udaeobacter/acc_extra_ncbi.txt") if l.strip()]
nuc = lambda a: (re.search(r"GC[AF]_(\d{9})", a) or [None, None])[1]
alvo = {nuc(a): a for a in extras}

cols = ["accession", "gtdb_taxonomy", "checkm2_completeness", "checkm2_contamination",
        "gtdb_genome_representative"]
hits = []
for ch in pd.read_csv(meta, sep="\t", usecols=lambda c: c in cols, dtype=str, chunksize=100_000):
    ch["n"] = ch.accession.map(nuc)
    hits.append(ch[ch.n.isin(alvo)])
h = pd.concat(hits)
h["acc"] = h.n.map(alvo)
h["genero_gtdb"] = h.gtdb_taxonomy.str.extract(r"(g__[^;]*)")
h["familia_gtdb"] = h.gtdb_taxonomy.str.extract(r"(f__[^;]*)")

st = pd.DataFrame({"acc": extras})
st = st.merge(h[["acc", "familia_gtdb", "genero_gtdb", "checkm2_completeness",
                 "checkm2_contamination"]], on="acc", how="left")
st["status"] = "ausente_do_GTDB_r" + rel          # posterior ao release ou rejeitado no QC do GTDB
st.loc[st.genero_gtdb.notna(), "status"] = "no_GTDB_outro_genero"
st.to_csv("udaeobacter/extras_status.tsv", sep="\t", index=False)

print(st.status.value_counts().to_string(), "\n")
print("GTDB genera assigned to the NCBI 'Udaeobacter' genomes:")
print(st.genero_gtdb.value_counts().to_string() if st.genero_gtdb.notna().any() else "  nenhum")

# keep only what GTDB has not seen; those reclassified into another genus drop out
manter = st.loc[st.status.str.startswith("ausente"), "acc"]
open("udaeobacter/acc_extra_manter.txt", "w").write("\n".join(manter) + "\n")
print(f"\n{len(manter)} extras absent from GTDB -> udaeobacter/acc_extra_manter.txt (genus needs confirming)")
