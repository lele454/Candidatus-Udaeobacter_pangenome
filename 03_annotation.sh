#!/usr/bin/env bash
# Step 3 - functional annotation of the gene families (hq set, 48 genomes).
#
# Why hq and not mq70: to claim that a biosynthetic pathway is ABSENT you need a
# complete genome. In mq70 (median completeness 85%) absence is ambiguous.
# Also the mq70 h5 is corrupted; the hq one is intact.
#
# Annotates only families present in >= 10% of genomes (~4,470 of 26,144). Rare cloud
# families carry no complete biosynthetic pathway and would multiply runtime sixfold.
#
# Environments (once):
#   micromamba create -y -n kofam  -c conda-forge -c bioconda kofamscan
#   micromamba create -y -n amrf   -c conda-forge -c bioconda ncbi-amrfinderplus
# Uso: bash 03_annotation.sh [threads]
set -euo pipefail
if [[ -z "${RUN:-}" ]]; then command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"; fi
TH="${1:-4}"
P=pangenoma/hq_id05; A=anotacao; DB=~/db
mkdir -p "$A" logs "$DB"
echo ">> environments via: $RUN | threads=$TH"

# 1) representative sequence of each gene family
if ! ls "$A"/familias_todas.faa >/dev/null 2>&1; then
  echo ">> exporting family representatives..."
  $RUN ppang ppanggolin fasta -p "$P/pangenome.h5" --prot_families all \
       -o "$A/fasta" -f >>logs/03_fasta.log 2>&1 \
    || { echo "ERROR in ppanggolin fasta:"; tail -15 logs/03_fasta.log; exit 1; }
  f=$(find "$A/fasta" -name "*.faa" | head -1)
  [[ -n "$f" ]] || { echo "ERROR: no .faa produced in $A/fasta"; ls -R "$A/fasta"; exit 1; }
  cp "$f" "$A/familias_todas.faa"
  echo "   $(grep -c '^>' "$A/familias_todas.faa") families exported"
fi

# 2) filter to families present in >= 10% of genomes
if [[ ! -s "$A/familias_freq10.faa" ]]; then
  python3 -I - "$P/flat/gene_presence_absence.Rtab" "$A/familias_todas.faa" "$A/familias_freq10.faa" <<'PY'
import sys
import pandas as pd
rtab, entra, sai = sys.argv[1], sys.argv[2], sys.argv[3]
d = pd.read_csv(rtab, sep="\t", index_col=0)
ng = d.shape[1]; freq = d.sum(axis=1)
manter = set(freq[freq >= 0.10 * ng].index.astype(str))
print(f">> {len(manter)} of {len(freq)} families with frequency >= 10% ({ng} genomes)")
n = 0; escrevendo = False
with open(entra) as fi, open(sai, "w") as fo:
    for linha in fi:
        if linha.startswith(">"):
            nome = linha[1:].split()[0]
            escrevendo = nome in manter or nome.split("|")[-1] in manter
            n += escrevendo
        if escrevendo:
            fo.write(linha)
print(f">> {n} sequences written (if 0, the FASTA names do not match the Rtab)")
PY
  grep -c '^>' "$A/familias_freq10.faa" >/dev/null || { echo "ERROR: filtered FASTA is empty"; exit 1; }
fi

# 3) KofamScan: KO -> KEGG pathways -> auxotrophies
if [[ ! -s "$DB/kofam/ko_list" ]]; then
  echo ">> baixando banco do KofamScan (~400 MB comprimido)..."
  mkdir -p "$DB/kofam" && cd "$DB/kofam"
  wget -c -q --show-progress ftp://ftp.genome.jp/pub/db/kofam/ko_list.gz
  wget -c -q --show-progress ftp://ftp.genome.jp/pub/db/kofam/profiles.tar.gz
  gunzip -f ko_list.gz && tar -xzf profiles.tar.gz && rm -f profiles.tar.gz
  cd - >/dev/null
fi
if [[ ! -s "$A/kofam.tsv" ]]; then
  echo ">> KofamScan ($(grep -c '^>' "$A/familias_freq10.faa") sequences; takes hours)..."
  mkdir -p "$A/tmp_kofam"
  $RUN kofam exec_annotation -o "$A/kofam.tsv" -p "$DB/kofam/profiles" -k "$DB/kofam/ko_list" \
       --cpu "$TH" -f detail-tsv --tmp-dir "$A/tmp_kofam" "$A/familias_freq10.faa" \
       >>logs/03_kofam.log 2>&1 || { echo "ERROR in KofamScan:"; tail -15 logs/03_kofam.log; exit 1; }
  rm -rf "$A/tmp_kofam"
fi

# 4) AMRFinderPlus: resistoma
if [[ ! -s "$A/amr.tsv" ]]; then
  echo ">> AMRFinderPlus..."
  $RUN amrf amrfinder -u >>logs/03_amr.log 2>&1 || true   # baixa/atualiza o banco
  $RUN amrf amrfinder -p "$A/familias_freq10.faa" -o "$A/amr.tsv" --threads "$TH" --plus \
       >>logs/03_amr.log 2>&1 || { echo "WARNING: AMRFinder failed; see logs/03_amr.log"; tail -10 logs/03_amr.log; }
fi

echo
echo ">> pronto:"
echo "   $A/kofam.tsv   $(awk -F'\t' '$1=="*"' "$A/kofam.tsv" 2>/dev/null | wc -l) significant KO assignments"
echo "   $A/amr.tsv     $(($(wc -l < "$A/amr.tsv" 2>/dev/null || echo 1)-1)) resistance hits"
echo "   keep kofam.tsv and amr.tsv (compressed) together with the hq Rtab"
