#!/usr/bin/env bash
# Step 2 - Ca. Udaeobacter pangenome with PPanGGOLiN.
#
# Three runs, with distinct purposes:
#   mq70  (161 genomes) -> main analysis
#   hq    ( 48 genomes) -> sensitivity to MAG quality
#   sprep (~97 genomes) -> one genome per GTDB species, controls the effect of
#                          uneven species sampling on the accessory fraction
#
# Clustering identity: the PPanGGOLiN default (0.8) is meant for species. Here AAI
# within the genus falls to 74%, so 0.8 would split orthologues of different species
# and inflate the accessory. We use 0.5 by default and sweep 0.5/0.6/0.7/0.8 on hq.
#
# Ambiente: micromamba create -y -n ppang -c conda-forge -c bioconda ppanggolin
# Uso: bash 02_pangenome.sh [threads] [identidade]
set -euo pipefail
if [[ -z "${RUN:-}" ]]; then command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"; fi
TH="${1:-4}"; ID="${2:-0.5}"; COV=0.8
U=udaeobacter; P=pangenoma
mkdir -p "$P" logs
echo ">> environments via: $RUN | threads=$TH | identity=$ID | coverage=$COV"
$RUN ppang which ppanggolin >/dev/null 2>&1 || {
  echo "ERROR: ppanggolin not found."
  echo "      micromamba create -y -n ppang -c conda-forge -c bioconda ppanggolin"; exit 1; }

# listas de organismos: nome <TAB> caminho do .fna
python3 -I - "$U" "$P" <<'PY'
import os, sys
import pandas as pd
U, P = sys.argv[1], sys.argv[2]
t = pd.read_csv(f"{U}/tabela_qualidade.tsv", sep="\t")
def grava(sub, nome):
    with open(f"{P}/{nome}.list", "w") as fh:
        for a in sub.acc:
            fh.write(f"{a}\t{os.path.abspath(f'{U}/genomas/{a}.fna')}\n")
    print(f">> {nome}: {len(sub)} genomes")
grava(t[t.MQ70], "mq70")
grava(t[t.HQ], "hq")
# one per species: the best-scoring one; genomes without a GTDB species enter as singletons
m = t[t.MQ70].copy()
m["sp"] = m.especie.fillna("sem_especie_" + m.acc)
grava(m.sort_values("score", ascending=False).drop_duplicates("sp"), "sprep")
PY

rodar() {  # $1 nome do conjunto  $2 identidade
  local nome="$1" id="$2" out="$P/${1}_id${2/./}"
  if [[ -s "$out/pangenome.h5" && -n "$(ls -A "$out/flat" 2>/dev/null)" ]]; then
    echo ">> $nome (id=$id): already done, skipping"; return; fi
  mkdir -p "$out"; echo ">> $nome (id=$id): anotando..."
  local L="logs/02_${nome}_id${2/./}.log"
  [[ -s "$out/pangenome.h5" ]] || $RUN ppang ppanggolin annotate --fasta "$P/${nome}.list" \
       -o "$out" --cpu "$TH" --force >>"$L" 2>&1
  echo "   agrupando (mmseqs2)..."
  $RUN ppang ppanggolin cluster -p "$out/pangenome.h5" --identity "$id" \
       --coverage "$COV" --cpu "$TH" -f >>"$L" 2>&1
  echo "   graph and partition..."
  $RUN ppang ppanggolin graph -p "$out/pangenome.h5" -f >>"$L" 2>&1
  $RUN ppang ppanggolin partition -p "$out/pangenome.h5" --cpu "$TH" -f >>"$L" 2>&1
  echo "   output files..."
  $RUN ppang ppanggolin write_pangenome -p "$out/pangenome.h5" -o "$out/flat" \
       --csv --Rtab --stats --partitions --force >>"$L" 2>&1 \
  || $RUN ppang ppanggolin write -p "$out/pangenome.h5" -o "$out/flat" \
       --csv --Rtab --stats --partitions --force >>"$L" 2>&1 \
  || { echo "ERROR writing the output of $nome; see $L"; tail -15 "$L"; return 1; }
  $RUN ppang ppanggolin info -p "$out/pangenome.h5" --content 2>/dev/null | sed 's/^/   /' || true
}

# principal e controles, na identidade escolhida
rodar mq70  "$ID"
rodar hq    "$ID"
rodar sprep "$ID"

# identity sweep, on the hq set only (cheap) to show the effect of the parameter
for i in 0.6 0.7 0.8; do rodar hq "$i"; done

echo
echo ">> rarefaction curve of the main set (may take a while)..."
O="$P/mq70_id${ID/./}"
[[ -d "$O/rarefaction" ]] || $RUN ppang ppanggolin rarefaction -p "$O/pangenome.h5" \
     -o "$O/rarefaction" --cpu "$TH" >>"logs/02_rarefacao.log" 2>&1 \
  || { echo "   rarefaction failed; see logs/02_rarefacao.log"; tail -10 logs/02_rarefacao.log; }
echo ">> pronto. Resumos em $P/*/flat/pangenome_summary.txt"
