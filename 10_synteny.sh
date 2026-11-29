#!/usr/bin/env bash
# 10_synteny.sh - all-against-all translated alignment for macrosynteny.
#
# Uses promer (MUMmer4), not nucmer or minimap2: between clades the nucleotide
# identity falls below what those two align reliably, and six-frame alignment is
# also independent of the gene calls, which are poorest in exactly the most
# contiguous genomes.
#
# Uso:
#   bash 10_synteny.sh                      # uses the four default genomes
#   bash 10_synteny.sh ACC1 ACC2 ACC3       # outro conjunto
set -euo pipefail

PAN="${PAN:-$HOME/Pan}"
GEN="${GEN:-$PAN/udaeobacter/genomas}"
OUT="${OUT:-$PAN/sintenia}"

# two from C1 and two from C2, the four most contiguous HQ genomes of the set
MODO="${MODO:---mumreference}"   # --maxmatch for more anchors between clades
PADRAO=(GCA_963805485.1 GCA_963776065.1 GCA_963735805.1 GCA_963745525.1)
if [[ $# -gt 0 ]]; then ACCS=("$@"); else ACCS=("${PADRAO[@]}"); fi

if [[ -z "${RUN:-}" ]]; then
  command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"
fi
PROMER=$(command -v promer || true)
COORDS=$(command -v show-coords || true)
DFILT=$(command -v delta-filter || true)
if [[ -z "$PROMER" ]]; then PROMER="$RUN pan promer"; COORDS="$RUN pan show-coords"
                            DFILT="$RUN pan delta-filter"; fi

# delta-filter: without it every repeat aligns against all of its copies in
# qualquer orientacao, e o resultado vira ruido. -1 mantem o mapeamento
# one-to-one (global LIS, resolves ambiguity); -l is the minimum length.
FILTRO="${FILTRO:--1 -l 500}"

case "$PAN$GEN$OUT" in *" "*) echo "ERROR: space in the path"; exit 1;; esac
mkdir -p "$OUT/coords" "$OUT/logs"

# --- contig lengths, to compute the aligned fraction
for A in "${ACCS[@]}"; do
  F="$GEN/$A.fna"
  [[ -s "$F" ]] || { echo "ERROR: $F not found"; exit 1; }
  awk '/^>/{if(n)print n"\t"L; n=substr($1,2); L=0; next}{L+=length($0)}
       END{if(n)print n"\t"L}' "$F" > "$OUT/$A.lengths.tsv"
  echo ">> $A: $(wc -l < "$OUT/$A.lengths.tsv") contigs, \
$(awk -F'\t' '{s+=$2}END{printf "%.2f Mb", s/1e6}' "$OUT/$A.lengths.tsv")"
done

# --- pairwise promer (all combinations, no repeats)
n=${#ACCS[@]}
for ((i=0; i<n; i++)); do
  for ((j=i+1; j<n; j++)); do
    A="${ACCS[i]}"; B="${ACCS[j]}"
    P="$OUT/${A}__${B}"
    echo ">> promer $A x $B"
    $PROMER $MODO -p "$P" "$GEN/$A.fna" "$GEN/$B.fna" \
      > "$OUT/logs/${A}__${B}.log" 2>&1
    bruto=$(grep -c . "$P.delta" || true)
    $DFILT $FILTRO "$P.delta" > "$P.filtered.delta" 2>> "$OUT/logs/${A}__${B}.log"
    $COORDS -T -H -c -l "$P.filtered.delta" > "$OUT/coords/${A}__${B}.coords.tsv"
    mv -f "$P.filtered.delta" "$OUT/${A}__${B}.delta"
    rm -f "$P.delta"
    echo "   $(wc -l < "$OUT/coords/${A}__${B}.coords.tsv") alinhamentos apos filtro"
  done
done

echo
echo ">> coordenadas em $OUT/coords/"
echo ">> agora:  micromamba run -n pan python3 11_fig_synteny.py --base $PAN"
