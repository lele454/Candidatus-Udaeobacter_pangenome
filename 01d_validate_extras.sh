#!/usr/bin/env bash
# Confirms whether the NCBI extras really are Ca. Udaeobacter (AAI with EzAAI + ANI from skani).
#
# Lean version: instead of all-against-all AAI over the 158 GTDB genomes (~12,400 pairs),
# it uses a sample of references (--ref-n, default 40) to estimate the AAI range
# within the genus. That is enough for the threshold and cuts the cost about tenfold.
# Progress is printed to the screen (the previous version only wrote to the log and looked stuck).
#
# Criterion: an extra is accepted if
#   (a) ANI >= 95% and AF >= 50% against some GTDB Udaeobacter (same species), OR
#   (b) its mean AAI against the references is >= the 5th percentile of the mean AAI
#       observed among the references themselves.
#
# Environment (once): micromamba create -y -n ezaai -c conda-forge -c bioconda ezaai
# Uso: bash 01d_validate_extras.sh [threads] [ref_n]
set -euo pipefail
if [[ -z "${RUN:-}" ]]; then command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"; fi
THREADS="${1:-4}"
REF_N="${2:-40}"
U=udaeobacter
QR="$U/checkm2/quality_report.tsv"
[[ -s "$QR" ]] || { echo "Missing $QR: run CheckM2 first"; exit 1; }
[[ -s "$U/skani_triangle.tsv" ]] || { echo "Missing $U/skani_triangle.tsv: run 01_download_qc.sh first"; exit 1; }
mkdir -p "$U/aai/db_ref" "$U/aai/db_extra" logs
echo ">> environments via: $RUN | threads=$THREADS | sampled references=$REF_N"

# lists: sampled references (MQ70, deterministic sample) and extras to test (MQ70)
python3 -I - "$QR" "$U/acc_gtdb.txt" "$U/acc_extra_manter.txt" "$U/aai" "$REF_N" <<'PY'
import sys, pandas as pd
qr, fg, fe, out, n = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
q = pd.read_csv(qr, sep="\t")
ok = set(q.loc[(q.Completeness >= 70) & (q.Contamination <= 10), "Name"])
gtdb = [l.strip() for l in open(fg) if l.strip() and l.strip() in ok]
ref = sorted(pd.Series(gtdb).sample(min(n, len(gtdb)), random_state=42))
ex  = [l.strip() for l in open(fe) if l.strip()]
tes = [a for a in ex if a in ok]
open(f"{out}/refs_usadas.txt", "w").write("\n".join(ref) + "\n")
open(f"{out}/extras_testar.txt", "w").write("\n".join(tes) + "\n")
print(f">> {len(gtdb)} GTDB genomes in MQ70; {len(ref)} used as references")
print(f">> {len(tes)} of {len(ex)} extras pass MQ70 and will be tested")
PY

if ! $RUN ezaai which ezaai >/dev/null 2>&1; then
  echo "ERROR: cannot call ezaai through '$RUN ezaai'."
  echo "      Create the environment:  micromamba create -y -n ezaai -c conda-forge -c bioconda ezaai"
  exit 1
fi

extrair() {  # $1 list  $2 destination  $3 label
  local n=$(wc -l < "$1") i=0
  while read -r a; do
    i=$((i+1)); [[ -z "$a" ]] && continue
    if [[ ! -s "$2/$a.db" ]]; then
      printf "\r   %s: extraindo %d/%d (%s)   " "$3" "$i" "$n" "$a"
      if ! $RUN ezaai ezaai extract -i "$U/genomas/$a.fna" -o "$2/$a.db" -l "$a" \
              -t "$THREADS" >> logs/01d_ezaai.log 2>&1; then
        printf "\n"; echo "ERROR extracting $a. Last lines of logs/01d_ezaai.log:"
        tail -15 logs/01d_ezaai.log; exit 1
      fi
    fi
  done < "$1"
  printf "\r   %s: %d/%d done%-30s\n" "$3" "$n" "$n" ""
}
extrair "$U/aai/refs_usadas.txt"   "$U/aai/db_ref"   "references"
extrair "$U/aai/extras_testar.txt" "$U/aai/db_extra" "extras"

nr=$(ls "$U/aai/db_ref"/*.db 2>/dev/null | wc -l); ne=$(ls "$U/aai/db_extra"/*.db 2>/dev/null | wc -l)
echo ">> AAI references x references (~$((nr*(nr-1)/2)) pairs)..."
if [[ ! -s "$U/aai/ref_vs_ref.tsv" ]]; then
  $RUN ezaai ezaai calculate -i "$U/aai/db_ref" -j "$U/aai/db_ref" \
       -o "$U/aai/ref_vs_ref.tsv" -t "$THREADS" >> logs/01d_ezaai.log 2>&1 \
    || { echo "ERROR in calculate (ref x ref):"; tail -15 logs/01d_ezaai.log; exit 1; }
fi
echo ">> AAI extras x references (~$((ne*nr)) pairs)..."
if [[ ! -s "$U/aai/extra_vs_ref.tsv" ]]; then
  $RUN ezaai ezaai calculate -i "$U/aai/db_extra" -j "$U/aai/db_ref" \
       -o "$U/aai/extra_vs_ref.tsv" -t "$THREADS" >> logs/01d_ezaai.log 2>&1 \
    || { echo "ERROR in calculate (extra x ref):"; tail -15 logs/01d_ezaai.log; exit 1; }
fi

python3 -I 01d_decide_extras.py | tee logs/01d_decisao.log
