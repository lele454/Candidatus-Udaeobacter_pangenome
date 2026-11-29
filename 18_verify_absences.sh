#!/usr/bin/env bash
# 18_verify_absences.sh - is an "absence" a real absence or an annotation failure?
#
# The original annotation covered families with prevalence >= 10% and kept only hits
# above the KOfam adaptive threshold. Claiming that catalase does not exist requires
# both relaxed: ALL families, and hits below the threshold.
#
# Runs KofamScan with the profiles of interest only, over all representatives,
# and reports hits above and below the threshold.
#
# Uso:
#   bash 18_verify_absences.sh
#   PROFILES=/caminho/profiles KOLIST=/caminho/ko_list bash 18_verify_absences.sh
set -euo pipefail

PAN="${PAN:-$HOME/Pan}"
OUT="${OUT:-$PAN/verificacao}"
CPU="${CPU:-4}"

if [[ -z "${RUN:-}" ]]; then
  command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"
fi
EXEC=$(command -v exec_annotation || true)
if [[ -z "$EXEC" ]]; then
  for amb in ${KOFAM_ENV:-} kofamscan kofam annotation pan base; do
    [[ -z "$amb" ]] && continue
    if $RUN "$amb" which exec_annotation >/dev/null 2>&1; then
      EXEC="$RUN $amb exec_annotation"
      echo ">> exec_annotation in environment '$amb'"
      break
    fi
  done
fi
if [[ -z "$EXEC" ]]; then
  echo "ERROR: exec_annotation not found. Available environments:"
  micromamba env list 2>/dev/null || conda env list 2>/dev/null || true
  echo "Run with: KOFAM_ENV=<environment> bash 18_verify_absences.sh"
  exit 1
fi

# --- perfis e lista de KOs do KofamScan
if [[ -z "${PROFILES:-}" ]]; then
  PROFILES=$( { find "$HOME" -maxdepth 6 -type d -name profiles 2>/dev/null || true; } | head -1 )
fi
if [[ -z "${KOLIST:-}" ]]; then
  KOLIST=$( { find "$HOME" -maxdepth 6 -type f -name ko_list 2>/dev/null || true; } | head -1 )
fi
[[ -d "${PROFILES:-}" ]] || { echo "ERROR: KofamScan 'profiles' folder not found."
  echo "      Passe PROFILES=/caminho/profiles"; exit 1; }
[[ -f "${KOLIST:-}" ]] || { echo "ERROR: 'ko_list' not found. Pass KOLIST=/path/ko_list"; exit 1; }
echo ">> profiles: $PROFILES"
echo ">> ko_list:  $KOLIST"

# --- FASTA of the family representatives
FAA="${FAA:-}"
if [[ -z "$FAA" ]]; then
  for cand in "$PAN"/pangenoma/hq_id05/*.faa "$PAN"/pangenoma/hq_id05/flat/*.faa \
              "$PAN"/anotacao/*.faa "$PAN"/resultados/*.faa; do
    [[ -s "$cand" ]] && FAA="$cand" && break
  done
  if [[ -z "$FAA" ]]; then
    FAA=$( { find "$PAN" "$HOME" -maxdepth 5 -name "*.faa" -size +1M 2>/dev/null || true; } | head -1 )
  fi
fi
if [[ ! -s "${FAA:-}" ]]; then
  echo "ERROR: FASTA with the family representative sequences not found."
  echo "      Candidatos .faa no projeto:"
  { find "$PAN" "$HOME" -maxdepth 5 -name "*.faa" 2>/dev/null || true; } \
    | head -15 | while read -r x; do echo "        $x  ($(grep -c '^>' "$x") seqs)"; done
  echo "      Run again with: FAA=/correct/path.faa bash 18_verify_absences.sh"
  exit 1
fi
NSEQ=$(grep -c '^>' "$FAA")
echo ">> sequences: $FAA ($NSEQ proteins)"
MIN="${MIN_SEQ:-10000}"
if [[ "$NSEQ" -lt "$MIN" && -z "${FORCA:-}" ]]; then
  echo
  echo "STOP: $NSEQ sequences is too few. The HQ pangenome has ~26,144 families."
  echo "This file looks like the filtered subset of the original annotation"
  echo "(prevalence >= 10%), which is exactly what this verification needs to"
  echo "get around. Running on it would confirm the absences by construction."
  echo
  echo "Gere o conjunto completo de representantes:"
  echo "  $RUN pan ppanggolin fasta -p pangenoma/hq_id05/pangenome.h5 \\"
  echo "       --prot_families all --output pangenoma/hq_id05/repr"
  echo "and run again with FAA pointing at the .faa produced there."
  echo
  echo "To ignore this warning: FORCA=1 bash 18_verify_absences.sh"
  exit 1
fi

mkdir -p "$OUT/profiles"

# KOs a verificar: defesa contra peroxido, oxidases terminais, sideroforos
KOS="K03781 K03782 K03386 K03387 K00432 K24119 K05916 K03564 \
K04564 K04565 K00425 K00426 K00404 K00405 K00407 K02297 K02298 \
K03895 K04783 K02013 K02016 K06281 K01582"

rm -f "$OUT/profiles"/*.hmm "$OUT/ko_list_sub"
head -1 "$KOLIST" > "$OUT/ko_list_sub"
n=0
for k in $KOS; do
  if [[ -f "$PROFILES/$k.hmm" ]]; then
    cp "$PROFILES/$k.hmm" "$OUT/profiles/"
    grep -P "^$k\t" "$KOLIST" >> "$OUT/ko_list_sub" || true
    n=$((n+1))
  else
    echo "   WARNING: profile $k.hmm does not exist"
  fi
done
echo ">> $n profiles selected"

echo ">> running KofamScan (these profiles only; a few minutes)"
$EXEC -f detail -o "$OUT/hits_detalhe.txt" \
      -p "$OUT/profiles" -k "$OUT/ko_list_sub" \
      --cpu "$CPU" --tmp-dir "$OUT/tmp" "$FAA"

echo
echo "=============================================================="
echo "Hits ABOVE the adaptive threshold (marked with *):"
grep -P '^\*' "$OUT/hits_detalhe.txt" | awk '{print $3}' | sort | uniq -c | sort -rn
echo
echo "Hits BELOW the threshold, with E-value <= 1e-10 (divergent candidates):"
awk '$1!="*" && $1!="#" {print}' "$OUT/hits_detalhe.txt" \
  | awk '{ if ($5+0 <= 1e-10 && $4 != "") print $3 }' | sort | uniq -c | sort -rn
echo
echo ">> detalhe completo em $OUT/hits_detalhe.txt"
echo "   A KO with no hit at all, not even below threshold, is a confident absence."
