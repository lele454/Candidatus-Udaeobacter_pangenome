#!/usr/bin/env bash
# 09_type_species.sh - fits the type species genome ("Ca. Udaeobacter copiosus")
#              into the phylogenomics, without touching the pangenome.
#
# Uso:
#   bash 09_type_species.sh /path/to/copiosus.fna
#
# Runs entirely inside ~/Pan. No path may contain a space: GToTree refuses.
# If PAN contains a space, the script warns and stops.
set -euo pipefail

TIPO="${1:?informe o caminho do FASTA da especie-tipo}"
PAN="${PAN:-$HOME/Pan}"
GEN="${GEN:-$PAN/udaeobacter/genomas}"     # folder with the study .fna/.fna.gz files
TRAB="${TRAB:-$PAN/filogenia_tipo}"
CPU="${CPU:-4}"

if [[ -z "${RUN:-}" ]]; then
  command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"
fi

case "$PAN$TRAB$GEN" in
  *" "*) echo "ERROR: the path contains a space; GToTree does not accept it."
         echo "      PAN=$PAN"; exit 1;;
esac
[[ -s "$TIPO" ]] || { echo "ERROR: $TIPO does not exist or is empty"; exit 1; }
[[ -d "$GEN"  ]] || { echo "ERROR: genome folder not found at $GEN."
                      echo "      Passe o caminho certo:  GEN=/caminho bash 09_type_species.sh ..."; exit 1; }

mkdir -p "$TRAB/fna" "$TRAB/logs"
echo ">> area de trabalho: $TRAB"

# --- 1. symlinks to the study genomes, plus the type species
rm -f "$TRAB"/fna/*
n=0
while IFS= read -r -d '' f; do
  ln -sf "$f" "$TRAB/fna/$(basename "$f")"
  n=$((n+1))
done < <(find "$GEN" -maxdepth 2 \( -name '*.fna' -o -name '*.fna.gz' \) -print0)
echo ">> $n study genomes"

ext="fna"; [[ "$TIPO" == *.gz ]] && ext="fna.gz"
cp -f "$TIPO" "$TRAB/fna/UDAEOBACTER_COPIOSUS_TIPO.$ext"
echo ">> + especie-tipo"

ls -d "$TRAB"/fna/* > "$TRAB/lista_fna.txt"
echo ">> $(wc -l < "$TRAB/lista_fna.txt") genomes in total"

# --- 2. quality of the type species genome
echo ">> CheckM2 na especie-tipo"
mkdir -p "$TRAB/checkm2_in"
rm -f "$TRAB"/checkm2_in/*
if [[ "$ext" == "fna.gz" ]]; then
  gunzip -c "$TRAB/fna/UDAEOBACTER_COPIOSUS_TIPO.$ext" > "$TRAB/checkm2_in/tipo.fna"
else
  cp -f "$TRAB/fna/UDAEOBACTER_COPIOSUS_TIPO.$ext" "$TRAB/checkm2_in/tipo.fna"
fi
systemd-run --user --scope -p MemoryMax=12G \
  $RUN checkm2 checkm2 predict --threads 2 --lowmem -x fna \
    -i "$TRAB/checkm2_in" -o "$TRAB/checkm2" --force \
    > "$TRAB/logs/checkm2.log" 2>&1 || {
      echo "   WARNING: CheckM2 failed; see $TRAB/logs/checkm2.log"; }
[[ -s "$TRAB/checkm2/quality_report.tsv" ]] && \
  awk -F'\t' 'NR==1||NR==2{print "   "$1"  comp="$2"  cont="$3}' \
      "$TRAB/checkm2/quality_report.tsv"

# --- 3. GToTree: 74 bacterial single-copy markers
echo ">> GToTree (pode levar algumas horas)"
cd "$TRAB"
$RUN gtotree GToTree -f lista_fna.txt -H Bacteria -j "$CPU" -n 2 \
     -o gtotree -T FastTree > logs/gtotree.log 2>&1
ALN="gtotree/Aligned_SCGs_mod_names.faa"
[[ -s "$ALN" ]] || { echo "ERROR: GToTree did not produce $ALN; see logs/gtotree.log"; exit 1; }
echo ">> alinhamento: $(grep -c '^>' "$ALN") taxa"

# --- 4. IQ-TREE with the model already chosen (do not rerun ModelFinder)
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)
[[ -n "$IQ" ]] || IQ="$RUN iqtree iqtree3"
echo ">> IQ-TREE LG+F+I+G4 (UFBoot 1000 + SH-aLRT 1000)"
$IQ -s "$ALN" -m LG+F+I+G4 -B 1000 -alrt 1000 -T "$CPU" \
    --prefix arvore3 -redo > logs/iqtree.log 2>&1
echo ">> pronto: $TRAB/arvore3.treefile"
echo
echo "Agora, de dentro de $PAN:"
echo "  micromamba run -n pan python3 07_fig_tree.py --base . --tree $TRAB/arvore3.treefile"
