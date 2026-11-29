#!/usr/bin/env bash
# Step 1 - Ca. Udaeobacter: listing (GTDB + NCBI) -> download -> CheckM2 -> duplicate removal -> final lists
# Run from the project folder, with 00_feasibility.py and 01b_quality_table.py alongside.
#
# Environments (once; libmamba avoids the endless "Solving environment"):
#   conda create -n pan     -c conda-forge -c bioconda --solver libmamba ncbi-datasets-cli skani pandas unzip
#   conda create -n checkm2 -c conda-forge -c bioconda --solver libmamba checkm2
#   $RUN checkm2 checkm2 database --download --path "$HOME/db"      # ~3 GB
#
# Uso:  conda activate pan && bash 01_download_qc.sh [threads] [release_gtdb]
set -euo pipefail
if [[ -z "${RUN:-}" ]]; then command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"; fi
echo ">> environments via: $RUN"
THREADS="${1:-8}"
REL="${2:-232}"
CHECKM2_DB="${CHECKM2_DB:-$(ls "$HOME"/db/CheckM2_database/*.dmnd 2>/dev/null | head -1 || true)}"
OUT="udaeobacter"
mkdir -p "$OUT"/{download,genomas,checkm2} logs

# 0) Current GTDB metadata (falls back to R226 if R$REL is unavailable)
if [[ ! -s viabilidade/Udaeobacter_genomas.tsv ]] || ! grep -q "r${REL}" viabilidade/.release 2>/dev/null; then
  if python3 viabilidade_pangenoma.py --release "$REL" 2>&1 | tee logs/00_viabilidade.log; then
    echo "r${REL}" > viabilidade/.release
  else
    echo ">> R${REL} unavailable; using R226" | tee -a logs/00_feasibility.log
    rm -f "viabilidade/bac120_metadata_r${REL}.tsv.gz"*
    python3 viabilidade_pangenoma.py --release 226 2>&1 | tee -a logs/00_viabilidade.log
    echo "r226" > viabilidade/.release
  fi
fi

# 1) Accession lists: GTDB plus NCBI extras not yet in GTDB
python3 01b_quality_table.py listas --gtdb viabilidade/Udaeobacter_genomas.tsv \
        --ncbi viabilidade/Udaeobacter_ncbi.tsv --out "$OUT"

# 2) Download (dehydrated + rehydrate = resumable)
if [[ ! -f "$OUT/download/.ok" ]]; then
  datasets download genome accession --inputfile "$OUT/acc_todos.txt" --include genome \
           --dehydrated --filename "$OUT/download/pacote.zip"
  unzip -oq "$OUT/download/pacote.zip" -d "$OUT/download"
  datasets rehydrate --directory "$OUT/download" --max-workers "$THREADS"
  touch "$OUT/download/.ok"
fi
for d in "$OUT"/download/ncbi_dataset/data/GC*; do
  acc=$(basename "$d"); f=$(ls "$d"/*.fna 2>/dev/null | head -1 || true)
  [[ -n "$f" && ! -e "$OUT/genomas/${acc}.fna" ]] && cp "$f" "$OUT/genomas/${acc}.fna" || true
done
echo ">> $(ls "$OUT"/genomas/*.fna | wc -l) genomes downloaded of $(wc -l < "$OUT/acc_todos.txt") pedidos"
comm -23 <(sort "$OUT/acc_todos.txt") <(ls "$OUT"/genomas | sed 's/\.fna$//' | sort) > "$OUT/acc_faltando.txt" || true
[[ -s "$OUT/acc_faltando.txt" ]] && echo ">> faltando (suprimidos/retirados?): $(wc -l < "$OUT/acc_faltando.txt") -> $OUT/acc_faltando.txt"

# 3) Uniform CheckM2 (do not trust the deposited values)
if [[ ! -s "$OUT/checkm2/quality_report.tsv" ]]; then
  [[ -z "$CHECKM2_DB" ]] && { echo "Defina CHECKM2_DB=/caminho/uniref100.KO.1.dmnd"; exit 1; }
  $RUN checkm2 checkm2 predict -i "$OUT/genomas" -x fna -o "$OUT/checkm2" \
        --threads "$THREADS" --database_path "$CHECKM2_DB" --force 2>&1 | tee logs/03_checkm2.log
fi

# 4) All-against-all ANI (skani) to find the same MAG deposited more than once
[[ -s "$OUT/skani_triangle.tsv" ]] || \
  skani triangle -t "$THREADS" -E "$OUT"/genomas/*.fna > "$OUT/skani_triangle.tsv" 2> logs/04_skani.log

# 5) Final table plus MQ70/HQ lists without duplicates
python3 01b_quality_table.py final --out "$OUT" --gtdb viabilidade/Udaeobacter_genomas.tsv \
        --ncbi viabilidade/Udaeobacter_ncbi.tsv | tee logs/05_final.log
