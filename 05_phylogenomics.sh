#!/usr/bin/env bash
# Step 5 - phylogenomic tree (GToTree + IQ-TREE).
# GToTree does not accept paths containing spaces, and the desktop folder has one.
# The step therefore runs in ~/udae_filo, with symlinks to the original files.
set -euo pipefail
if [[ -z "${RUN:-}" ]]; then command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"; fi
TH="${1:-4}"
U=udaeobacter; F=filogenia; W="$HOME/udae_filo"
mkdir -p "$W"/{prot,ext} "$F" logs
echo ">> environments via: $RUN | threads=$TH | space-free working path: $W"
$RUN gtotree which GToTree >/dev/null 2>&1 || {
  echo "ERROR: micromamba create -y -n gtotree -c conda-forge -c bioconda gtotree"; exit 1; }

# 1) outgroup (reuses what has already been downloaded)
if ! ls "$F"/externo/*.fna >/dev/null 2>&1; then
  : > "$F/externo/acc.txt" 2>/dev/null || { mkdir -p "$F/externo"; : > "$F/externo/acc.txt"; }
  for t in Chthoniobacter Terrimicrobium Opitutus Verrucomicrobium; do
    a=$($RUN pan datasets summary genome taxon "$t" --as-json-lines 2>/dev/null | head -1 \
        | grep -o '"accession":"[^"]*"' | head -1 | cut -d'"' -f4 || true)
    [[ -n "$a" ]] && echo "$a" >> "$F/externo/acc.txt"
  done
  $RUN pan datasets download genome accession --inputfile "$F/externo/acc.txt" --include genome \
       --filename "$F/externo/ext.zip" >>logs/05_externo.log 2>&1 || true
  [[ -s "$F/externo/ext.zip" ]] && $RUN pan unzip -oq "$F/externo/ext.zip" -d "$F/externo"
  for d in "$F"/externo/ncbi_dataset/data/GC*; do [[ -d "$d" ]] || continue
    g=$(ls "$d"/*.fna 2>/dev/null|head -1); [[ -n "$g" ]] && cp "$g" "$F/externo/$(basename "$d").fna"; done
fi

# 2) symlinks in a space-free path
rm -f "$W"/prot/*.faa "$W"/ext/*.fna
python3 -I - "$U" "$W" <<'PY'
import os, sys
import pandas as pd
U, W = sys.argv[1], sys.argv[2]
t = pd.read_csv(f"{U}/tabela_qualidade.tsv", sep="\t")
n = 0
for a in t.loc[t.MQ70, "acc"]:
    p = os.path.abspath(f"{U}/checkm2/protein_files/{a}.faa")
    if os.path.exists(p):
        os.symlink(p, f"{W}/prot/{a}.faa"); n += 1
print(f">> {n} proteomas ligados")
PY
for g in "$F"/externo/*.fna; do [[ -e "$g" ]] && ln -sf "$(realpath "$g")" "$W/ext/$(basename "$g")"; done
ls "$W"/prot/*.faa > "$W/prot.list"
ls "$W"/ext/*.fna  > "$W/ext.list" 2>/dev/null || : > "$W/ext.list"
echo ">> $(wc -l < "$W/prot.list") proteomas | $(wc -l < "$W/ext.list") outgroup genomes"
grep -q " " "$W/prot.list" && { echo "ERROR: paths still contain a space"; exit 1; }

# 3) GToTree (fast tree with FastTree; IQ-TREE follows on the alignment)
if ! ls "$W"/gtotree/Aligned_SCGs*.faa >/dev/null 2>&1; then
  echo ">> GToTree (74 marcadores de Bacteria; 30 a 90 min)..."
  args=(-A "$W/prot.list" -H Bacteria -j "$TH" -o "$W/gtotree")
  [[ -s "$W/ext.list" ]] && args+=(-f "$W/ext.list")
  $RUN gtotree GToTree "${args[@]}" >>logs/05_gtotree.log 2>&1 \
    || { echo "ERROR in GToTree:"; tail -25 logs/05_gtotree.log; exit 1; }
fi
ALN=$(ls "$W"/gtotree/Aligned_SCGs*.faa | head -1)
echo ">> alignment: $(grep -c '^>' "$ALN") taxa"

# 4) IQ-TREE (the executable name changes between versions)
IQ=""; for c in iqtree3 iqtree2 iqtree; do
  $RUN iqtree which "$c" >/dev/null 2>&1 && { IQ="$c"; break; }; done
[[ -n "$IQ" ]] || { echo "ERROR: no iqtree executable found"; exit 1; }
echo ">> IQ-TREE ($IQ): model selection + 1000 bootstraps; hours..."
if [[ ! -s "$W/arvore.treefile" ]]; then
  $RUN iqtree "$IQ" -s "$ALN" -m MFP -B 1000 -alrt 1000 -T "$TH" --prefix "$W/arvore" \
       >>logs/05_iqtree.log 2>&1 || { echo "ERROR in IQ-TREE:"; tail -20 logs/05_iqtree.log; exit 1; }
fi
cp "$W/arvore.treefile" "$F/" 2>/dev/null || true
cp "$W"/gtotree/*summary*.tsv "$F/" 2>/dev/null || true
echo ">> done. Results copied to $F/"
ls -lh "$F"/*.treefile "$F"/*summary*.tsv 2>/dev/null
