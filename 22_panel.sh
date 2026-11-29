#!/usr/bin/env bash
# 22_panel.sh - targeted scan of a KO panel over ALL gene families.
#
# Same logic as 18: the original annotation covered only families with prevalence
# >= 10% and only hits above the threshold. A trait present in few genomes (the
# H2 operon was in 5 of 48) goes unnoticed there. This script runs KofamScan
# with the panel profiles only, but over all 26,144 representatives, and keeps
# hits both above AND below the threshold.
#
# Uso:
#   bash 22_panel.sh pgp
#   bash 22_panel.sh carbono
#   PROFILES=/caminho/profiles KOLIST=/caminho/ko_list bash 22_panel.sh pgp
set -euo pipefail

PAINEL="${1:-}"
case "$PAINEL" in
  pgp|carbono|mureina|divisao) ;;
  *) echo "Uso: bash 22_panel.sh {pgp|carbono|mureina|divisao}"; exit 1 ;;
esac

PAN="${PAN:-$HOME/Pan}"
OUT="${OUT:-$PAN/paineis/$PAINEL}"
CPU="${CPU:-4}"

if [[ -z "${RUN:-}" ]]; then
  command -v micromamba >/dev/null && RUN="micromamba run -n" || RUN="conda run -n"
fi
EXEC=$(command -v exec_annotation || true)
if [[ -z "$EXEC" ]]; then
  for amb in ${KOFAM_ENV:-} kofam kofamscan annotation pan base; do
    [[ -z "$amb" ]] && continue
    if $RUN "$amb" which exec_annotation >/dev/null 2>&1; then
      EXEC="$RUN $amb exec_annotation"
      echo ">> exec_annotation in environment '$amb'"
      break
    fi
  done
fi
[[ -n "$EXEC" ]] || { echo "ERROR: exec_annotation not found."
  micromamba env list 2>/dev/null || conda env list 2>/dev/null || true
  echo "Run with: KOFAM_ENV=<environment> bash 22_panel.sh $PAINEL"; exit 1; }

# --- perfis e ko_list
[[ -n "${PROFILES:-}" ]] || PROFILES=$( { find "$HOME" -maxdepth 6 -type d -name profiles 2>/dev/null || true; } | head -1 )
[[ -n "${KOLIST:-}" ]]   || KOLIST=$( { find "$HOME" -maxdepth 6 -type f -name ko_list 2>/dev/null || true; } | head -1 )
[[ -d "${PROFILES:-}" ]] || { echo "ERROR: 'profiles' not found. Pass PROFILES=/path/profiles"; exit 1; }
[[ -f "${KOLIST:-}" ]]   || { echo "ERROR: 'ko_list' not found. Pass KOLIST=/path/ko_list"; exit 1; }
echo ">> profiles: $PROFILES"
echo ">> ko_list:  $KOLIST"

# --- FASTA: must be the COMPLETE set of representatives
FAA="${FAA:-}"
if [[ -z "$FAA" ]]; then
  for cand in "$PAN"/anotacao/familias_todas.faa "$PAN"/pangenoma/hq_id05/repr/*.faa \
              "$PAN"/pangenoma/hq_id05/*.faa; do
    [[ -s "$cand" ]] && FAA="$cand" && break
  done
fi
[[ -s "${FAA:-}" ]] || { echo "ERROR: FASTA of the representatives not found."
  { find "$PAN" -maxdepth 5 -name "*.faa" 2>/dev/null || true; } | head -15 \
    | while read -r x; do echo "   $x ($(grep -c '^>' "$x") seqs)"; done
  echo "Run with FAA=/path/familias_todas.faa"; exit 1; }
NSEQ=$(grep -c '^>' "$FAA")
echo ">> sequencias: $FAA ($NSEQ proteinas)"
MIN="${MIN_SEQ:-10000}"
if [[ "$NSEQ" -lt "$MIN" && -z "${FORCA:-}" ]]; then
  echo
  echo "STOP: $NSEQ sequences is too few. The HQ pangenome has ~26,144 families."
  echo "This file is the filtered subset (prevalence >= 10%), which is exactly"
  echo "what this panel needs to get around: running on it would make the"
  echo "absence of any rare trait true by construction."
  echo "Point FAA at anotacao/familias_todas.faa. To ignore: FORCA=1"
  exit 1
fi

mkdir -p "$OUT/profiles"

# ----------------------------------------------------------------- paineis
# pgp: os quatro mecanismos canonicos de promocao de crescimento vegetal,
#      plus N cycling and biocontrol. Siderophore enters as an internal
#      control: its absence across the genus is already established.
if [[ "$PAINEL" == "pgp" ]]; then
read -r -d '' TABELA <<'EOT' || true
K02588	nifH, nitrogenase ferro
K02586	nifD, nitrogenase MoFe alfa
K02591	nifK, nitrogenase MoFe beta
K02587	nifE, maturacao do cofator
K02592	nifN, maturacao do cofator
K01505	acdS, ACC desaminase
K04103	ipdC, indolpiruvato descarboxilase (AIA)
K00466	iaaM, triptofano 2-monooxigenase (AIA)
K01426	iaaH, amidase (AIA)
K01501	nitrilase (AIA)
K01593	descarboxilase de aminoacido aromatico (triptamina)
K01077	phoA, fosfatase alcalina
K01113	phoD, fosfatase alcalina D
K01083	3-fitase
K01093	4-fitase / fitase de inositol-hexafosfato
K00117	gcd, glicose desidrogenase quinoproteica (acido gluconico)
K06136	pqqB, biossintese de PQQ
K06137	pqqC, biossintese de PQQ
K06139	pqqE, biossintese de PQQ
K03894	iucA, biossintese de sideroforo (controle)
K03895	iucC, biossintese de sideroforo (controle)
K01183	quitinase (biocontrole)
K01199	glucano endo-1,3-beta-glicosidase (biocontrole)
K00004	budC, acetoina redutase (2,3-butanodiol)
K10944	amoA, amonia monooxigenase
K00368	nirK, nitrito redutase
K00376	nosZ, oxido nitroso redutase
K01428	ureC, urease alfa
EOT
# carbono: what it eats. TonB-dependent transporters (which in
#          Verrucomicrobiota and Bacteroidetes take up glycan, not siderophore),
#          parede vegetal, parede fungica, necromassa bacteriana e aromaticos
#          derivados de lignina.
elif [[ "$PAINEL" == "carbono" ]]; then
read -r -d '' TABELA <<'EOT' || true
K03832	tonB
K03561	exbB
K03559	exbD
K02014	receptor de membrana externa dependente de TonB
K01179	endoglucanase (celulose)
K01188	beta-glicosidase
K05349	beta-glicosidase periplasmica
K01181	endo-1,4-beta-xilanase
K01198	xilan 1,4-beta-xilosidase
K01209	alfa-L-arabinofuranosidase
K01728	pectato liase
K01184	poligalacturonase
K01051	pectinesterase
K01192	beta-manosidase
K01183	quitinase (parede fungica)
K01207	nagZ, beta-N-acetil-hexosaminidase
K01176	alfa-amilase
K00688	glicogenio fosforilase
K01448	amidase de N-acetilmuramoil-L-alanina (necromassa)
K01185	lisozima
K02025	permease ABC de acucar
K02026	permease ABC de acucar
K10112	ATPase ABC de acucar
K00448	protocatecuato 3,4-dioxigenase alfa
K00449	protocatecuato 3,4-dioxigenase beta
K03381	catecol 1,2-dioxigenase
K01061	hidrolase de aromatico halogenado
K00540	oxidorredutase de aromatico
EOT
# mureina: the muramoyl amidase is exported in 4 of 6 families, but in a
#          Gram-negativo sinal Sec leva ao PERIPLASMA, e as amidases de
#          maintenance of the cell's own wall (AmiA/B/C) carry one too. What
#          manutencao de nutricao e a rota citoplasmatica de reciclagem: se
#          AmpG, AnmK, MurQ, NagA e NagB estao todos la, a amidase alimenta
#          self-recycling and not diet. The two anchors are included for
#          conferencia contra a corrida anterior.
elif [[ "$PAINEL" == "mureina" ]]; then
read -r -d '' TABELA <<'EOT' || true
K01448	amidase de N-acetilmuramoil-L-alanina (ancora)
K01207	nagZ, beta-N-acetil-hexosaminidase (ancora)
K09001	anmK, anidro-MurNAc quinase
K07106	murQ, MurNAc-6P eterase
K01443	nagA, GlcNAc-6P desacetilase
K02564	nagB, glucosamina-6P desaminase
K01297	ldcA, L,D-carboxipeptidase
K03806	ampD, amidase citoplasmatica de anidro-MurNAc
K00884	nagK, GlcNAc quinase
K08218	candidato a AmpG, permease de muropeptideo
K11192	murP, PTS de MurNAc (EIICB)
K00820	glmS, GlcN-6P sintase (de novo)
K03431	glmM, fosfoglucosamina mutase
K04042	glmU, UDP-GlcNAc pirofosforilase
K01447	amidase de muramoil (variante)
K02804	nagE, PTS de GlcNAc (componente)
K02806	nagE, PTS de GlcNAc (componente)
K03305	transportador de oligopeptideo (POT/PTR)
K15580	oligopeptideo ABC, OppA
EOT
# divisao: the amidase is expanded, but "expanded for what" depends on the
#          company it keeps. This panel is the comparison set for the
#          analise de vizinhanca: maquinaria de divisao e de sintese de parede.
#          The lytic transglycosylase is here for another reason: it is what
#          produces anhydro-MurNAc. If it is absent, the missing anmK stops
#          being a gap and becomes a consequence.
else
read -r -d '' TABELA <<'EOT' || true
K03531	ftsZ, septo
K03587	ftsI/PBP3, transpeptidase septal
K03588	ftsW, flipase de divisao
K03569	mreB, forma celular
K02563	murG, GlcNAc transferase
K01928	murE, ligase
K01929	murF, ligase
K05366	mrcA/PBP1a
K05365	mrcB/PBP1b
K08307	mltA, transglicosilase litica
K08309	mltB, transglicosilase litica
K08306	mltC, transglicosilase litica
K01194	candidato a Slt, transglicosilase soluvel
EOT
fi

rm -f "$OUT/profiles"/*.hmm "$OUT/ko_list_sub" "$OUT/rotulos.tsv"
head -1 "$KOLIST" > "$OUT/ko_list_sub"
n=0; faltam=0
while IFS=$'	' read -r k rot; do
  [[ -z "${k:-}" ]] && continue
  printf '%s	%s\n' "$k" "$rot" >> "$OUT/rotulos.tsv"
  if [[ -f "$PROFILES/$k.hmm" ]]; then
    cp "$PROFILES/$k.hmm" "$OUT/profiles/"
    grep -P "^$k	" "$KOLIST" >> "$OUT/ko_list_sub" || true
    n=$((n+1))
  else
    echo "   WARNING: profile $k.hmm does not exist ($rot)"
    faltam=$((faltam+1))
  fi
done <<< "$TABELA"
echo ">> $n profiles selected, $faltam without a profile"
[[ "$n" -gt 0 ]] || { echo "ERROR: no profile found."; exit 1; }

echo ">> running KofamScan over $NSEQ proteins (a few minutes)"
$EXEC -f detail -o "$OUT/hits_detalhe.txt" \
      -p "$OUT/profiles" -k "$OUT/ko_list_sub" \
      --cpu "$CPU" --tmp-dir "$OUT/tmp" "$FAA"

echo
echo ">> detalhe em $OUT/hits_detalhe.txt"
echo ">> now: python 23_summarise_panel.py $PAINEL"
