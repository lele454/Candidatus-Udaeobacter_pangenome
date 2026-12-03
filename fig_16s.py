#!/usr/bin/env python3
"""41_fig_16s.py - Figura 2: arvore de 16S rRNA.

Seleciona um 16S por genoma (o mais longo, >= --min pb), acrescenta o tipo
nomenclatural do genero (Y07576, clone DA101) e o 16S de Chthoniobacter como
grupo externo, alinha com MAFFT, infere com IQ-TREE e desenha a figura.

Uso:
  python3 41_fig_16s.py
  python3 41_fig_16s.py --threads 8 --min 1200
Requer: barrnap (so para o externo), mafft, iqtree. Resolve binarios em
~/micromamba/envs/<env>/bin e no PATH.
"""
import argparse, csv, os, shutil, subprocess, sys, urllib.request
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

TINTA, REALCE, TIPO_GEN = "#1a1a1a", "#b44b1f", "Y07576_DA101"
EXT_ACC, EXT_ROT = "GCF_004341915.1", "Chthoniobacter_flavus"

p = argparse.ArgumentParser()
p.add_argument("--s16", default="16s_all.fna")
p.add_argument("--externo", default="filogenia/ext/GCF_004341915.1.fna")
p.add_argument("--tipos", default="tipos.tsv")
p.add_argument("--trab", default="s16_arvore")
p.add_argument("--saida", default="Figuras/Fig2_16S")
p.add_argument("--min", type=int, default=1200)
p.add_argument("--threads", type=int, default=4)
p.add_argument("--altura", type=float, default=6.5)
a = p.parse_args()

def bin_de(nome, envs=("barrnap", "iqtree", "pan", "base")):
    c = shutil.which(nome)
    if c: return c
    for e in envs:
        q = os.path.expanduser(f"~/micromamba/envs/{e}/bin/{nome}")
        if os.path.exists(q): return q
        q = os.path.expanduser(f"~/miniconda3/envs/{e}/bin/{nome}")
        if os.path.exists(q): return q
    return None

def exige(nome, dica):
    b = bin_de(nome)
    if not b: sys.exit(f"ERRO: nao achei '{nome}'. {dica}")
    return b

def ler_fasta(caminho):
    seqs, rot = {}, None
    for ln in open(caminho):
        if ln.startswith(">"): rot = ln[1:].strip().split()[0]; seqs[rot] = []
        elif rot: seqs[rot].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}

os.makedirs(a.trab, exist_ok=True)
os.makedirs(os.path.dirname(a.saida) or ".", exist_ok=True)
if not os.path.exists(a.s16): sys.exit(f"ERRO: nao achei {a.s16}")
tipos = {r["genoma"]: r["epiteto"] for r in csv.DictReader(open(a.tipos), delimiter="\t")}

# --- 1. um 16S por genoma, o mais longo
bruto = ler_fasta(a.s16)
melhor = {}
for rot, s in bruto.items():
    g = rot.rsplit("_", 1)[0]
    if g not in melhor or len(s) > len(melhor[g]): melhor[g] = s
sel = {g: s for g, s in melhor.items() if len(s) >= a.min}
print(f">> {len(bruto)} sequencias, {len(melhor)} genomas, "
      f"{len(sel)} com >= {a.min} pb")
if len(sel) < 4: sys.exit("ERRO: poucas sequencias para uma arvore")

# --- 2. tipo do genero
fy = f"{a.trab}/{TIPO_GEN}.fna"
if not os.path.exists(fy):
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           "?db=nuccore&id=Y07576&rettype=fasta&retmode=text")
    print(">> baixando Y07576")
    urllib.request.urlretrieve(url, fy)
y = ler_fasta(fy)
if not y: sys.exit("ERRO: Y07576 vazio; apague o arquivo e rode de novo")
sel[TIPO_GEN] = list(y.values())[0]

# --- 3. 16S do grupo externo
fe = f"{a.trab}/{EXT_ROT}.rrna"
if not os.path.exists(fe):
    if not os.path.exists(a.externo): sys.exit(f"ERRO: nao achei {a.externo}")
    bn = exige("barrnap", "micromamba create -y -n barrnap -c conda-forge -c bioconda barrnap")
    env = dict(os.environ, PATH=os.path.dirname(bn) + os.pathsep + os.environ["PATH"])
    with open(f"{a.trab}/barrnap.gff", "w") as g:
        subprocess.run([bn, "--kingdom", "bac", "--quiet", "--outseq", fe, a.externo],
                       stdout=g, check=True, env=env)
ext = {k: v for k, v in ler_fasta(fe).items() if k.startswith("16S")}
if not ext: sys.exit(f"ERRO: nenhum 16S em {fe}")
sel[EXT_ROT] = max(ext.values(), key=len)

# --- 4. alinhamento e arvore
fa = f"{a.trab}/16s.fna"
with open(fa, "w") as o:
    for k, s in sel.items(): o.write(f">{k}\n{s}\n")
aln = f"{a.trab}/16s.aln"
if not os.path.exists(aln):
    mf = exige("mafft", "micromamba install -y -n iqtree -c bioconda mafft")
    print(">> MAFFT")
    with open(aln, "w") as o:
        subprocess.run([mf, "--auto", "--quiet", "--thread", str(a.threads), fa],
                       stdout=o, check=True)
pref = f"{a.trab}/16s"
tre = pref + ".contree"
if not os.path.exists(tre):
    iq = bin_de("iqtree2") or bin_de("iqtree")
    if not iq: sys.exit("ERRO: nao achei iqtree2 nem iqtree. "
                        "micromamba install -y -n iqtree -c bioconda iqtree")
    print(">> IQ-TREE (pode levar alguns minutos)")
    subprocess.run([iq, "-s", aln, "-m", "GTR+F+G4", "-B", "1000",
                    "--prefix", pref, "-T", str(a.threads), "--quiet", "-redo"], check=True)
if not os.path.exists(tre): tre = pref + ".treefile"

# --- 5. figura
t = Phylo.read(tre, "newick")
alvo = [x for x in t.get_terminals() if x.name == EXT_ROT]
if alvo: t.root_with_outgroup(alvo[0])
t.ladderize(); t.root.branch_length = 0.0
pontas = t.get_terminals()
y_ = {id(c): i for i, c in enumerate(pontas)}
def cy(c):
    if c.is_terminal(): return y_[id(c)]
    v = [cy(k) for k in c.clades]; y_[id(c)] = (min(v) + max(v)) / 2; return y_[id(c)]
cy(t.root)
x_ = {}
def cx(c, d=0.0):
    d += (c.branch_length or 0.0); x_[id(c)] = d
    for k in c.clades: cx(k, d)
cx(t.root)

fig, ax = plt.subplots(figsize=(7.0, a.altura))
for c in t.find_clades():
    if c is t.root: continue
    cam = t.get_path(c); pai = cam[-2] if len(cam) > 1 else t.root
    ax.plot([x_[id(pai)], x_[id(c)]], [y_[id(c)]] * 2, lw=.5, color=TINTA,
            solid_capstyle="butt", zorder=2)
for c in t.get_nonterminals():
    if len(c.clades) < 2: continue
    ys = [y_[id(k)] for k in c.clades]
    ax.plot([x_[id(c)]] * 2, [min(ys), max(ys)], lw=.5, color=TINTA,
            solid_capstyle="butt", zorder=2)
    try: s = float(c.confidence)
    except (TypeError, ValueError): s = None
    if s is not None and s >= 95:
        ax.plot(x_[id(c)], y_[id(c)], "o", ms=1.8, color=TINTA, mew=0, zorder=3)

xmax = max(x_.values())
for c in pontas:
    n = c.name
    if n in tipos:
        rot, cor, it = f'{n}  “Ca. U. {tipos[n]}”', REALCE, True
        ax.plot(x_[id(c)], y_[id(c)], "o", ms=3.2, color=REALCE, mew=0, zorder=4)
    elif n == TIPO_GEN:
        rot, cor, it = 'Y07576  clone DA101  (type of the genus)', TINTA, False
        ax.plot(x_[id(c)], y_[id(c)], "s", ms=3.2, color=TINTA, mew=0, zorder=4)
    elif n == EXT_ROT:
        rot, cor, it = 'Chthoniobacter flavus  GCF_004341915.1', TINTA, True
    else:
        rot, cor, it = n, "#6b6b6b", False
    ax.annotate(rot, (x_[id(c)], y_[id(c)]), xytext=(4, 0), textcoords="offset points",
                va="center", ha="left", fontsize=5.4, color=cor,
                fontstyle=("italic" if it else "normal"), annotation_clip=False)

esc = round(xmax / 8, 2) or 0.01
ax.plot([0, esc], [-2.6, -2.6], lw=.8, color=TINTA, clip_on=False)
ax.annotate(f"{esc}", (esc / 2, -2.6), xytext=(0, -7), textcoords="offset points",
            ha="center", va="top", fontsize=6.2, color=TINTA, annotation_clip=False)
ax.set_xlim(-xmax * .01, xmax * 1.02); ax.set_ylim(len(pontas) + .5, -5.0); ax.axis("off")
fig.subplots_adjust(left=.012, right=.60, top=.995, bottom=.02)
for e in ("pdf", "svg"): fig.savefig(f"{a.saida}.{e}")
fig.savefig(f"{a.saida}.png", dpi=600, facecolor="white")
print(f">> {len(pontas)} pontas | {a.saida}.{{pdf,svg,png}}")
