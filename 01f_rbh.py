import glob, sys
import pandas as pd
A = "udaeobacter/aai"
MIN_RBH = int(sys.argv[1]) if len(sys.argv) > 1 else 20
refs = [l.strip() for l in open(f"{A}/refs_usadas.txt") if l.strip()]
extras = [l.strip() for l in open(f"{A}/extras_testar.txt") if l.strip()]
todos = refs + extras
part = []
for f in sorted(glob.glob(f"{A}/bh_*.tsv.gz")):
    d = pd.read_csv(f, sep="\t")
    if len(d):
        d["s"] = d.s.astype(str).str.rsplit("|", n=1).str[-1]
        d["pident"] = d.pident.astype("float32")
        part.append(d[["qg", "q", "sg", "s", "pident"]])
b = pd.concat(part, ignore_index=True)
print(f">> {len(b)} best hits across {len(part)} genomes; pairwise RBH...")
grupos = {k: v for k, v in b.groupby(["qg", "sg"], observed=True)}
linhas = []
for i, x in enumerate(todos):
    for y in todos[i + 1:]:
        gx, gy = grupos.get((x, y)), grupos.get((y, x))
        if gx is None or gy is None:
            continue
        m = gx.merge(gy, left_on=["q", "s"], right_on=["s", "q"], suffixes=("_x", "_y"))
        if len(m) >= MIN_RBH:
            v = float((m.pident_x + m.pident_y).mean() / 2)
            linhas += [(x, y, v, len(m)), (y, x, v, len(m))]
par = pd.DataFrame(linhas, columns=["qg", "sg", "mean", "size"])
print(f">> {len(par)//2} genome pairs with >= {MIN_RBH} RBH")
sr, se = set(refs), set(extras)
for sel, nome in [(par.qg.isin(sr) & par.sg.isin(sr), "ref_vs_ref.tsv"),
                  (par.qg.isin(se) & par.sg.isin(sr), "extra_vs_ref.tsv")]:
    t = par[sel].rename(columns={"qg": "Label 1", "sg": "Label 2", "mean": "AAI"})
    t = t.assign(**{"ID 1": t["Label 1"], "ID 2": t["Label 2"]})
    t[["ID 1", "ID 2", "Label 1", "Label 2", "AAI"]].to_csv(f"{A}/{nome}", sep="\t", index=False)
    print(f"   {A}/{nome}: {len(t)} pairs")
