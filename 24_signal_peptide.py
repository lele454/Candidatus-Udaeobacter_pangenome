#!/usr/bin/env python3
"""24_signal_peptide.py - secretada ou citoplasmatica?

nagZ e a amidase de N-acetilmuramoil-L-alanina estao em ~100% dos genomas.
Isso admite duas leituras opostas: reciclagem da propria parede celular, ou
consumo de parede alheia (necromassa bacteriana). A segunda e uma afirmacao
muito maior. Peptideo sinal separa as duas: secretada age fora da celula.

O painel traz dois controles internos que dizem se a predicao e confiavel:
  K00688  fosforilase de glicogenio  -> citoplasmatica, NAO deve ter sinal
  K02014  receptor dependente de TonB -> membrana externa, DEVE ter sinal
Se os dois controles sairem certos, a chamada nos alvos vale.

Uso:
  python 24_signal_peptide.py                     # usa ~/Pan
  python 24_signal_peptide.py --pan ~/Pan --cpu 4
  python 24_signal_peptide.py --so-fasta          # extrai e nao prediz
"""
import argparse, os, shutil, subprocess, sys

# KO -> (label, expectation)   expectation: 'sinal', 'sem', None
PAINEL = {
    "K01207": ("nagZ, beta-N-acetil-hexosaminidase",        None),
    "K01448": ("amidase de N-acetilmuramoil-L-alanina",     None),
    "K01176": ("alfa-amilase",                              None),
    "K01051": ("pectinesterase",                            None),
    "K01061": ("hidrolase de aromatico halogenado",         None),
    "K00688": ("glycogen phosphorylase (CONTROL -)",        "sem"),
    "K02014": ("receptor dependente de TonB (CONTROLE +)",  "sinal"),
}


def abrir(c):
    with open(c, "rb") as fh:
        m = fh.read(2)
    if m == b"\x1f\x8b":
        import gzip
        return gzip.open(c, "rt", encoding="utf-8", errors="replace")
    return open(c, encoding="utf-8", errors="replace")


def fam_por_ko(hits, verboso=False):
    """families with a hit ABOVE the threshold, per KO.

    Mesma logica tolerante do 23_summarise_panel.py: o '*' dos hits acima do
    limiar e um campo proprio e desloca os demais, e ha versoes do KofamScan
    que alinham por espaco em vez de tabulacao.
    """
    d = {}
    nl = nest = 0
    with abrir(hits) as fh:
        for linha in fh:
            if not linha.strip():
                continue
            nl += 1
            c = linha.rstrip("\n").split("\t")
            if len(c) < 6:
                c = linha.split()
                if len(c) < 5:
                    continue
                if c[0] not in ("*", "#"):
                    c = [""] + c
            if c[0].startswith("#") or (len(c) > 1 and c[1] == "gene name"):
                continue
            marca, fam, ko = c[0].strip(), c[1].strip(), c[2].strip()
            if not fam or not ko.startswith("K") or marca != "*":
                continue
            nest += 1
            if ko in PAINEL:
                d.setdefault(ko, set()).add(fam)
    if verboso:
        kos = sorted({k for k in d})
        print(f"   {os.path.basename(os.path.dirname(hits))}: {nl} linhas, "
              f"{nest} above threshold, {len(kos)} panel KOs: "
              + (", ".join(kos) if kos else "nenhum"))
    return d


def ler_fasta(caminho, querer):
    """only the requested sequences, without loading the whole file."""
    seqs, ident, buf = {}, None, []
    with abrir(caminho) as fh:
        for linha in fh:
            if linha.startswith(">"):
                if ident and ident in querer:
                    seqs[ident] = "".join(buf)
                ident = linha[1:].split()[0].strip()
                buf = []
            elif ident:
                buf.append(linha.strip())
    if ident and ident in querer:
        seqs[ident] = "".join(buf)
    return seqs


def achar(nome, raiz, padroes):
    import fnmatch
    for dirpath, dirnames, nomes in os.walk(os.path.expanduser(raiz)):
        dirnames[:] = [d for d in dirnames if not d.startswith(".")
                       and d not in ("tmp", "profiles", "__pycache__")]
        for n in nomes:
            if any(fnmatch.fnmatch(n, p) for p in padroes):
                return os.path.join(dirpath, n)
    return None


def rodar_preditor(faa, saida, cpu, run):
    """tenta deepsig, depois signalp6. Devolve (comando, caminho) ou (None, None)."""
    tentativas = []
    if shutil.which("deepsig"):
        tentativas.append(["deepsig", "-f", faa, "-k", "gramn", "-o", saida])
    for amb in ("deepsig", "sinal", "pan", "base"):
        tentativas.append(run.split() + [amb, "deepsig", "-f", faa,
                                         "-k", "gramn", "-o", saida])
    if shutil.which("signalp6"):
        tentativas.append(["signalp6", "--fastafile", faa, "--organism", "other",
                           "--output_dir", os.path.dirname(saida), "--format", "none"])
    for cmd in tentativas:
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        except (FileNotFoundError, subprocess.TimeoutExpired):
            continue
        if r.returncode == 0:
            alvo = saida
            if not os.path.exists(alvo):
                alt = os.path.join(os.path.dirname(saida), "prediction_results.txt")
                alvo = alt if os.path.exists(alt) else None
            if alvo:
                return " ".join(cmd[:3]), alvo
    return None, None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pan", default=os.path.expanduser("~/Pan"))
    p.add_argument("--faa"); p.add_argument("--cpu", type=int, default=4)
    p.add_argument("--fasta-only", "--so-fasta", dest="so_fasta", action="store_true")
    p.add_argument("--read-output", "--ler-saida", dest="ler_saida", metavar="ARQ", nargs="?", const="",
                   help="read a predictor output that is already available")
    a = p.parse_args()

    base = os.path.join(a.pan, "paineis", "sinal")
    os.makedirs(base, exist_ok=True)

    fams = {}
    achou_arq = False
    for painel in ("carbono", "pgp"):
        h = os.path.join(a.pan, "paineis", painel, "hits_detalhe.txt")
        if os.path.exists(h):
            achou_arq = True
            for ko, s in fam_por_ko(h, verboso=True).items():
                fams.setdefault(ko, set()).update(s)
        else:
            print(f"   does not exist: {h}")
    if not fams:
        if achou_arq:
            sys.exit("ERROR: the hits_detalhe.txt files exist but no panel KO "
                     "was read.\n       Send me the output of:\n"
                     f"         head -5 {a.pan}/paineis/carbono/hits_detalhe.txt | cat -A\n"
                     f"         grep -c '^\\*' {a.pan}/paineis/carbono/hits_detalhe.txt")
        sys.exit(f"ERROR: hits_detalhe.txt not found in {a.pan}/paineis/*/. "
                 "Run 22_panel.sh first.")

    faa = a.faa or os.path.join(a.pan, "anotacao", "familias_todas.faa")
    if not os.path.exists(faa):
        faa = achar("faa", a.pan, ["familias_todas.faa"]) or faa
    if not os.path.exists(faa):
        sys.exit(f"ERROR: familias_todas.faa not found (tried {faa})")

    querer = set().union(*fams.values())
    seqs = ler_fasta(faa, querer)
    faltam = querer - set(seqs)
    print(f">> {len(querer)} families in the panel, {len(seqs)} sequences extracted"
          + (f", {len(faltam)} not found in the FASTA" if faltam else ""))

    sub = os.path.join(base, "painel.faa")
    with open(sub, "w") as fh:
        for i, sq in seqs.items():
            fh.write(f">{i}\n{sq}\n")
    print(f">> {sub}")

    if a.so_fasta:
        print(f">> --so-fasta: no prediction. {len(seqs)} sequences - submit to")
        print("   SignalP 6.0 (services.healthtech.dtu.dk/service.php?SignalP),")
        print("   organism 'Other', and save the output as:")
        print(f"     {os.path.join(base, 'sinal.tsv')}")
        print("   Then run: python 24_signal_peptide.py --read-output")
        return

    if a.ler_saida is not None:
        saida = a.ler_saida or os.path.join(base, "sinal.tsv")
        if not os.path.exists(saida):
            sys.exit(f"ERROR: predictor output not found at {saida}")
        cmd = f"existing output ({saida})"
    else:
        run = "micromamba run -n" if shutil.which("micromamba") else "conda run -n"
        cmd, saida = rodar_preditor(sub, os.path.join(base, "sinal.tsv"), a.cpu, run)
    if not cmd:
        print("\nNO PREDICTOR FOUND. Install DeepSig (small, no registration):")
        print("  micromamba create -n deepsig -c bioconda -c conda-forge deepsig")
        print("and run again. Or: python 24_signal_peptide.py --so-fasta and submit on the web.")
        return
    print(f">> predictor: {cmd}\n>> output: {saida}")

    print("\n--- first lines of the raw output (check that parsing matches) ---")
    with open(saida) as fh:
        for i, linha in enumerate(fh):
            if i >= 4:
                break
            print("   " + linha.rstrip())
    print("-------------------------------------------------------------------")

    # Deliberately tolerant parsing: DeepSig output formats changed between
    # versions (TSV and GFF3). A rule robust to both: a family with any line
    # marking a signal has one; a family with no such line does not.
    # SignalP 6.0 puts the class in column 2, and in DATA lines it comes
    # without parentheses: SP, LIPO, TAT, TATLIPO, PILIN, OTHER. The form with
    # parentheses (SP(Sec/SPI)) appears only in the header, which is discarded.
    CL_SINAL = {"SP", "LIPO", "TAT", "TATLIPO", "PILIN",
                "SP(SEC/SPI)", "LIPO(SEC/SPII)", "TAT(TAT/SPI)",
                "TATLIPO(TAT/SPII)", "PILIN(SEC/SPIII)", "SIGNALPEPTIDE"}
    CL_SEM = {"OTHER", "NO_SP", "TRANSMEMBRANE", "CHAIN"}
    # SignalP sometimes swaps the dot for an underscore in the identifier
    norm = {i.replace(".", "_"): i for i in querer}

    def resolver(tok):
        return tok if tok in querer else norm.get(tok.replace(".", "_"))

    com_sinal, vistos, indecisos = set(), set(), []
    with open(saida) as fh:
        for linha in fh:
            if linha.startswith("#") or not linha.strip():
                continue
            c = linha.rstrip("\n").split("\t")
            ident = resolver(c[0].strip()) if c else None
            if ident and len(c) >= 2:
                cls = c[1].strip().upper()
                if cls in CL_SINAL:
                    vistos.add(ident); com_sinal.add(ident); continue
                if cls in CL_SEM:
                    vistos.add(ident); continue
                indecisos.append((ident, cls))
            # GFF3 (DeepSig and SignalP output.gff3): one line per feature,
            # and only those with a signal appear
            if "SIGNAL" in linha.upper():
                for tok in linha.replace("\t", " ").split():
                    r = resolver(tok)
                    if r:
                        vistos.add(r); com_sinal.add(r); break

    if not vistos:
        print("\nWARNING: no identifier in the output matched the panel"
              "\npainel. O preditor pode ter truncado os nomes. Primeiros nomes:")
        print("   saida: ", end="")
        with open(saida) as fh:
            nomes = [l.split("\t")[0] for l in fh if not l.startswith("#") and l.strip()]
        print(", ".join(nomes[:3]))
        print("   painel:", ", ".join(sorted(querer)[:3]))
    else:
        print(f">> {len(vistos)} of {len(seqs)} families resolved in the output, "
              f"{len(com_sinal)} with a signal peptide")
    if indecisos:
        print("   unrecognised classes: "
              + ", ".join(sorted({c for _, c in indecisos})[:6]))

    print(f"\n{'KO':8} {'anotacao':42} {'fam':>4} {'sinal':>6} {'%':>6}  esperado")
    ok = True
    for ko in sorted(fams, key=lambda k: -len(fams[k])):
        rot, esp = PAINEL[ko]
        fs = sorted(f for f in fams[ko] if f in seqs)
        if not fs:
            continue
        n = sum(1 for f in fs if f in com_sinal)
        frac = n / len(fs)
        marca = ""
        if esp == "sinal":
            marca = "sinal" + ("  OK" if frac >= 0.6 else "  FALHOU")
            ok &= frac >= 0.6
        elif esp == "sem":
            marca = "none" + ("   OK" if frac <= 0.4 else "   FAILED")
            ok &= frac <= 0.4
        print(f"{ko:8} {rot:42} {len(fs):4d} {n:6d} {frac*100:5.0f}%  {marca}")

    tab = os.path.join(base, "resumo_sinal.tsv")
    with open(tab, "w") as fh:
        fh.write("KO\tanotacao\tfamilias\tcom_sinal\tfracao\n")
        for ko in sorted(fams):
            fs = sorted(f for f in fams[ko] if f in seqs)
            if fs:
                n = sum(1 for f in fs if f in com_sinal)
                fh.write(f"{ko}\t{PAINEL[ko][0]}\t{len(fs)}\t{n}\t{n/len(fs):.3f}\n")
    print(f"\n>> {tab}")
    if not ok:
        print("\nWARNING: one of the controls came out wrong. The call on the targets"
              "\nis not valid until that is resolved - it may be parsing or the"
              "\npredictor version. Send me the raw lines above.")


if __name__ == "__main__":
    main()
