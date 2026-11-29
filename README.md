# Pangenome of *Candidatus* Udaeobacter

Code for the analyses in:

> **Genome reduction is not uniform in *Candidatus* Udaeobacter: lineage-specific
> traits and selective dependency in a globally abundant, uncultivated soil genus.**
> Leandro Pio de Sousa. *Manuscript in preparation.*

*Ca.* Udaeobacter (Verrucomicrobiota, Chthoniobacterales) is among the most
abundant bacterial genera in soils worldwide and has never been isolated. This
repository holds the full analysis pipeline: genome retrieval and curation,
pangenome construction, functional annotation, phylogenomics, ancestral state
reconstruction, targeted gene panels, and every figure and supplementary table
in the paper.

---

## Data

No genome sequences are stored here. All 211 assemblies were obtained from NCBI;
the accession list, with CheckM2 metrics, BioSample metadata, quality class and
clade assignment, is **Supplementary Table S1** of the paper. `scripts/01_download_qc.sh`
downloads them from those accessions.

### What pins the AAI run

`01e_aai_diamond.py` samples 40 of the 139 GTDB-classified genomes that pass the
medium-quality threshold. The sample is drawn with a fixed seed, so it is
reproducible only as long as the eligible list is itself unchanged, and that list
depends on which quality report is present. Three small files therefore record the
run exactly, and they are the files to check first if a number does not reproduce:

| file | what it fixes |
|---|---|
| `data/run/quality_report.tsv` | the completeness and contamination values that define the eligible list |
| `data/run/refs_usadas.txt` | the 40 references actually sampled |
| `data/run/extras_testar.txt` | the 22 candidates actually tested |

One caution carried over from this work: the per-genome best-hit caches
(`udaeobacter/aai/bh_*.tsv.gz`) are keyed by genome only, not by the database they
were searched against. Changing `--ref-n` changes the database, so those caches,
`todas.dmnd` and `todas_proteinas.faa` must be deleted before a re-run with a
different reference count, or stale hits are silently reused.

`data/dependencies.tsv` is the one input that is not derived by a script in this
repository. It collects prevalence values for biosynthesis against uptake and for
the oxidative stress enzymes, each with the analysis it came from, because those
numbers are produced by several different steps and have no single source file.
It is also published as Supplementary Table S19.

## Layout

```
scripts/   the whole pipeline, flat and numbered in execution order
data/      the single curated input table
envs/      conda/micromamba environments and tool versions
```

Scripts are kept in one flat directory on purpose. `asr_core.py` is imported by
four of them and `07_fig_tree.py` loads `14_asr.py` from its own directory,
so splitting the pipeline into subfolders would break those imports for no gain.
The numbering is the execution order; the grouping below is documentation.

All scripts expect to be run from the project folder, which they call `PAN` or
`--pan` and which defaults to `~/Pan`. They write beside their inputs.

Command-line options are in English (`--output`, `--data`, `--window`,
`--target`, `--threshold`). The earlier Portuguese names (`--saida`, `--dados`
and so on) are kept as working aliases, so older command lines still run.

Variable names inside the scripts, and the column names of the intermediate
tables (`genoma`, `clado`, `completude_modulos.tsv`), are left as they are:
they are the schema of the data files, and renaming them would require
regenerating every intermediate.

---

## Pipeline

### 0. Scope

| | |
|---|---|
| `00_feasibility.py` | Screening of candidate uncultivated genera that selected this one. Kept for provenance; not part of the analysis. |

### 1. Genomes and curation

| | |
|---|---|
| `01_download_qc.sh` | GTDB and NCBI listing, download, CheckM2, duplicate removal |
| `01b_quality_table.py` | assembles the quality table |
| `01c_check_extras.py` | locates NCBI genomes labelled *Ca.* Udaeobacter that fall outside the GTDB clade |
| `01d_validate_extras.sh`, `01d_decide_extras.py` | AAI and ANI validation of those genomes, and the inclusion decision |
| `01e_aai_diamond.py` | DIAMOND reciprocal-best-hit AAI, reusing the proteins CheckM2 already predicted. Self-contained: it computes the RBH pairing itself |
| `01f_rbh.py` | superseded. It recomputed AAI from the cached `bh_*.tsv.gz` tables to fix a target-id prefix mismatch that is now fixed inside `01e`. Kept only so that older runs can be reproduced |
| `09_type_species.sh` | attempts to place the type species genome (*Ca.* U. copiosus), which is not deposited as an assembly |

### 2. Pangenome

| | |
|---|---|
| `02_pangenome.sh` | PPanGGOLiN, run at several clustering identities and on several genome sets |

### 3. Functional annotation

| | |
|---|---|
| `03_annotation.sh` | KofamScan, KEGG module completeness and AMRFinderPlus over the family representatives |
| `04_auxotrophies.py` | turns KO calls into auxotrophies and a resistance repertoire |

### 4. Phylogenomics

| | |
|---|---|
| `05_phylogenomics.sh` | GToTree with 74 bacterial single-copy markers, then IQ-TREE |

### 5. Ancestral state reconstruction

| | |
|---|---|
| `asr_core.py` | the reconstruction core: Mk models by Felsenstein pruning, marginal and joint ancestral states, Pagel's lambda, PGLS by Cholesky. No R dependency. |
| `14_asr.py` | the four reconstruction layers used in the paper |
| `17_asr_resistome.py` | asks whether the resistance repertoire is clade-structured |

### 6. Environmental provenance

| | |
|---|---|
| `06_metadata.py` | harvests BioSample metadata |
| `20_curate_environment.py` | BioProject-level curation, grouped by project and site |
| `21_classify_environment.py` | fully automatic environment classification, no manual step |
| `16_soilgrids.py` | modelled soil pH per site from SoilGrids |

### 7. Targeted gene panels

These rescan the **complete** set of 26,144 family representatives with a small
set of profiles, rather than relying on the initial annotation, which covered
only families above 10% prevalence and would have confirmed the absence of any
rare trait by construction.

| | |
|---|---|
| `18_verify_absences.sh`, `19_summarise_verification.py` | the first such rescan, for oxidative stress and iron |
| `22_panel.sh` | the generalised version: four a priori panels (`pgp`, `carbono`, `mureina`, `divisao`) |
| `23_summarise_panel.py` | prevalence and copies per genome, by clade |
| `24_signal_peptide.py` | SignalP localisation for the carbon and murein panels, with internal controls |

### 8. Figures and tables

| | |
|---|---|
| `07_fig_tree.py` | Fig. 1, circular ML tree with metadata rings |
| `08_fig_pangenome.py` | Fig. 2, accumulation curves and per-genome accessory content |
| `15_fig_asr.py` | Fig. 3, ancestral reconstruction and ancestral genome size |
| `30_fig_carbon.py` | Fig. 4, uptake and carbon acquisition |
| `31_fig_dependencies.py` | Fig. 5, biosynthetic dependency |
| `32_figs_supplementary.py` | Figs. S1 to S7, each skipped with a warning if its input is missing |
| `33_tables_supplementary.py` | the supplementary workbook, one sheet per table plus an index |

### Analyses reported as negative or invalid

These are included deliberately. The paper reports them, and the code should be
available for the same reason the results are.

| | |
|---|---|
| `10_synteny.sh`, `11_fig_synteny.py`, `12_fig_synteny_blocks.py`, `13_chain_anchors.py` | macrosynteny. Within-clade and between-clade metrics proved nearly identical, so the analysis was discarded; see Methods. |
| `25_neighbourhood.py` | gene neighbourhood by CDS adjacency. Supports only a negative finding: contig fragmentation makes CDS order unreliable, and conserved gene order makes per-genome counts non-independent. |
| `26_receptor_auxotrophy.py` | association between receptor families and auxotrophies. The test treats genomes as independent when biotin was lost once, so it is reported and not relied on; see Discussion. |

---

## A note on absence calls

One result governs how every absence in this work is asserted. GlmU (K04042) is
essential for peptidoglycan synthesis and cannot be missing from a viable cell,
yet it fell **below** the KOfam adaptive threshold in all 48 high-quality genomes,
while GlmM, the adjacent step, passed at 0.92. The threshold therefore misses
divergent orthologues in this lineage at a rate an essential gene makes visible.

Consequently, absence is asserted only where a profile returned **no hit at all**,
above or below threshold, across all 26,144 representatives. A profile recovered
only below threshold is reported as an unreliable detection, never as an absence.
`23_summarise_panel.py` keeps the two classes separate in its output, and
`30_fig_carbon.py` distinguishes them by colour.

## Environments

The pipeline uses several micromamba environments, because some tools conflict.
Scripts locate the right one themselves where it matters, and accept an override
(`KOFAM_ENV`, `RUN`, `PROFILES`, `KOLIST`).

| Environment | Main tools |
|---|---|
| `pan` | Python stack: pandas, numpy, scipy, matplotlib, dendropy, openpyxl |
| `checkm2` | CheckM2 1.1.0 (scikit-learn pinned to 1.6.1) |
| `ppang` | PPanGGOLiN 2.3.2 |
| `kofam` | KofamScan, HMMER, kegg-pathways-completeness |
| `amrf` | AMRFinderPlus |
| `gtotree` | GToTree 1.8.10, FastTreeMP |
| `iqtree` | IQ-TREE 3.1.4 |
| `ezaai` | EzAAI, skani, NCBI Datasets CLI |
| `checkm2` | also provides DIAMOND 2.2.8.188 and Prodigal 2.6.3, which `01e_aai_diamond.py` uses |

Export your own with `micromamba env export -n <name> > envs/<name>.yml` before
depositing, so the versions are pinned rather than described.

Two resources are downloaded separately and are not in this repository: the KOfam
profile database (`profiles/` and `ko_list`, passed with `PROFILES` and `KOLIST`)
and the CheckM2 database. SignalP 6.0 is used through its web server.

## Reproducing the figures and tables

With the pipeline outputs in place:

```bash
cd ~/Pan
python scripts/07_fig_tree.py --rings environment,country,biotin \
       --out Figuras/fig1_tree
python scripts/08_fig_pangenome.py
python scripts/15_fig_asr.py
python scripts/30_fig_carbon.py
python scripts/31_fig_dependencies.py
python scripts/32_figs_supplementary.py
python scripts/33_tables_supplementary.py
```

Figures are written as vector PDF and 600 dpi PNG at 190 mm width.

## License

MIT, see `LICENSE`.
