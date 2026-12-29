# Sex differences in human monocytes and atherosclerosis

Code and analysis plans for:

> Del Pinto R, Altamura S, Pizarro TT, Ginaldi L, Ferri C, Pietropaoli D. *Human monocytes carry an autosomal sex signature that replicates in independent donors and persists in subclinical atherosclerosis.* Manuscript in preparation.

All data are public (GEO). No participant data and no result files are stored here.

## Steps

| Folder | What it does | In the article |
|---|---|---|
| `01_upstream/` | Expression matrices of five case-control data sets (`matrici_5_studi`), women vs men (`zscore_smd`), patients vs controls (`malattia`), MSigDB gene sets (`vie`) | Supplement |
| `02_validation/` | Meta-analysis checks, external validation in MESA, GSE90074 and GSE113079, plaque-by-sex interaction, matched MESA pairs | Results and supplement |
| `03_cell_fractions/` | Reference signature from GSE107011, checks on simulated mixtures, cell fractions | Results and supplement |
| `04_sex_replication/` | Sex signature in MESA monocytes and its replication in ImmVar and in five smaller cohorts | Results |
| `05_composition_methylation/` | Signature adjusted for cell fractions; link with DNA methylation in MESA | Results |
| `06_coronary_calcium/` | Sex-by-coronary-calcium and sex-by-plaque interactions on the signature score in MESA | Results |
| `07_figures_tables/` | Figures and Additional files 2 and 3. Scripts 03 and 04 and `dati_suppl.py` run at the end of step 8 | Figures |
| `08_pathways_classifier/` | Exploratory. `pathways`: 6,387 gene sets in MESA and ImmVar, and test of the 83 robust sets in other cohorts. `classifier`: elastic net that separates women from men, trained in MESA and tested in ImmVar | Results (Figure 4) and supplement |
| `09_classifier_cohorts/` | Exploratory. The classifier of step 8, with fixed weights, in the data sets of the meta-analysis and in GSE90074, and on monocyte expression estimated from PBMC | Results and supplement (Tables S17 to S19, Figure S10) |
| `analysis_plans/` | Plans hashed before each comparison | Supplement, S1 |
| `session_info/` | R and package versions | |

## Run

1. Download the data as described in [`data/README.md`](data/README.md).
2. Run everything, or a range of steps:

```bash
bash run_all.sh        # steps 1 to 9
bash run_all.sh 4 6    # steps 4 to 6, once 1 to 3 have run
```

Each script writes its tables to `tabelle/` and its figures to `figure/` in the folder of its step. Step 5 holds the methylation matrix in memory (482,421 sites by 1,071 people); `METH_FILE` can point to that file elsewhere.

**Software.** R 4.5.2 with Bioconductor 3.22, on macOS (Apple M4 Max). Packages: data.table, limma, edgeR, affy, AnnotationDbi, org.Hs.eg.db, hgu133plus2.db, metafor, fgsea, msigdbr 25.1.1 (MSigDB 2025.1.Hs), e1071, EPIC, quantiseqr, clue, ggplot2, patchwork, ggrepel, readxl, openxlsx, writexl, ragg, scales, systemfonts, Matrix, igraph, ggforce, ggbeeswarm, glmnet 4.1-10, pROC 1.19.0.1, ranger 0.18.0, xgboost 3.2.1.1, officer, flextable. Python 3 with pandas, numpy and openpyxl for the Additional files.

**Time.** About 40 minutes on the computer above for steps 1 to 7, without rebuilding the methylation matrix from the text file. Step 8 takes much longer, mostly for the permutations of the classifier.

**Reproducibility.** The seed is 2026 throughout. Scripts use forked processes (6 to 12), so they need macOS or Linux. Permutation P values can change slightly with a different number of processes. On 27 December 2026 the scripts in this folder were run from the raw files: tables, main figures and Additional files 2 and 3 matched those of the article. Two inputs were reused and not rebuilt: the methylation matrix and the MSigDB table. Later the same day the methylation model was corrected to use the methylation chip, two scripts were added (`05_composition_methylation/script/04_differenze_grezze.R`, `06_coronary_calcium/script/03_punteggio_placca.R`), and only the affected steps were run again. Step 8 was added on 28 December 2026. Its gene-set scripts, the test in ImmVar without permutations, the control without genes that have copies on X or Y, the ROC curves and Figure 4 were run again from this folder and matched the results of the article. Scripts 02, 03 and 07 of the classifier and the permutations of script 04 were not run again after the paths were changed.

Step 9 was added on 29 December 2026. On the same day all its scripts were run from this folder, with the output of steps 1 to 4 and the classifier of step 8 taken from the earlier runs. Tables S17 to S19 and Figure S10 were identical to those of the article.

## Notes

- Comments, plans and some file names are in Italian. *Malati*, patients; *controlli* or *sani*, controls; *donne*, women; *uomini*, men; *tutti*, all; *tabelle*, tables; *vie*, pathways; *firma*, signature; *placca*, plaque.
- `run_all.sh` runs the scripts that the article needs. The others are extra figures and checks. Scripts 02 to 04 of `03_cell_fractions/` compare cell fractions between patients and controls: they are exploratory and are not reported in the article.
- Script 04 of `02_validation/` examines genes that respond to blood handling. It was exploratory.
- `02_validation/script/06_prisma_geo.R` and `08_figure_supplementari.R` need the screening forms, which are not included.
- `08_pathways_classifier/classifier/paraloghi.tsv` and `geniXY.tsv` list paralogues and genes on X and Y from Ensembl BioMart. The control without these genes was added after the first AUCs were known.
- `09_classifier_cohorts/script/06a_tabella_S17.R` is read by script 06 and is not run by itself. Clinical characteristics in Table S19 were taken by hand from the original articles and from GEO.
- Accession numbers in `04_decisioni.R` and in the plans are public GEO sample identifiers.

## Use of AI

Claude Opus 5.6 (Anthropic) wrote and ran the code under the direction of the investigators. The authors reviewed the code and the results and take full responsibility for them.

## Contact

Rita Del Pinto, rita.delpinto@univaq.it, and Davide Pietropaoli, davide.pietropaoli@univaq.it, University of L'Aquila
