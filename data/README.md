# Input data

No participant data are stored here. All expression and methylation data are public in [GEO](https://www.ncbi.nlm.nih.gov/geo). Place the files as below. Everything except `annotation/` is ignored by git.

| Folder | Files | Source |
|---|---|---|
| `raw/GSE27034/cel_files/` | CEL files | GSE27034, supplementary archive |
| `raw/GSE250283/` | `GSE250283_non_normalized.txt.gz` | GSE250283 |
| `raw/GSE282042/` | `GSE282042_gene_counts.csv.gz` | GSE282042 |
| `raw/GSE229044/raw_counts/` | one count file per sample | GSE229044, supplementary archive |
| `raw/GSE113079/` | `GSE113079_series_matrix.txt.gz`, `GPL20115_family.soft.gz` | GSE113079, GPL20115 |
| `metadata/` | `<series>_pdata.csv` for GSE27034, GSE250283, GSE23746, GSE282042 and GSE229044 | `pData()` of the object returned by `GEOquery::getGEO()`, written with `write.csv` |
| `annotation/` | `GSE23746_non-normalized.txt.gz`, `GPL2700.txt` | GSE23746, GPL2700 |
| `annotation/` | `GPL28098_annotation.tsv`, `e95.tsv`, `v37.tsv` | **Included.** Probe annotation of GPL28098 from GEO; gene identifiers, names, types and chromosomes from Ensembl 95 and GENCODE 37 |
| `ext/` | `GSE56045_series_matrix.txt.gz`, `GSE90074_series_matrix.txt.gz`, `GPL10558.annot.gz`, `GPL6480.annot.gz` | GEO |
| `ext/` | `GSE90074_meta.txt` | the lines above the data table of the GSE90074 series matrix |
| `ext/mesa_meta/` | `<series>_series_matrix.txt.head` for GSE56045, GSE56046, GSE56580, GSE56581 and the two platforms of GSE56047 | the lines above the data table of each series matrix |
| `geo/` | `GSE56034_series_matrix.txt.gz`, `GPL6244.annot.gz`, `hdr_AA.PC14.txt`, `hdr_EA.PC10.txt`, `hdr_EU.PC20.txt` | GSE56034, GPL6244; the last three are header lines of the files by ancestry in GSE56034 |
| `meth/` | `GSE56046_methylome_normalized.txt.gz`, `GSE56046_series_matrix.txt.gz`, `GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz` | GSE56046, GPL13534 |
| `meth/filtri/` | copy of the repository | https://github.com/sirselim/illumina450k_filtering |
| `reference/` | `GSE107011_TPM.txt.gz` | GSE107011 |
| `screening/` | GEO search output and screening forms | not included; the reasons for exclusion are in Table S1 of the article |
