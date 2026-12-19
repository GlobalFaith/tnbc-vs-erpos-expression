# Methods

Full detail of the analysis summarised in the README.

## Source data

**GSE58135** — Breast Cancer RNA-seq (Varley et al., 2014). Platform GPL11154, Illumina HiSeq 2000. 168 samples in the series.

Two files were taken from GEO:

| File | Purpose |
| --- | --- |
| `GSE58135_raw_counts_GRCh38.p13_NCBI.tsv.gz` | Raw counts, 39,376 genes × 165 samples |
| `GSE58135_series_matrix.txt.gz` | Sample annotation |

The counts matrix is NCBI-generated rather than submitter-supplied. NCBI runs a uniform pipeline over all human RNA-seq in GEO and publishes raw and normalised count matrices per series. Using it means the counts were produced the same way for every sample.

**Note on dataset selection.** GSE183947 was examined first and rejected. Its counts matrix covered only 12 of 60 samples — raw reads had been deposited in SRA for those alone, and all 12 were normal tissue, making the intended tumour/normal comparison impossible. Checking the counts matrix column count against the series sample count is the test that catches this.

## Sample selection

| Group in series | n | Used |
| --- | --- | --- |
| Triple Negative Breast Cancer Primary Tumor | 42 | yes |
| ER+ Breast Cancer Primary Tumor | 42 | yes |
| Uninvolved Breast Tissue Adjacent to ER+ Primary Tumor | 30 | no |
| Uninvolved Breast Tissue Adjacent to TNBC Primary Tumor | 21 | no |
| Breast Cancer Cell Line | 25 | no |
| Reduction Mammoplasty, no known cancer | 5 | no |

Cell lines were excluded as they are not patient tissue. Normal and adjacent tissue were excluded because the question concerns the difference between two tumour subtypes, not between tumour and normal.

Three of the 168 samples (all cell lines) were absent from the counts matrix and are not relevant to this analysis.

## Input preparation

`scripts/prepare_inputs.py` performs two operations:

1. **Subset the counts matrix** to the 84 columns belonging to the two tumour groups, preserving original column order.
2. **Build a factor table** mapping each sample ID to its group, written in the same order as the counts columns.

The ordering constraint is the critical one. limma assigns groups positionally, so a factor table in a different order from the counts columns silently compares the wrong samples and produces a plausible-looking but meaningless result. The script asserts that the two orders match before writing.

Group assignment was read from the `!Sample_source_name_ch1` line of the series matrix, paired positionally with `!Sample_geo_accession`.

## Gene annotation

`Human.GRCh38.p13.annot.tsv.gz` from GEO, used to map NCBI Gene IDs to symbols and descriptions.

This file required cleaning before use. 770 lines contained apostrophes, almost all within gene ontology term names such as `mRNA 3'-UTR binding`. R's `read.table` treats an apostrophe as an opening quote by default, consuming subsequent content until it finds a closing one, which breaks the field count. Four lines contained `#`, which `read.table` treats as a comment delimiter.

The file itself is valid — all 39,377 lines have exactly 18 tab-separated fields. The conflict is between the file's content and the reader's default settings. Because the Galaxy tool's parser settings are not user-configurable, the file was modified rather than the reader.

Cleaning retained `GeneID`, `Symbol`, `Description` and `GeneType`, dropping the six GO columns where nearly all apostrophes occurred, then stripped apostrophes, quotes and hashes from the retained columns (56 values affected). All 39,376 gene IDs in the counts matrix matched a row in the cleaned annotation.

Read directly in R, no cleaning would be needed — `read.delim(file, quote = "", comment.char = "")` parses the original file correctly.

## Differential expression

Galaxy `limma_voom` tool, version 3.58.1+galaxy0.

| Parameter | Value |
| --- | --- |
| Method | limma-voom |
| Sample quality weights | not applied |
| Normalisation | TMM |
| Low-expression filter | CPM ≥ 0.5 in ≥ 42 samples |
| Contrast | `TNBC-ERpos` |
| P-value threshold | 0.05 |
| Adjustment | Benjamini-Hochberg |
| Minimum log2 fold change | 1 |
| eBayes | robust = TRUE |

A minimum sample count of 42 for the expression filter is the size of the smaller group. This allows a gene expressed only in TNBC to survive, while excluding genes active in a handful of unrelated samples.

The contrast direction `TNBC-ERpos` means positive log2 fold change indicates higher expression in TNBC.

**Filtering outcome:** 19,653 of 39,376 genes (49.9%) removed for low expression, leaving 19,723 tested.

## Threshold selection

An initial run was performed with no effect-size threshold (minimum log2 fold change = 0) and no low-expression filter. It returned approximately 18,000 significant genes from 39,376 — the MD plot showed almost every gene coloured, with only a narrow unchanged band.

This is a consequence of statistical power rather than an error. With 42 samples per group, differences of a few percent reach significance. An adjusted P-value answers whether a difference is real, not whether it is large enough to matter.

A threshold of |log2FC| ≥ 1, equivalent to a two-fold difference, was therefore applied, together with the low-expression filter. Both are applied uniformly across all genes and are independent of which genes they retain.

This choice was made after inspecting the initial result and is recorded as such rather than presented as pre-specified. Both runs were retained.

## Validation

Before interpreting results, the output was checked against genes with established subtype behaviour: ESR1, PGR, FOXA1, GATA3 and XBP1 expected higher in ER+; KRT5, KRT17, EGFR and MKI67 expected higher in TNBC. All matched expectation with large effect sizes and adjusted P-values below 1e-02. ESR1 at −5.07 log2FC, adj. P 3.4e−19, confirms correct group assignment and contrast direction.

The MDS plot showed separation of the two groups along dimension 1, confirming subtype as the dominant source of variation. Five samples sat with the opposite group — four TNBC among the ER+ cluster and one ER+ among TNBC — consistent with known heterogeneity in receptor-defined subtypes rather than indicating a labelling error.

## Software

Galaxy (usegalaxy.org), limma 3.58.1, edgeR, R. Figure in `results/figures/` generated with matplotlib from the limma output table.
