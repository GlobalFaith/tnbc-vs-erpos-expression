# Data

No data files are committed to this repository. Everything used here is
public and can be retrieved from GEO.

## What to download

From [GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135),
on the download page:

| File | Section | Purpose |
| --- | --- | --- |
| `GSE58135_raw_counts_GRCh38.p13_NCBI.tsv.gz` | NCBI-generated data | counts for analysis |
| `GSE58135_series_matrix.txt.gz` | Submitter-supplied data | sample annotation |
| `Human.GRCh38.p13.annot.tsv.gz` | NCBI-generated data | gene symbols, not study-specific |

Do **not** use the FPKM or normalised count files for differential
expression. limma-voom and DESeq2 require raw counts: they model the
relationship between count magnitude and variance, and normalised values
discard it. Those files are useful only for plotting individual genes.

## Checking a dataset before committing to it

Compare the number of columns in the counts matrix against the sample
count shown on the GEO page. NCBI generates counts only from raw reads
deposited in SRA, so a series where submitters deposited processed data
for most samples will have an incomplete counts matrix.

```bash
head -1 GSE58135_raw_counts_GRCh38.p13_NCBI.tsv | awk -F'\t' '{print NF-1, "samples"}'
```

A mismatch is not always fatal, but you must check which samples survive
and whether both of your comparison groups are still represented.

## Annotation file

The annotation file needs `quote = ""` and `comment.char = ""` if read in
R, because gene ontology terms contain apostrophes. See `docs/methods.md`.
