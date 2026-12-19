# Differential gene expression in triple-negative vs ER-positive breast cancer

Which genes are expressed differently between the breast cancer subtype with no targeted treatment and the one that responds to endocrine therapy?

**Author:** Faith Isaac James — MSc Cancer and Molecular Diagnostics, Teesside University

**Status:** complete. This is a reanalysis of public data, not a novel finding.

---

## Background

Breast cancer is routinely classified by three receptors: oestrogen receptor, progesterone receptor, and HER2. Tumours expressing the oestrogen receptor (ER+) can be treated with endocrine therapy that blocks the hormone driving their growth. Tumours lacking all three — triple-negative breast cancer (TNBC) — have no such target. Treatment falls back on general chemotherapy, outcomes are worse, and TNBC disproportionately affects younger women and Black women.

Characterising what distinguishes these subtypes at the transcriptional level is a route to candidate biomarkers and therapeutic targets.

## Question

> For each gene, is its expression consistently different between triple-negative and ER-positive primary breast tumours?

The purpose is to establish a trustworthy list of genes raised in TNBC as the basis for identifying candidates worth characterising.

## Data

[GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135) — Breast Cancer RNA-seq, Varley et al., 168 samples.

The original study [1] asked a different question: whether read-through fusion transcripts occur in breast cancer. The tumour samples were a confirmation set for their two candidate fusions. No subtype-level differential expression analysis was reported.

**Samples used here:** 42 TNBC primary tumours and 42 ER+/HER2− primary tumours. Cell lines, uninvolved adjacent tissue and reduction mammoplasty samples were excluded.

Counts came from NCBI's precomputed RNA-seq count matrices for GEO, generated uniformly across all human RNA-seq runs in the archive.

## Method

Full detail in [`docs/methods.md`](docs/methods.md).

1. Retrieved the NCBI-generated raw counts matrix and the series matrix from GEO
2. Subset to the 84 tumour samples and built a sample-to-group table matching the column order of the counts matrix ([`scripts/prepare_inputs.py`](scripts/prepare_inputs.py))
3. Ran limma-voom in Galaxy with TMM normalisation
4. Filtered genes below 0.5 CPM in fewer than 42 samples — 19,653 of 39,376 removed, leaving 19,723
5. Significance at adjusted P < 0.05 (Benjamini-Hochberg) and |log2 fold change| ≥ 1

## Results

**3,291 genes differentially expressed** out of 19,723 tested: 1,658 higher in TNBC, 1,633 higher in ER+.

![Volcano plot](results/figures/volcano.png)

Full table: [`results/limma-voom_TNBC-ERpos.tsv`](results/limma-voom_TNBC-ERpos.tsv)

### Validation against known biology

The analysis was checked against genes whose behaviour is established before interpreting anything else. Negative log2FC means higher in ER+.

| Gene | log2FC | adj. P | Expected |
| --- | --- | --- | --- |
| FOXA1 | −5.64 | 7.6e−19 | higher in ER+ |
| ESR1 | −5.07 | 3.4e−19 | higher in ER+ |
| PGR | −4.96 | 1.2e−11 | higher in ER+ |
| GATA3 | −3.79 | 9.2e−18 | higher in ER+ |
| KRT5 | +2.10 | 3.2e−03 | higher in TNBC |
| MKI67 | +1.97 | 4.5e−06 | higher in TNBC |
| EGFR | +1.50 | 5.4e−06 | higher in TNBC |

ESR1, the gene defining the ER+ subtype, is 34-fold higher in ER+ tumours. The basal keratins and EGFR are raised in TNBC, and MKI67 confirms faster proliferation. All as expected.

**Coverage of known TNBC biology.** 21 of 28 established TNBC/basal-like markers were recovered in the up-in-TNBC list, including FOXC1, SOX10, ELF5, GABRP, BCL11A, PROM1, MSLN, SERPINB5, EN1, VGLL1 and ROPN1. The remaining seven were present but below the effect-size threshold. The list therefore captures the known biology of the subtype, which is the precondition for treating anything unfamiliar in it as worth investigating.

### Strongest differences

Higher in ER+: ANKRD30A (−8.61), TFF1 (−7.85), TFF3 (−7.63), AGR3 (−7.02). TFF1 and TFF3 are classic oestrogen-regulated genes; ANKRD30A is a breast differentiation antigen.

Higher in TNBC: FOXCUT (+5.60), VGLL1 (+5.46), CRABP1 (+5.27), ROPN1 (+5.03), EN1 (+4.81). FOXCUT is the upstream transcript of FOXC1, an established basal-like marker.

The luminal and basal programmes were both recovered without being sought.

### An observation on DNA repair genes, and why it is not pursued

This was not a question the analysis set out to answer. It arose while interpreting the results and is reported because the reason it is uninformative is itself worth recording.

Of 22 DNA repair genes examined, 21 were directionally higher in TNBC. Eight passed the significance and effect-size thresholds: RRM2 (+1.99), EXO1 (+1.90), TOP2A (+1.63), BLM (+1.51), CHEK1 (+1.47), XRCC2 (+1.45), BRCA2 (+1.21), CHEK2 (+1.14).

**This is most likely a proliferation signal rather than a repair-capacity signal.** Genes with no DNA repair role but strong cell-cycle association show comparable increases: BUB1 (+1.96), CDK1 (+1.86), AURKA (+1.30), CCNB1 (+1.14), FOXM1 (+1.12), alongside MKI67 (+1.97). DNA repair genes are cell-cycle regulated, and TNBC proliferates faster. Distinguishing the two explanations requires gene set testing with proliferation controlled, which this analysis does not do.

The useful conclusion here is methodological rather than biological: reading a gene set off a differential expression list is misleading unless proliferation is controlled, because anything cell-cycle-coupled rises in the faster-dividing group regardless of its function.

**BRCA1 showed no significant difference** (+0.26, adj. P = 0.41). This is expected and worth stating: BRCA1's role in TNBC is loss of function through mutation or promoter methylation. A non-functional BRCA1 is still transcribed, so RNA-seq cannot detect it. This is a limitation of the method, not a negative result about the biology.

## Limitations

- **This is a reanalysis.** The TNBC/ER+ expression difference is extensively characterised. Nothing here is a new finding.
- **Single cohort, no validation.** Results were not replicated in an independent dataset.
- **Proliferation is uncontrolled**, which confounds the DNA repair observation above.
- **Expression analysis is blind to mutation**, as the BRCA1 result illustrates.
- **Subtype assignment came from the original submitters' annotation** and was not independently verified.
- **The effect-size threshold was chosen after an initial run.** Running without one returned roughly 18,000 significant genes — statistically real differences too small to interpret. A threshold of |log2FC| ≥ 1 was then applied uniformly to all genes. This is recorded here rather than presented as a pre-specified choice.

## Next steps

The direction of this work is the uncharacterised fraction of the TNBC-upregulated list.

**Characterising understudied genes.** 223 of the 1,658 genes raised in TNBC (13%) are unnamed or functionally uncharacterised, predominantly long non-coding RNAs. LOC105378075 is among the most significant genes in the entire analysis (+3.48, adj. P = 1.8e−21) and has no described function.

The planned follow-up:

1. Literature triage of the strongest hits in both directions, to establish what is already described and where the uncharacterised ground actually begins
2. Rank TNBC-upregulated genes by differential expression against publication count (NCBI `gene2pubmed`) to identify strong but understudied candidates
3. Infer function by co-expression — correlate candidates against all other genes across the 84 samples, and interpret via the known genes they track with
4. Test whether candidates replicate in TCGA-BRCA, which also carries survival data

Gene set testing with proliferation as a covariate would be required to settle the DNA repair observation above, but is not a priority: the likely outcome is the absence of a repair-specific signal once proliferation is accounted for.

## Reproducing

```bash
# 1. Download from GEO (see data/README.md)
# 2. Prepare the inputs
python3 scripts/prepare_inputs.py \
    GSE58135_raw_counts_GRCh38.p13_NCBI.tsv \
    GSE58135_series_matrix.txt \
    output/
# 3. Upload both outputs to Galaxy and run limma-voom with the
#    settings listed in docs/methods.md
```

## References

1. Varley KE, Gertz J, Roberts BS, Davis NS, Bowling KM, Kirby MK, Nesmith AS, Oliver PG, Grizzle WE, Forero A, Buchsbaum DJ, LoBuglio AF, Myers RM. Recurrent read-through fusion transcripts in breast cancer. *Breast Cancer Research and Treatment* 2014;146(2):287–297. doi:10.1007/s10549-014-3019-2
2. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 2014;15:R29.
3. Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 2015;43(7):e47.
4. Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 2010;11:R25.

## Licence

MIT. See [`LICENSE`](LICENSE).
