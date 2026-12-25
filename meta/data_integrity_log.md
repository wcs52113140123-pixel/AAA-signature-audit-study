# Data integrity log (AAA signature audit)

Each entry: dataset, the check, evidence, and the decision for the analysis.

## GSE47472 (Illumina HT-12 v4; AAA neck 14 vs organ donor 8)
- **Check.** Biological sanity of deposited expression data.
- **Evidence (2026-12-05).**
  1. Aortic smooth-muscle markers are at background in the raw (non-normalized) file: ACTA2 ≈ 7.0 and MYH11 ≈ 7.0–7.6 log2. In the same lab's GSE57691 on the same platform they are 13.9 and 12.7. Median within-sample percentile of 6 SMC markers is 0.53, versus 0.894–0.993 (cohort medians) in every other cohort.
  2. Sex-chromosome markers are both at background: XIST ≈ 7.8 and RPS4Y1 ≈ 6.9 log2. A human sample cannot lack both.
  3. The correlation structure of sex genes is inverted: XIST is positively correlated with the Y genes (r 0.82–0.86). GSE57691 shows the expected pattern (XIST negatively correlated with Y genes; Y genes r 0.73–0.92 with each other).
  4. The mean expression profile across shared probes is uncorrelated with GSE57691 (r = −0.007). Within-dataset sample-sample correlations are high (median best r 0.98).
  5. The authors' processed series matrix agrees probe-by-probe with the raw file (median per-probe r = 0.895), so both deposited files carry the same problem.
- **Interpretation.** The probe IDs and the intensity values appear to be misaligned in the deposited data. Probe-level biology cannot be trusted.
- **Decision.** Excluded from the primary analyses. Reported as a data-integrity finding. Every published signature that used GSE47472 for discovery or validation will be flagged.
- **Prior work.** Hu C. (Zenodo 23609418, with an open companion record 23655968; October 2026) independently reported that GSE47472 values are row-shifted relative to their probe IDs and released a corrected matrix; their literature check flagged 39 of 51 papers using this dataset. Our check is an independent confirmation. Plan: use Hu's corrected matrix as a sensitivity cohort after re-verifying it with the same marker and sex-gene checks, and quantify how published signature AUCs change between the original and corrected matrices.
- **Possible shared controls.** In the pilot, 12 of 27 papers used both series. A possible overlap involving eight donor controls motivated the later fingerprint analysis. Donor sharing between GSE47472 and GSE57691 remains inconclusive.

## GSE183464 (RNA-seq FPKM; AAA 7 vs normal abdominal aorta 7)
- **Check.** Agreement between expression-inferred sex and metadata sex. XIST is absent from the deposited gene list, so 7 Y-chromosome genes were used.
- **Evidence.**
  - GSM5557975 and GSM5557977 are labelled male but have FPKM = 0 for all 7 Y genes (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY, USP9Y, ZFY).
  - GSM5557974, GSM5557976, GSM5557982 and GSM5557985 are labelled female but express Y genes at male levels (RPS4Y1 54.6–70.3 FPKM).
  - 6/14 samples are discordant.
- **Interpretation.** Sample metadata (at least the sex field) does not match the expression data. A sex-field error or sample swap is possible; the disease labels cannot be checked independently.
- **Decision.** Retained in the primary analysis, with a sensitivity analysis excluding this cohort. Reported as a metadata-integrity finding.

## GSE345146 (2026; labelled human AAA 5 vs control 3, hg19)
- **Check.** Species and plausibility of the count matrix.
- **Evidence.**
  - GEO metadata states Homo sapiens with TopHat alignment to hg19. However, the deposited count table uses mouse-style gene symbols: 46,003 of 47,480 identifiers contain lower-case letters (e.g. Acta2, Myh11, 0610007P14Rik).
  - Aortic marker counts are implausibly low (Acta2 0–67 reads; Myh11 0–233 reads).
- **Decision.** Excluded. Reported as a data-integrity finding.

## GSE202267 (RNA-seq counts; AAA 4 / TAA 4 / normal 4)
- **Note.** Some genes in Control4 are tens of times higher than in other samples (e.g. AAMP 1635 vs 1–56). Library sizes and full sample QC are still pending.

## Checks pending at the time of this early log
- GSE232911 and GSE165470 (Affymetrix): RMA was in progress.
- Cross-series duplicate detection for all cohorts on harmonised genes.

## GSE166676 (scRNA-seq; AAA 4 vs "non-aneurysmal control" 2)
- **Check.** Cell-identity sanity of the control samples (triggered by implausible SMC differential expression).
- **Evidence.**
  - Epithelial-like cells (≥ 2 of EPCAM, KRT8, KRT19, TFF3 detected) make up 73.1% of GSM5077732 ("AAA20191127", control) and 15.6% of GSM5077731 ("AAA20190703Tissue", control). Every other library is ≤ 1.7%.
  - In the controls, cells that cluster with SMC express TFF1/TFF3/AGR2/KRT19 and lack SMC contractile genes (mean log-normalised TAGLN 0.17 vs 0.66 in AAA SMC; CNN1 0.01).
  - Subclustering isolated an epithelial subcluster: 1,889 cells, 86% from these two controls, mean epithelial score 1.51 vs SMC score 0.35.
  - In total, 2,691 cells were relabelled "Epithelial_contaminant", 2,367 of them from the two GSE166676 controls.
- **Interpretation.** The deposited control libraries contain a large non-vascular, gastrointestinal-like epithelial component. They are not usable as non-aneurysmal aortic SMC references. Studies that used these controls for AAA-vs-control single-cell contrasts may be affected (GSE166676 appears in 11 corpus papers).
- **Decision.**
  - Epithelial contaminant cells are excluded from the reference matrix.
  - GSE166676 controls are excluded from the Geneformer goal state; GSE155468 ascending non-aneurysmal SMC are used instead (region confounding is a stated limitation).
  - Reported as a data-integrity finding.

## 6. Gene-symbol version mismatch across scRNA datasets (pipeline-level; corrected by symbol harmonisation)
- **Cause.** GSE155468 (2020) uses older HGNC symbols (SEPT7, CTGF, NOV, CYR61, FAM129A, C2orf40, …). GSE237230 and GSE224587 use current symbols (SEPTIN7, CCN2, CCN3, CCN1, NIBAN1, ECRG4).
- **Effect.** A symbol-keyed outer join splits 865 genes into two columns, each zero-filled in the other datasets. This produces spurious "absent in control" DE hits with log2FC ≈ 30. It also silently drops old-symbol counts during symbol→Ensembl mapping for foundation-model tokenization.
- **Separately,** 1,412 genes are missing from at least one dataset's feature set (Cell Ranger reference differences). These are indistinguishable from true zeros and must be excluded from cross-dataset contrasts.
- **Relevance to the field.** Any published AAA scRNA integration that merges these datasets by symbol is exposed to this artefact.
