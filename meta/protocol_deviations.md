# Protocol deviations and amendments

Publication extract of the dated research log, with final review and run status supplied by the authors. Earlier decisions are included for traceability.

**Protocol.** Unregistered study draft dated 5 December 2026, written before rescoring.

**Registration status.** The draft was not deposited on OSF before analysis. This release presents the historical plan and subsequent amendments.

**Notation.** Each deviation lists what was planned → what was done → why (when it was decided relative to seeing outcome data).

## A. Corpus and extraction
- **A1. Human verification of extraction.**
  - Planned: every gene list verified by two human reviewers; 20% of other fields double-checked; Cohen's κ reported.
  - Extraction stage. Of 104 eligible records, 42 were fully checked, 26 had pilot adjudication and direction checks, and 36 were marked no at this stage. The automated text check matched 440 of 442 entries. Two gene names were verified manually.
  - Final stage. Kanghui Dai used Claude Opus 5.5 (Anthropic) to assist with data extraction for both literature sets and to polish the English of the manuscript. During AAA extraction, Claude also suggested preliminary eligibility classifications. The authors checked all 248 AAA and 295 IPF screening decisions, all extracted data and all suggested language edits. The authors made all final eligibility decisions and take responsibility for the work. Independent duplicate extraction and inter-rater agreement were not performed.
- **A2. Abstract-only records.** 17/104 eligible papers were extracted from abstracts only (full text not retrievable). They are flagged as provisional and included.

## B. Cohorts and preprocessing
- **B1. GSE47472.**
  - Planned: included in primary analysis; excluded only as a sensitivity analysis.
  - Done: excluded from all primary analyses.
  - Why: probe–value misalignment (sex genes and SMC markers at background; inverted sex-gene correlation). This independently confirms an earlier report (Hu C., Zenodo 23609418/23655968). Identified during preprocessing QC; GSE47472 was never part of the primary cohort set in the audit engine.
- **B2. GSE183464.**
  - Retained; 6/14 sex labels are discordant with chrY expression.
  - Added sensitivity analysis excluding it: 18/102 replicate (17.6%, 95% CI 10.8–26.4%) vs 17/102 in the primary analysis.
- **B3. GSE166676 controls.** Excluded as single-cell control references and as the goal state for the foundation-model analysis: 73.1% and 15.6% of cells are epithelial-like (EPCAM/KRT8/KRT19/TFF3).
- **B4. Gene-symbol harmonisation** (not in protocol; added after a pipeline defect was found).
  - Problem: scRNA datasets use different HGNC symbol versions (SEPT7/SEPTIN7, CTGF/CCN2 …). A symbol-keyed merge split 865 genes.
  - Fix: all scRNA and bulk matrices were mapped to current HGNC (unique org.Hs.eg.db alias), and 1,412 genes absent from ≥1 Cell Ranger reference were removed from cross-dataset contrasts.
  - Symbol harmonisation changed the primary result from 18/102 before harmonisation to 17/102 after harmonisation.
- **B5. Added cohort and dataset.** GSE224587 (scRNA, AAA) was added to the single-cell reference. GSE141032 (SRA only) and a corrected GSE47472 matrix (Zenodo blocked from the analysis network) were not used.

## C. Scoring and primary outcome
- **C1. Scoring method.**
  - Planned: singscore (primary) and ssGSEA (sensitivity).
  - Done: a rank-based signed score equivalent to uncentred singscore. Gene directions were learned from training-cohort standardised mean differences. Author-stated directions were used as a sensitivity analysis (9/51 replicate vs 8/51 with learned directions on the same set).
  - Not done: ssGSEA.
- **C2. Published model coefficients.** Planned evaluation of original models with published coefficients was not done.
- **C3. Informative-cohort restriction.**
  - Planned: replication in ≥ half of eligible external cohorts.
  - Done: the primary outcome is evaluated only in cohorts where the median matched-null q95 rounded to three decimals is < 0.999 (GSE57691, GSE232911).
  - Why: in GSE7084, GSE183464, GSE202267 and GSE269845 (n ≤ 15) the matched-null q95 reached 1.0 in 381 of 388 evaluable external comparisons. Seven comparisons had lower thresholds. **This restriction was decided after the first full audit run had been inspected (i.e. it is post hoc).** Unrestricted, protocol-as-written result: 0/104 replicate (95% CI 0–3.5%). Only 2 of 388 signature–cohort evaluations in the uninformative cohorts exceed the null, because a null 95th percentile of 1.0 cannot be exceeded. This degenerate outcome motivates the restriction.
- **C4. Stricter criterion** (added). Exceeding the null 95th percentile in *all* informative external cohorts: 8/102 (7.8%, 95% CI 3.4–14.9%).
- **C5. Pooled AUC.**
  - Planned: random-effects pooled external AUC per signature vs reported AUC.
  - Done: median external AUC in informative cohorts vs the paper's reported AUC (paired Wilcoxon, n = 45). Pooling across only two informative cohorts was not meaningful.
- **C6. Signature-size sensitivity.**
  - Planned split: ≤10 vs >10 genes. Uninformative, because 101/102 signatures have ≤10 genes.
  - Replaced by 1–3 / 4–5 / ≥6 genes: replication 16% / 8.7% / 24.1% (Fisher p = 0.33).
- **C7. Within-AAA secondary tasks** (added): rupture (GSE98278), large vs small (GSE57691), wall stress (GSE205071, unpaired and paired).

## D. Leakage (H3)
- **D1. Not done as planned.** Neither the pairwise sample-correlation duplicate scan nor the series-overlap mapping was performed as specified.
  - Replaced by: classification of each paper's validation design (none / internal / external; reuse of GSE47472/GSE57691; reliance on uninformative cohorts).
  - Also replaced by: comparison of reported vs re-estimated external AUC, which showed no inflation (0.861 vs 0.851, p = 0.25).
  - H3 is reported as not supported in the tested form.

## E. Composition (H2)
- **E1. Method.**
  - Planned: BayesPrism primary, MuSiC sensitivity.
  - Done: NNLS with an atlas-derived marker reference (580 markers), and BayesPrism v2.2.3 as specified (3,395 markers; all-protein-coding sensitivity run). Both are reported. MuSiC was not done.
  - Outcome: low SMC fraction beats the median signature under both methods. High immune fraction is method-dependent (BayesPrism AUC 0.765 in GSE57691 vs NNLS 0.980), so headline conclusions rest on SMC loss.
- **E2. Added unfitted comparison.** The planned adjusted-logistic-model comparison uses in-sample-fitted composition models, which is unfair against out-of-sample signature AUCs. Single unfitted composition variables are therefore the headline comparison. Fitted models and likelihood-ratio tests are reported as secondary.
- **E3. Stratification by control type.** Not done: only GSE57691 has a second control type (AOD, n = 9), so AOD was set aside.

## F. Genetics (H4)
- **F1. Methods.**
  - Planned: MAGMA, TWAS (S-PrediXcan/FUSION), SMR/HEIDI and coloc.
  - Done: MAGMA, eQTL coloc (GTEx v8 aorta and tibial artery) and pQTL coloc. TWAS and SMR/HEIDI were not run. "≥2 methods" was therefore assessed over three methods.
- **F2. LD reference.** The official MAGMA 1000G EUR panel was unreachable (Zenodo 403), so a 1000G phase 3 EUR panel was built from the source VCFs.
- **F3. pQTL.** UKB-PPP and deCODE were not accessible. INTERVAL (Sun 2018) and AGES (Gudjonsson 2022) from the GWAS Catalog were used; of 261 Bonferroni genes, 78 had a pQTL study available. Of these, 70 had a completed test and eight did not. The other 183 had no study available.
- **F4. Enrichment test.**
  - Planned: logistic regression adjusted for gene length and expression.
  - Done: permutation against random gene sets matched on MAGMA SNP-count bins (B = 10,000).
- **F5. Extra tiers.** Intermediate and loose tiers were added; the loose tier is provisional because eQTL coverage is incomplete.
- **F6. AAAgen without UK Biobank.** Not available; not done.

## G. Foundation models (H5)
- **G1. Model in the reported benchmark.** Geneformer V2-104M.
- **G2. Fine-tuning.** None. Among 650 eligible AAA SMCs, the reported analysis includes 400 cell indices (0–399) with two perturbation files each. All 12,611 gene-level shifts and detection counts were verified from these files. The code defaults to 400. The original shell environment was not recorded.
- **G3. Goal state.** Ascending-aorta non-aneurysmal SMC (GSE155468) because of B3. The region confound (ascending vs infrarenal) is a stated limitation.
- **G4. Comparators.**
  - As planned: cell-level Wilcoxon, pseudobulk limma-voom, detection count, mean expression, random.
  - Added: detection-stratified permutation.

## H. Multiplicity
Benjamini–Hochberg within each secondary family, as planned. For H5, 24 ranker × gold-standard tests are reported unadjusted, with Bonferroni noted in the text.

## I. Exploratory analyses added after the primary results (2026-12-06)

These analyses were added after the primary results were known, with the aim of identifying interpretable positive findings. They are exploratory. Every variant tested is listed below, including null results.

**Reported as findings.**
- **SMC-axis variance decomposition** (15_smc_axis_explains.R). R² 0.37–0.45 across 2 cohorts × 2 deconvolution methods.
- **Minimum informative cohort size** (16_informativeness_curve.R).
- **Cell-compartment analysis of genetic vs signature genes** (genetic stromal skew; signature immune skew; direct contrast).
  - Robustness: 5 single-cell references.
  - Not robust: genetic stromal skew using FinnGen-only genes (OR 0.77–1.10, ns). This is reported.
- **MAGMA gene-property cell-type analysis.** AAAgen nominal (endothelial, fibroblast, SMC; p 0.008–0.015); not significant after Bonferroni correction; not replicated in FinnGen. This is reported.

**Tested and found null or not robust** (reported in Supplementary Note 2):
- SMC fraction vs rupture. NNLS AUC 0.835, but BayesPrism 0.674, a marker score 0.535 (matched-null p = 0.77), and BayesPrism in large AAA only 0.46.
- SMC fraction vs aneurysm size, regional wall stress (paired) and thrombus coverage (mixed results).
- Composition-adjusted differential expression for recovering genetic genes: no consistent signal.

## J. Additional robustness analyses (7 December 2026)

These exploratory analyses followed the primary results and Section I.


- **J1. Replication chance baseline and multiplicity (analysis01).**
  - Engine nulls regenerated with the original seeds and saved (`30_null_matrices.R`); exact match to stored q95/percentiles (max |diff| 5.6e-16).
  - Per-cohort empirical p = (1 + #null ≥ obs)/(B + 1) in informative external cohorts; Fisher and Stouffer combination; BH over 102 signatures.
  - Replicate-corpus null (R = 1,000): identical rules applied to pseudo-signatures drawn from each signature's own matched null (leave-draw-out). Variant A: independent draws per cohort. Variant B: one shared random gene set per dual-cohort signature (decile matching in GSE57691; approximate in GSE232911).
  - **Added after seeing B = 1,000 results:** with B = 1,000 the minimum single-cohort p is 1/1001, so BH over 102 tests cannot reach q < 0.10. A second run with B = 20,000 new null draws in the two informative cohorts was therefore added (`30b`, `32b`). It changed the lenient count from 17 to 18 (signature 41702190 moved across the q95 boundary, p 0.055 → 0.049) and the q99 count from 4 to 2. Both runs are reported.
  - Strata: single- vs dual-cohort evaluable; sensitivity excluding the 17 abstract-only papers.
  - Note: the q99 count in `sens_replication_criterion.txt` (2) used a different operationalisation; with "AUC > null q99 in ≥ half" it is 4 (B = 1,000) or 2 (B = 20,000).
- **J2. SMC axis within groups (analysis03).** External evaluations only. Spearman ρ(score, SMC fraction) computed across all samples (original definition), within AAA only and within controls only. NNLS and BayesPrism. 20 matched random sets per signature (Section I used 5). Model AUC ~ |ρ| × type; signature-clustered bootstrap (2,000). Repeated after removing deconvolution marker genes (NNLS: 580 atlas markers; BayesPrism: 3,395 `select.marker` genes, which removes 10/38 and 14/98 signatures entirely). Added: AUC of the score after residualising on SMC fraction, published vs matched random.
- **J3. Compartment divergence, locus-aware and expression-matched (analysis05, analysis09).**
  - Symbol harmonisation of the genetic gene table (Entrez-based, then unique alias): 1,150 symbols updated; 4 tiered genes rescued into the atlas (STN1, CCN6, NECTIN2, CASTOR1). The atlas reference has no remaining unique-alias symbols.
  - Discovered: the earlier draft numbers (161 genes, 59.6% vs 46.3%) were computed **without** the CPM ≥ 1 filter stated in the earlier draft Methods; the per-reference robustness table used the filter. Both versions were run.
  - Loci: single-linkage clustering of gene bodies within 1 Mb (GRCh37). The AAAgen lead-locus windows were not used because the lead-locus file is GRCh38 and gene coordinates are GRCh37.
  - Nulls: (a) expression-matched genes (decile of mean atlas CPM; sensitivity: max and median CPM); (b) whole-locus permutation (contiguous blocks of the same gene count matched on mean expression decile; 5,000 permutations); (c) one-gene-per-locus matched null. Five references (integrated + four single-dataset references rebuilt as pseudobulk CPM from `atlas_harmonised.h5ad`), ± CPM filter, ± exclusion of whole loci containing APOA5/APOC3/LPA/CETP/SCARB1/LDLR/PCSK9/CHRNA3/CHRNA5/PSMA4/IREB2/HYKK.
- **J4. Control-tissue confounding (analysis06, analysis04).** GSE57691 AAA (n = 49) vs AOD (n = 9): composition AUCs with DeLong CIs; all external signatures with LOCO directions (trained on the other five primary cohorts) vs matched nulls (B = 1,000). DeLong CIs added for all composition baselines. The existing composition-plus-signature LRT table was summarised. Finding: all 15 GSE57691 LRT results with FDR < 0.1 arise from complete separation (fitted AUC = 1); they are invalid.
- **J5. sigcalib (analysis13, analysis14).**
  - (a) Package (0.1.0) vs engine: all 104 signatures × 6 cohorts.
  - (b) Simulation benchmark (`37_analysis14_simulation_benchmark.R`): 960 design cells × 200 replicates (G = 1,000 simulated genes, B = 200 null sets per replicate; reduced from the audit's B = 1,000 for run time).
  - (c) Alternative scoring (mean z-score; closed-form ssGSEA validated against GSVA, r ≥ 0.999998) and alternative null (unmatched random genes), B = 1,000 each.
  - Release folder `sigcalib_release/` (v0.2.0): adds `empirical_p`, `combine_p`, `replication_calls`, `null_replication_count`, `simulate_cohorts`, `simulate_operating_characteristics`; `loco_audit(return_null = FALSE)` default output unchanged. README, MIT LICENSE, vignette, tests. `R CMD check --no-manual`: Status OK. At this historical checkpoint release metadata was pending. The package was subsequently archived at https://doi.org/10.5281/zenodo.25148308.
- **J6. Follow-up (analysis07): deconvolution validation.** 300 pseudo-bulk mixtures (75 per atlas dataset; control-like/AAA-like Dirichlet profiles; 1,500 cells each, cells drawn with replacement) with leave-one-dataset-out NNLS and BayesPrism references, counts and array-like scales, and in-sample references for comparison. Scripts `39a–39d`. Truth was recorded both as cell fraction and as UMI fraction; UMI fraction is the primary truth because both methods estimate mRNA share. The array-like transform (log2(20 + 0.5·CPM^0.8) + N(0, 0.15)) is an assumption, not calibrated to a specific platform. Composite metrics (SMC + pericyte; stromal) were added after the SMC-only results were inspected.
- **J7. Follow-up (analysis15/analysis31): data-integrity operating characteristics.**
  - Duplicate scan across all 10 bulk cohorts (`40`). The r > 0.99 flag was applied and reported.
  - A best-partner-gap analysis was added after inspecting the GSE57691–GSE98278 distribution (post hoc). All 31 GSE98278 elective arrays had distinct GSE57691 best partners, consistent with re-deposition.
  - Label-free donor-fingerprint tests for GSE47472 vs GSE57691 (`41`, `41b`, `41c`): the RMSE criterion was run first and was uninformative. A scale-invariant correlation criterion and a positive control were added after it; all three variants are reported.
  - Sex-concordance swap simulations (recorded labels in GSE7084/GSE183464; pseudo-truth elsewhere, circular by construction).
  - Marker-sanity misalignment simulation with three flag rules (`42`).
  - New defect found: GSE205071 GSM6204818 is a constant column. It was excluded from the analysis15 QC runs only; earlier GSE205071 results were not re-run in this phase.
- **J8. Second follow-up.**
  - (a) GSE205071 unpaired and paired wall-stress analyses re-run as stored (exact reproduction) and excluding patient 15_007. Empirical p and BH-FDR were added; the original paired analysis had none.
  - While doing so, a GEO title typo (GSM6204811, "patient 14_010baortic wall") was found that had left patient 14_010 unpaired. A third variant with the pairing fixed was added after this was discovered.
  - (b) Stromal / immune / stromal-minus-immune unfitted AUCs with DeLong CIs, NNLS and BayesPrism. Because the 12 fractions sum to 1, the three predictors are mathematically identical. This is reported rather than presented as three analyses.
  - (c) Corpus exposure table for GSE98278/GSE57691.
  - Also: recorded sex for GSE205071 and GSE155468 donors had been missed in J7. Sex QC was re-run on these labels (GSE155468 on per-sample pseudobulk log2 CPM), correcting the J7/analysis15(ii) statement.