# Historical protocol draft (5 December 2026)

This edited research record describes the initial plan. See protocol_deviations.md for implementation and later amendments. It is not a registration.

**Title.** Do published gene signatures for abdominal aortic aneurysm replicate? A genetics-anchored computational audit

**Design.** Secondary analysis of public data (meta-research + computational re-analysis). No new human or animal data are collected. 

## 1. Hypotheses
- **H1 (replication).** In leave-one-cohort-out (LOCO) evaluation, the majority of published AAA diagnostic transcriptomic signatures do not exceed the 95th percentile of size-matched random gene sets.
- **H2 (confounding).** Signature discrimination between AAA and control tissue is substantially attenuated after adjustment for estimated cell-type composition, and differs by control-tissue type (organ donor vs. aorto-iliac occlusive disease vs. other).
- **H3 (leakage).** Studies that "validate" on GEO series overlapping (by series or by duplicated samples) with their discovery data report higher AUCs than studies using non-overlapping validation data.
- **H4 (genetic anchoring).** Genes in published signatures are not enriched for human genetic support for AAA. A genetics-anchored gene set generalises across cohorts at least as well as the best published signatures.
- **H5 (foundation-model benchmark; two-sided).** In-silico perturbation rankings from single-cell foundation models (including Geneformer) recover genetically supported AAA genes better than differential-expression rankings. No direction is assumed.

## 2. Data
### 2.1 Signature corpus
- **Source.** PubMed and Europe PMC, publication years 2014–2026.
- **Inclusion.** Human AAA; the signature (or hub genes) is derived from transcriptomic data (bulk or single-cell, any public repository); the final gene list is stated explicitly in the paper or its supplement.
- **Exclusion.** Thoracic aneurysm or dissection only; animal-only studies; non-coding-RNA-only signatures (analysed separately if n ≥ 10).
- **Planned extraction.** Model-assisted extraction with two human reviewers checking gene lists and a second check on 20% of other fields. See the deviation record for the actual review.

### 2.2 Expression cohorts
- **Human AAA tissue cohorts, reprocessed from raw data where available.** GSE57691, GSE47472, GSE7084, GSE183464, GSE202267, GSE269845, GSE232911 (case–control); GSE98278 (stable vs. ruptured); GSE165470 and GSE205071 (within-AAA phenotypes); GSE119717 (perivascular adipose; secondary).
- **Single-cell references.** GSE166676, GSE237230 (human AAA); GSE155468 (non-AAA aortic reference).
- **Cohort eligibility for primary LOCO analysis.** Human abdominal aortic tissue with ≥3 AAA and ≥3 control samples.

### 2.3 Genetic data
- **Discovery.** AAAgen 2023 meta-analysis summary statistics (Roychowdhury et al., Nat Genet 2023).
- **Independent replication.** FinnGen R13 I9_ABAORTANEUR (not part of AAAgen).
- **QTL resources.** GTEx v8 artery–aorta eQTL (via eQTL Catalogue); UKB-PPP plasma pQTL.

## 3. Outcomes
- **Primary.** Proportion of signatures whose LOCO AUC exceeds the 95th percentile of 1,000 size-matched random gene sets in at least half of the eligible external cohorts.
- **Secondary.**
  - Random-effects pooled external AUC per signature, compared with the AUC the original paper reported.
  - Attenuation of AUC after composition adjustment.
  - Heterogeneity explained by control type.
  - Odds ratio for genetic support among signature genes.
  - Pooled AUC of the genetics-anchored set.
  - AUPRC of foundation-model vs. differential-expression rankings.

## 4. Analysis plan
1. **Scoring.** Uniform, model-agnostic scoring of every signature: singscore (primary) and ssGSEA (sensitivity). Signatures with reported directions are scored with signed (up/down) sets.
2. **Leave-one-cohort-out (LOCO).** Each held-out cohort is scored with no information from that cohort. Any batch correction is fitted on training cohorts only. Where a signature has published coefficients, the original model is also evaluated.
3. **Null distribution.** 1,000 random gene sets matched on size and on mean expression decile (to control for expression-level bias).
4. **Leakage detection.**
   - Pairwise sample correlation across all series on shared genes; candidate duplicates flagged at Pearson r > 0.99 and confirmed with sex-gene and genotype-proxy concordance.
   - Every study's discovery/validation design is mapped against GEO series overlap.
5. **Confounding.**
   - Cell composition is estimated with BayesPrism (primary) and MuSiC (sensitivity), using the human AAA single-cell reference.
   - Logistic models are fitted with and without composition covariates, and the change in AUC is reported.
   - Analyses are stratified by control type.
6. **Genetic support.**
   - Gene-level methods: MAGMA (35 kb up / 10 kb down window); S-PrediXcan or FUSION TWAS with artery–aorta models; SMR/HEIDI and coloc (PP.H4 > 0.8) with eQTL and pQTL data.
   - A gene counts as "genetically supported" if it is significant in at least 2 methods in AAAgen and replicates directionally in FinnGen R13 (P < 0.05).
   - Enrichment among signature genes is tested by logistic regression adjusted for gene length and expression level.
7. **Foundation models.**
   - Pretrained Geneformer checkpoints, fine-tuned for AAA versus control cell state where controls exist (otherwise state classification).
   - In-silico deletion of each expressed gene; rankings evaluated against the genetically supported set (AUPRC, top-k enrichment).
   - Comparators: differential expression, random ranking and an expression-level-only baseline. Results are reported per cell type.
8. **Multiplicity.** False discovery rate (Benjamini–Hochberg) within each secondary family.
9. **Pre-specified sensitivity analyses.** Excluding the AAA-neck cohort (GSE47472); RNA-seq-only cohorts; signatures of ≤10 vs. >10 genes; using AAAgen without UK Biobank.

## 5. Deviations and transparency
- All deviations from this plan will be time-stamped and reported.
- Code will be released on GitHub and archived on Zenodo with a DOI. Derived data (harmonised matrices, signature atlas) will be shared under CC-BY.
- Authors' prior knowledge: published AAA studies have been read for scoping. No signature has been re-scored before registration.