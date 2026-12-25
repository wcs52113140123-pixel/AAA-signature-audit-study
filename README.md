# AAA and IPF signature audit

This repository accompanies the manuscript on calibration of published transcriptomic signatures using sigcalib. It contains study analyses, not the package distribution. The archived [R package](https://doi.org/10.5281/zenodo.25148308) and [derived AAA data](https://doi.org/10.5281/zenodo.25148312) have separate identifiers. The four R source files under vendor/sigcalib come from the archived release, with its licence and DESCRIPTION.

## Verify the included results

Run commands from the repository root. Use Python 3.10 or later and R 4.1 or later. No installation is needed beyond those interpreters for the four checks below. Use a fresh analysis directory for scripts that write results. Never replace the archived inputs.

~~~sh
python scripts/validate.py
python scripts/check_genetics.py
Rscript --vanilla scripts/check_ipf.R ipf/joint_null.rds
Rscript --vanilla scripts/check_disjoint.R
~~~

| Analysis | Informative external evaluations | Signatures | At least half | All |
|---|---:|---:|---:|---:|
| AAA, two selected cohorts | 136 | 102 | 17 | 8 |
| IPF, 12 family representatives | 811 | 90 | 32 | 2 |
| IPF, both arms at least eight | 548 | 90 | 41 | 11 |

For IPF the joint null uses 1,000 corpora. The primary expectations are 1.139 and 0.013. The restricted expectations are 2.231 and 0.085 (central 95% ranges 0–6 and 0–1). Each of these four comparisons has one-sided empirical P = 1/1,001. The size restriction removes GSE184316, GSE24206, GSE21369 and GSE52463 **after** scoring. Neither directions nor null gene sets are refitted. The old two-exclusion filter retained ten cohorts. Columns labelled script46_10 and kept_script46 and the corresponding diagnostic output describe that historical check only. The operative columns are min8_8 and kept_min8.

The supplied joint_null.rds is the original study file. An independent reconstruction from public data and frozen gene lists was identical as an R object, including the full null matrices, thresholds and observed AUCs. The full-precision null quantiles are important for tied AUCs. All 1,000 primary lenient and strict count pairs reproduce the reference CSV. Use min8_counts.csv for the restricted draws. The files beginning with null_corpus describe independent draws, a separate comparison. The original analysis plan remains frozen. The dated plan refers to a historical search export. The public snapshot here uses search_query.txt and screening.csv and links signatures by PMID.

## Rebuild the IPF scores and nulls

Use a separate Python environment. The requirements file covers the audit replay, not the full single-cell analysis. Environment history is under environment. Full IPF reconstruction fetches public GEO matrices, supplementary files, platform mapping tables and NCBI gene identifiers. Network access, several GB of free disk and sufficient RAM are needed. Updated live annotations may differ. Compare the source digests with ipf/inputs_sha256.csv. The two generated gzip platform tables may have different compression timestamps. Keep the original input snapshots if available.

~~~sh
python -m pip install -r environment/requirements-replay.txt
python scripts/ipf_get.py
python scripts/ipf_extra.py
python scripts/fetch_GPL14550.py ipf/cache
python scripts/44b_ipf_prepare.py
python scripts/ipf_overlap.py
Rscript --vanilla scripts/match_ipf.R ipf/matrices derived/replay
Rscript --vanilla scripts/replay_ipf.R ipf/matrices derived/replay
Rscript --vanilla scripts/check_ipf.R derived/replay/joint_null.rds
Rscript --vanilla scripts/ignore_families.R ipf/matrices derived/replay
python scripts/48_fig7_ipf.py
~~~

The replay recomputes the 1,080 signature–cohort scores, matched nulls, four disease contrasts (360 rows), joint draws and sensitivities. Eligibility, donor-family assignments and external status use the frozen study tables. The separate 18-series analysis has 1,611 evaluable rows, with 29 signatures meeting the lenient rule. Two thousand gene-disjoint subsets reproduce the archived results. GSE124685 and GSE184316 use a numeric ID with an optional X prefix. The LTRC denominator of 97 counts pairwise attempts, which may repeat donors. The 15 reciprocal GSE10667/GSE15197 matches are candidates. Composition AUCs and confidence limits can be recomputed from composition_fractions.csv. Refitting NNLS with script 47 also requires the original GSE136831 pseudobulk NPZ (k, n, P and sym).

The original implementation is available as an alternative in a scratch copy. Script 45 writes the audit tables and audit_b1000.rds. Run export_joint.R next. It writes four products to derived and compares the counts with the supplied reference. Script 46 reads ipf/joint_null.rds and audit_b1000.rds. To use new draws, stage the verified derived RDS in the scratch copy. Run 46 only after the additional cohort and disease matrices exist. These numbered scripts overwrite result tables in the scratch copy. NCORES defaults to one. Use one on Windows. SIGCALIB_R can override vendor/sigcalib/R.

## Recheck AAA and the benchmark

Extract the derived AAA archive into a directory named aaa_data. The four expected members and SHA-256 digests are in environment/archive_inputs.sha256. Use the exact Additional file 2 workbook as the first argument to script 44.

~~~sh
python scripts/validate.py aaa_data
python scripts/check_genetics.py aaa_data
Rscript --vanilla scripts/check_aaa.R aaa_data
python scripts/benchmark_midrank.py aaa_data
python scripts/44_threshold_overlap_sensitivity.py "Additional file 2_Supplementary Material.xlsx" derived
~~~

The AAA check recomputes AUCs from prepared expression matrices and quantiles from stored null samples. Two combinations lack coverage. Valid null counts range from 837 to 1,000. The primary rule selects cohorts by their median q95 after inspection. It differs from the signature-specific IPF rule. A direct q99 comparison with 1,000 draws also differs from the empirical P sensitivity in S13. The genetic counts use the 18,329-row MAGMA catalogue. Among nonmissing PP.H4 values, 18/2,517 aortic, 15/2,493 tibial and 5/72 plasma results exceeded 0.8. Six genes overlap between arteries. The positive rows include untiered genes and are listed in results/colocalisation_mapped.csv. The completed pre-mapping tables in results/coloc contain 29/3,608 and 20/3,477 positive arterial tests, with nine shared Ensembl IDs, plus 5/72 positive plasma tests. Counts from the input coverage file precede final test completion. Repeating the original mapping from scratch still requires the gene ID map.

The benchmark check first computes midranks and then replays script 09's seeded tie breaking and permutations for three Geneformer scores and detection, across three genetic sets. Twelve of 24 rows can be reconstructed from these inputs. The remaining rows require differential expression and the single-cell counts. The supplied per-cell data confirm that 400 of 650 eligible AAA cells contributed to the reported deletion results. See [Geneformer records](docs/Geneformer.md).

## Additional checks on the study outputs

After installing the replay requirements, run the following from the root.

~~~sh
python scripts/verify_tables.py
~~~

This checks colocalisation counts before and after MAGMA mapping, the comparison between harmonised and unharmonised Geneformer rankings, 60 top-k overlap points and all 12,611 primary per-gene shifts and detection counts from 222,313 gene–cell observations. The compact observation table has numerical cell indices and gene tokens only. It does not contain sample or donor identifiers. Optional source verification is documented in docs/Geneformer.md.

The supplied IPF matrices and labels are indexed in ipf/matrix_checksums.csv. After decompression and newline normalisation, 45 of 46 files matched the public reconstruction. The single difference involved three DGAT1 entries in GSE32537 (one unit at the fifth decimal place, documented in ipf/matrix_differences.csv). This series is outside the 12 representative cohorts. A separate run using the supplied GSE32537 matrix reproduced the 1,611 evaluable scores and null medians and 95th percentiles for the 18-series comparison within 1e-10 and gave 29 lenient calls. Source data files were not overwritten. With the author verification archive, the matrix check can also be run directly.

~~~sh
python scripts/compare_matrices.py ipf/matrices
~~~

## Full studies and figures

The repository includes selected intermediate data and final tables. End-to-end rebuilding requires additional inputs. Set AAA_AUDIT_ROOT to an absolute project root if running legacy analyses elsewhere. Prefer Linux for the raw-data and model steps. Scripts 01–04 prepare the bulk and single-cell data and score signatures. Script 06 summarises the audit. Script 02 writes an initial atlas.h5ad. The subsequent single-cell harmonisation and epithelial relabelling workflow is missing. Before using the downstream analyses, supply the final atlas_publication.h5ad, corresponding reference profiles, symbol_harmonization_map.csv and genes_reference_absent.csv. Do not substitute the initial atlas for the final reference. See [single-cell inputs](docs/atlas_inputs.md) for the exact files and independent checks. Scripts 12a and 12 supply the BayesPrism comparison. Phase 2 scripts implement the extended analyses. Use the study environment and actual sigcalib package for package-level scripts.

For the genetics analysis, obtain the public summary statistics and allowed reference files first. First obtain the Phase 3 sample panel and autosomal VCFs. From the repository root use python scripts/11_fetch_kg_validated.py followed by the chromosome numbers 1 through 22 to populate raw/kg1000/validated, or provide VCFDIR. Put integrated_call_samples_v3.20130502.ALL.panel in raw/kg1000. Run 10_build_g1000_eur.sh for the full reference. Script 10b takes explicit chromosome numbers for a partial rebuild. Use a path without spaces for the PLINK scripts. Stage the MAGMA annotations, aaagen.snploc, aaagen_maf01_hg38.parquet, gencode_v39_genes.tsv and ensg_entrez_map.tsv using the matching genome builds. These preparation inputs are not bundled. Run 20 and 25, retrieve QTL data with 22–24, construct matched inputs with 26, run 21 for colocalisation, and integrate with 27. Then run analyses 08, 10_genetic_set_audit, 09 and relevant secondary scripts. The raw model and genetic reference resources are subject to their original terms.

Use scripts/stage_inputs.py aaa_data to stage available AAA inputs without overwriting existing files. The panel CSVs under results/figure_source_data and the ipf tables are the published figure sources. They do not replace all processed objects expected by the original plotting code. The figure_inputs directory contains preparation scripts. For example, after provisioning the required intermediates run python scripts/figures_170mm/run_figure.py fig1 1.0 for a layout preview. The runner propagates rendering failures. The submission PDFs include final label and layout edits. Figure 7 is generated with script 48. Tables S8_FinnGen, S8_mapped_coloc, S8_coloc_tests and S14_min8 accompany the original supplementary data.

## Reproduction from the submitted tables

Use a new copy for replay. Do not run a fresh model analysis in a staged replay directory. From the project root, run the following after installing the replay dependencies.

~~~sh
python scripts/stage_inputs.py
python scripts/figures_170mm/run_figure.py fig1 1.0
python scripts/verify_tables.py
python scripts/check_atlas_inputs.py
~~~

The first two commands regenerate the six Figure 1 source tables and a plotting preview under scripts/figures_170mm/out. The layout report concerns the preview only. The initial 94 title and abstract exclusions in meta/corpus_flow.csv are provisional. Thirteen were returned to assessment, leaving the 81 reported in S1. The restored palette is from the study figure files. The results/replay tree contains CSV exports of Supplementary Tables S3 (B1000), S4 (summary), S8 (tiered genes only), S9 (compartment tests and symbol harmonisation) and S12. The six cohort sizes are from the Figure 1e source table. Staging copies these as plotting inputs, alongside the two Geneformer score tables and the colocalisation TSVs. They are derived results, not a substitute for recomputing the underlying models. Sheet S8_genetic_catalogue is limited to 172 strict and intermediate genes. Use the archived gene_genetic_support.csv for the full catalogue.

Figure 4a shows nominal FinnGen support, irrespective of direction. The two rings count 174/261 and 448/5,509. Among the 174, APOB and VEGFA have discordant directions, leaving 172 concordant genes (11 strict, 161 intermediate). The exclusive loose tier adds 434 genes across the whole catalogue. Results in results/finngen_bonferroni.csv correspond to S8_FinnGen and use the original Entrez identifiers. To check the ID mapping rather than only the two result sets, supply processed/genetics/work/ensg_entrez_map.tsv and processed/genetics/magma/magma_gene_results_merged.csv and add --ids to check_genetics.py. Regenerating Figure 4 requires the single-cell references, processed/genetics/phase2/references_by_dataset.pkl, processed/figure_inputs/fig4_nulls/analysis05_null_vectors.pkl and processed/genetics/celltype/{aaagen,finngen}_celltype.gsa.out. Do not load third-party pickle files without verifying their origin.

## Literature and author review

Over approximately one month ending in December 2026, Kanghui Dai used Claude Opus 5.5 (Anthropic) to assist with data extraction for both literature sets and to polish the English of the manuscript. During AAA extraction, Claude also suggested preliminary eligibility classifications. The authors checked all 248 AAA and 295 IPF screening decisions, all extracted data and all suggested language edits. The authors made all final eligibility decisions and take responsibility for the work.

The field final_author_reviewed records the authors’ confirmation. The earlier hand_checked and extraction_method fields describe the extraction stage. Historical LLM labels denote assisted extraction or preliminary recommendations. Final decisions and manual overrides remain in the audit records. The study did not use independent duplicate extraction. Use validation_class for final analyses. Historical role annotations and classification can differ. See meta/protocol_deviations.md for the dated decisions and corrections. The research model Geneformer is distinct from assistance with literature extraction and editing.
