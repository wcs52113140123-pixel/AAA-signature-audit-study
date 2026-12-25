# Geneformer evidence and reproducibility

The starting pool comprised 650 AAA smooth muscle cells (427 from GSE237230, 176 from GSE166676 and 47 from GSE224587). The supplied perturbation results cover 400 cell indices, 0–399. The 3,326 GSE155468 control cells form the available reference pool. The embedding step has its own maximum of 2,000. The exact number used to construct the reference embedding cannot be recovered from the deletion output.

## What the files establish

The supplied execution record was compiled after the runs. No historical console log or environment overrides were retained. Script 05 defaults to ISP_MAX_CELLS=400 and ISP_BATCH=64. The [Geneformer perturbation implementation](https://huggingface.co/ctheodoris/Geneformer/blob/main/geneformer/in_silico_perturber.py) uses a cell index and a within-cell batch index in its output names. Each cell index here has two complementary files, with batch suffixes −1 and 0. Each has the same gene tokens in the start and goal dictionaries. No gene token is repeated within a cell. The 800 files therefore provide 222,313 deletion measurements across 400 indexed cells.

The per-gene counts and means reconstructed from the raw files match all 12,611 records in the primary shift table. Maximum detections for one gene were 389. The primary table is byte-identical to the public archive. The unharmonised comparator has 12,525 records. The overlap by Ensembl ID is 12,397 and the rank correlation is 0.598801. The benchmark universe contains 11,504 genes with genetic results.

## Reproduction

Use python scripts/verify_tables.py for the included results. The shard manifest lists each original file by index and batch, its SHA-256 digest and its measurement count. The verification script reads numeric pickle opcodes without deserialising the pickle objects. For local rechecking from the author archive, create derived first and run the following.

~~~sh
python scripts/verify_author_zip.py AAA_IPF_verification_files.zip derived/shard_manifest.csv derived/deletion_shifts.csv.gz
~~~

The original cell IDs, input order, complete runtime configuration and model checkpoint have not been recovered. For an independent model rerun, obtain the original atlas, input h5ad and gene mapping, tokenizer files, checkpoint and state embeddings. The prepare_smc.py script is a reconstruction aid. Supply an author-verified CSV with symbol and ensembl_id columns. Use a clean work area for each run. De novo differential-expression comparisons also require the cell-level Wilcoxon and pseudobulk limma tables. Record completed cells and link all outputs to the input manifests and run configuration.
