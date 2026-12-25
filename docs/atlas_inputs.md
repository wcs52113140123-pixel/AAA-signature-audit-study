# Single-cell input inventory

The tables and deletion scores can be checked offline. The input files listed here are not included in this snapshot. Inventory from the repository root with python scripts/check_atlas_inputs.py. With --check atlas, --check smc or --check ipf, missing files or unexpected structure cause a non-zero exit. These optional checks need NumPy, and for H5AD also pandas and anndata. Allow memory for the count layer. Shape checks do not establish historical provenance.

## AAA atlas

Start from raw/scrna/GSE166676, GSE237230 and GSE224587 under raw/scrna (per-library compressed Matrix Market counts, feature or gene tables and barcodes), plus raw/scrna/GSE155468/*.txt.gz. Script 02 writes processed/scrna/atlas.h5ad and celltype_reference_initial.csv. These are initial objects only. Preserve cell order, original feature IDs, sample annotations and file digests.

The original symbol resolution, count merging, epithelial relabelling and final reference export steps are missing. Recover their scripts, the dated HGNC lookup, old and new labels per cell, and the count and feature checks before and after merging. The initial atlas must not be renamed to the final atlas. For downstream reuse supply these matching files under processed/scrna/.

| File | Required contents | Consumers |
|---|---|---|
| atlas_publication.h5ad | Harmonised gene names, unique cells, counts layer and dataset, sample, region, condition and celltype in obs. The expected full atlas retains 142,790 cells, with 2,691 labelled Epithelial_contaminant, including 2,367 from the two GSE166676 controls. | 12a, 33, 39a, SMC preparation |
| celltype_reference.csv | Final gene-by-cell-type reference with gene names in column one, 12 types excluding epithelial contaminants, 580 markers under script 06. | 06, 31, 33, 34, 39b |
| symbol_harmonization_map.csv | Source and resolved gene identifiers, status, merged_into_existing. The split-gene check counts 865 merges. | Supplementary Figures S4 and S6 |
| genes_reference_absent.csv | gene column listing 1,412 genes absent from at least one dataset. Check that 29,383 genes remain for the BayesPrism reference. | 12a, Figure S6 |

The original annotation tables and conversion scripts are needed to validate these objects independently. Preserve identifiers privately if required by the data terms. Script 12a generates bayesprism_ref/ref_genes.txt and the corresponding counts and sample tables. Run it before 12 or 39a.

## Geneformer and differential expression

Use processed/scfm/smc_counts_for_geneformer.h5ad for an exact input replay. Also recover the ordered eligible and tokenised cell manifests, the cell-index key for the 400 contributing cells, the original symbol-to-Ensembl lookup, tokenizer resources, model revision and weights (models/Geneformer/Geneformer-V2-104M), run settings, sample order and logs. The tokenized/smc.dataset and state_embs/smc_state_embs.pkl under processed/scfm are useful for comparison. Script 05 now requires fresh output directories and writes input and model hashes to run_settings.json. The 2,000-cell embedding cap is not an observed control count. See Geneformer.md.

If the exact input is unavailable, python scripts/prepare_smc.py path-to-map.csv accepts an approved two-column symbol,ensembl_id mapping. It creates candidate inputs and eligible_cells.csv from the final atlas in a clean working copy. It cannot establish which cells were perturbed historically. For Figure 6 comparisons restore processed/scfm/smc_de_cell_wilcoxon_AAA_vs_ascCtrl.csv and processed/scfm/smc_de_pseudobulk_limma_AAA_vs_ascCtrl.csv and their generating code.

## IPF composition

Supply the original GSE136831 pseudobulk NPZ and its construction code. The suggested local name is ipf/GSE136831_pseudobulk.npz. The historical filename is unknown. Pass a different location with --ipf. The NPZ should contain k (disease|donor|celltype), n (cell counts), P (genes by groups) and sym (gene symbols). Use plain string arrays. Run script 47 with the NPZ as its first argument and the matrix set in ipf/matrices in a separate analysis copy. This input affects composition reconstruction, not the joint-null replication or minimum-group-size analyses.
