# Software versions

Versions below come from the analysis logs, the installed libraries or the environment itself. A dash means that the exact
version was not recorded in the project files.

## Main audit (scripts 01-44)

| Software | Version | Source |
|---|---|---|
| R | 4.4.3 (package libraries); 4.4.1 (colocalisation) | library build records; genetics methods log |
| BayesPrism | 2.2.3 | installed library |
| coloc | 5.2.3 | genetics methods log |
| preprocessCore | 1.68.0 | installed library |
| data.table, limma, edgeR, nnls, pROC, oligo, org.Hs.eg.db | - | |
| Python | 3.11.18 | genetics methods log |
| pandas / scipy | 3.1.2 / 1.17.1 | genetics methods log |
| pyliftover | 0.4.1 | genetics methods log |
| scanpy, harmonypy, scrublet, scikit-learn, anndata | - | |
| MAGMA | 1.10 | genetics methods log |
| PLINK | 2.0.0-b.1.4 and 1.9.0 | genetics methods log |
| htslib / tabix | 1.25 | genetics methods log |
| Geneformer | 0.1.0 (V2-104M weights) | `geneformer_venv_packages.txt` |
| sigcalib | 0.2.0 | https://github.com/wcs52113140123-pixel/sigcalib |

## IPF audit and final figures (scripts 44b-48, figures_170mm)

R 4.5.3 (all packages: `ipf_r_packages.csv`). Python packages: numpy 2.2.6, pandas 2.3.3, scipy 1.15.3, matplotlib 3.10.9, openpyxl 3.1.5.
