# P22 mouse brain spatial ATAC–RNA

This postnatal day 22 mouse brain section was profiled for gene expression and chromatin accessibility at the same spatial locations. The files include all 9,193 spots retained after benchmark filtering. Each spot has a barcode, physical coordinates and a reference domain assigned by manual alignment to the P56 Allen Mouse Brain Atlas. [Original study](https://doi.org/10.1038/s41586-023-05795-1) · [GEO study GSE205055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205055)

| File | Contents |
| --- | --- |
| `rna.h5ad` | Counts for all 8,727 filtered genes in `X`, 50 principal components in `obsm["X_pca"]`, and the atlas reference in `obs["reference"]` |
| `atac.h5ad` | Accessibility counts for the 50,000 selected peaks in `X` and 50 latent semantic indexing (LSI) dimensions in `obsm["X_lsi"]`. The same embedding is also available as `X_pca` for the CLI. |
| `spatial_oec.csv.gz` | One row per barcode with a fitted cluster in `predicted` and 128 embedding dimensions from the [model tutorial](../Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) |

Both H5AD files use the original spot barcodes as `obs_names` and store two-dimensional coordinates in `obsm["spatial"]`. RNA PCA was computed on 3,000 highly variable genes. The [evaluation notebook](../evaluate_spatial_clustering.ipynb) uses the full filtered RNA matrix for marker scoring and the saved model output for predictions and embedding.

The University of Texas Southwestern Medical Center released the COSMOS processed dataset under CC BY 4.0. The bundled H5AD files retain all nine `LayerName` categories, including `1_others`, with benchmark-filtered counts and the corresponding RNA PCA and ATAC LSI representations. [COSMOS processed data](https://doi.org/10.5281/zenodo.13932144) · [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/)
