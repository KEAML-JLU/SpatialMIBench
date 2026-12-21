# P22 mouse brain data

The [Spatial-OEC](../Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) and [SpatialGlue](../Tutorial/spatialglue.ipynb) tutorials use RNA and ATAC measurements from 9,193 spots in a postnatal day 22 mouse brain section. Both H5AD files store barcodes in `obs_names` and tissue coordinates in `obsm["spatial"]`.

| File | Contents |
| --- | --- |
| `rna.h5ad` | Counts for 8,727 genes in `X`, 50 principal components from 3,000 highly variable genes in `obsm["X_pca"]` and annotations in `obs["reference"]` |
| `atac.h5ad` | Counts for 50,000 peaks in `X` and 50 LSI dimensions in `obsm["X_lsi"]`, also accessible as `obsm["X_pca"]` |
| `spatial_oec.csv.gz` | Barcode (`cell_id`), cluster label (`predicted`) and 128 embedding dimensions per spot |

The [evaluation notebook](../Tutorial/tutorial.ipynb) uses all nine reference categories, including `1_others`, assigned by manual alignment to the P56 Allen Mouse Brain Atlas. Marker scoring uses all 8,727 filtered genes.

## Source and license

[Original study](https://doi.org/10.1038/s41586-023-05795-1) · [GEO GSE205055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205055)

[Processed data](https://doi.org/10.5281/zenodo.13932144), University of Texas Southwestern Medical Center, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adaptations include filtering, feature selection and dimensionality reduction.
