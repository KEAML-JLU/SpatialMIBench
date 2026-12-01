# Spatial-OEC

Spatial-OEC integrates paired spatial modalities into a joint embedding and optionally predicts clusters with k-means. It combines a spot’s modality representations with features from its spatial neighbors. The [Spatial-OEC tutorial](Tutorial%20for%20Spatial-OEC.ipynb) integrates paired RNA expression and chromatin accessibility from the P22 mouse brain section, maps its clusters and calculates all 11 benchmark scores. The inputs are bundled in [Data](../Data/README.md).

## Installation

Use Python 3.10 or later. To install the model and its command-line interface from the repository root, run

```bash
python -m pip install ./Spatial-OEC
```

To run the tutorial from the repository root, install the evaluation package alongside the model and its tutorial dependencies.

```bash
python -m pip install . './Spatial-OEC[tutorial]'
python -m jupyterlab 'Spatial-OEC/Tutorial for Spatial-OEC.ipynb'
```

If you received wheel files, install the CLI with `python -m pip install ./spatial_oec-0.2.4-py3-none-any.whl`. To run the tutorial, place both wheel files together and run the following command in that directory, substituting the filenames from your release.

```bash
python -m pip install ./spatialmibench-0.3.3-py3-none-any.whl './spatial_oec-0.2.4-py3-none-any.whl[tutorial]'
```

The installed tutorial and this guide are in `share/spatialmibench/Spatial-OEC/`. The evaluation wheel supplies the parent directory’s [guide to copying and launching the notebooks](../README.md#starting-from-wheels) and the [evaluation notebook](../evaluate_spatial_clustering.ipynb).

## Prepare paired inputs

Supply one AnnData file per modality. Spatial-OEC aligns observations to the order of the first modality by ID.

| AnnData field | What to provide |
| --- | --- |
| `obs_names` | The same set of unique spot or cell IDs in every file |
| `obsm["spatial"]` | Two physical coordinates per observation, matching across modalities after alignment. Use distinct locations within each section. The default Delaunay graph requires at least three non-collinear locations per section. |
| `obsm["X_pca"]` | A dense, low-dimensional representation for each modality |
| `obs["section_id"]` | For multiple sections, a shared section ID per spot so each graph stays within one tissue section |

Use `--representation` or `--spatial-key` to change a shared key. If modality representations have different keys, such as RNA `X_pca` and ATAC `X_lsi`, pass a `representation_keys` mapping to `run_spatial_oec` in Python. Use `--sample-key` to select a section column with a custom name.

## Run the CLI

Run this command from the repository root to fit the dataset used in the tutorial. All paths are relative to that directory. Both tutorial files expose the model input under the shared CLI key `X_pca`. In the ATAC file it is an alias of the LSI embedding used by the Python tutorial.

```bash
spatial-oec --modality RNA=Data/rna.h5ad --modality ATAC=Data/atac.h5ad \
  --representation X_pca --n-clusters 9 --out results/p22_mouse_brain_atac/cli
```

Choose the cluster count for your study, or omit `--n-clusters` to export the embedding alone. By default the model uses up to 32 components per modality and one spatial neighborhood layer. In Python, `run_spatial_oec` accepts a dictionary of modality names and AnnData objects and returns a result with `.embedding`, `.adata.obs_names` and, when requested, `.labels`. To cluster a saved embedding directly, use `spatial_oec.evaluation.cluster_embedding(embedding, n_clusters=k)`.

## Outputs and evaluation

| File in `results/p22_mouse_brain_atac/cli/` | Contents |
| --- | --- |
| `embedding_cellcharter.npy` | Final joint embedding, one row per observation in first-modality order |
| `clusters.csv` | Predicted labels with columns `cell_id` and `spatial_oec_cluster`, when clustering is requested |
| `metadata.json` | Representation keys, graph settings, embedding shape and clustering parameters |

Use a separate output directory for each result you want to keep. A successful rerun in the same directory replaces the model artifacts and clears obsolete optional outputs.

To evaluate the CLI output, build the same barcode-indexed prediction table used by the model tutorial. The rows of `clusters.csv` and the embedding are written in the same first-modality order.

```python
from pathlib import Path

import numpy as np
import pandas as pd

run = Path("results/p22_mouse_brain_atac/cli")
labels = pd.read_csv(run / "clusters.csv", dtype=str).set_index("cell_id")
embedding = pd.DataFrame(np.load(run / "embedding_cellcharter.npy"), index=labels.index)
embedding.columns = [f"dim_{i + 1}" for i in range(embedding.shape[1])]
predictions = embedding.assign(predicted=labels["spatial_oec_cluster"])
predictions.to_csv(run / "spatial_oec.csv.gz", index_label="cell_id")
```

In the [evaluation notebook](../evaluate_spatial_clustering.ipynb), set `predictions_path = Path("results/p22_mouse_brain_atac/cli/spatial_oec.csv.gz")` and run all cells. The notebook reads the matching RNA counts, coordinates and reference labels from the bundled RNA file.
