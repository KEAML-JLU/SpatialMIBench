# Spatial-OEC

Spatial-OEC combines modality features with spatial neighborhood information to produce a joint embedding. Optionally, it fits k-means to assign cluster labels.

## Installation

From the repository root, install the command-line interface with Python 3.10 or later.

```bash
python -m pip install ./Spatial-OEC
```

For the [P22 mouse brain tutorial](Tutorial%20for%20Spatial-OEC.ipynb), follow the [full installation guide](../README.md#installation).

## Input requirements

Supply one AnnData file per modality. Spatial-OEC aligns observations by ID and preserves the order of the first file.

| AnnData field | What to provide |
| --- | --- |
| `obs_names` | The same set of unique spot or cell IDs in every file |
| `obsm["spatial"]` | Two physical coordinates per observation, matching across modalities after alignment. Use distinct locations within each section. The default Delaunay graph requires at least three non-collinear locations per section. |
| `obsm["X_pca"]` | A dense, low-dimensional representation for each modality |
| `obs["section_id"]` | For multiple sections, a shared section ID per spot so each graph stays within one tissue section |

Set shared keys with `--representation`, `--spatial-key` and `--sample-key`. For modality-specific representations, pass `representation_keys` to `run_spatial_oec` in Python.

## Run the CLI

Run the example from the repository root. In the [ATAC file](../Data/README.md), `X_pca` is an alias for `X_lsi`.

```bash
spatial-oec --modality RNA=Data/rna.h5ad --modality ATAC=Data/atac.h5ad \
  --representation X_pca --n-clusters 9 --out results/p22_mouse_brain_atac/cli
```

The defaults use up to 32 components per modality and one neighborhood layer. Omit `--n-clusters` for the embedding alone.

In Python, `run_spatial_oec` takes a dictionary of AnnData objects keyed by modality. Read the embedding from `result.embedding`, IDs from `result.adata.obs_names` and fitted labels from `result.labels`. Without clustering, `result.labels` is `None`. To cluster a saved embedding, use `spatial_oec.evaluation.cluster_embedding(embedding, n_clusters=k)`.

## Outputs and evaluation

| File in `results/p22_mouse_brain_atac/cli/` | Contents |
| --- | --- |
| `embedding_cellcharter.npy` | Final joint embedding, one row per observation in first-modality order |
| `clusters.csv` | Predicted labels with columns `cell_id` and `spatial_oec_cluster`, when clustering is requested |
| `metadata.json` | Representation keys, graph settings, embedding shape and clustering parameters |

Use a separate output directory for each run. Reusing a Spatial-OEC directory replaces its previous outputs. When clustering is enabled, the label and embedding files share the same row order. Combine them for evaluation from the repository root.

```python
from pathlib import Path

import numpy as np
import pandas as pd

run = Path("results/p22_mouse_brain_atac/cli")
labels = pd.read_csv(run / "clusters.csv", dtype=str, keep_default_na=False).set_index("cell_id", verify_integrity=True)
embedding = pd.DataFrame(np.load(run / "embedding_cellcharter.npy"), index=labels.index)
embedding.columns = [f"dim_{i + 1}" for i in range(embedding.shape[1])]
predictions = embedding.assign(predicted=labels["spatial_oec_cluster"])
predictions.to_csv(run / "spatial_oec.csv.gz", index_label="cell_id")
```

In the [evaluation notebook](../Tutorial/tutorial.ipynb), set `predictions_path = Path("../results/p22_mouse_brain_atac/cli/spatial_oec.csv.gz")` and run all cells. The notebook reads the matching RNA counts, coordinates and reference labels from the bundled RNA file.
