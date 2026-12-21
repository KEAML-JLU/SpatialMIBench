# SpatialMIBench

## Overview

[SpatialMIBench](https://doi.org/10.64898/2026.12.10.772854) benchmarks 15 spatial multi-omics integration methods across 39 tissue sections from 23 datasets. The study assesses integration quality, gains over individual modalities, robustness, scalability and usability.

Use **Spatial-OEC** to [integrate modalities and cluster spots](#quick-start-and-demo), or **spatialmibench** to [evaluate clusters from any method](#evaluate-predictions).

## Repository structure

| Path | Contents |
| --- | --- |
| [Spatial-OEC/](Spatial-OEC/README.md) | Integration model, command-line interface and [end-to-end tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) |
| [spatialmibench/](spatialmibench/) | Python implementation of the 11 clustering metrics |
| [Tutorial/tutorial.ipynb](Tutorial/tutorial.ipynb) | Evaluation of saved predictions, independent of model fitting |
| [Data/](Data/README.md) | P22 mouse brain RNA and ATAC measurements and example predictions |
| [tests/](tests/) and [Spatial-OEC/tests/](Spatial-OEC/tests/) | Evaluation and model tests |

## System requirements

Both packages require **Python 3.10+** and pip. The demo runs on CPU and includes 66 MiB of data. See the [evaluation](pyproject.toml) and [model](Spatial-OEC/pyproject.toml) dependencies for version constraints.

Tested on Debian 12 with Python 3.10, NumPy 1.26.4, pandas 2.1.4, SciPy 1.11.4, scikit-learn 1.7.2, AnnData 0.11.4, Scanpy 1.11.2 and Squidpy 1.6.5.

## Installation

Run the following commands on Linux or macOS. For a ZIP download, start with `python -m venv .venv` in the extracted directory.

```bash
git clone https://github.com/KEAML-JLU/SpatialMIBench.git
cd SpatialMIBench
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install . './Spatial-OEC[tutorial]'
```

For the [evaluation notebook](Tutorial/tutorial.ipynb) alone, run `python -m pip install '.[notebook]'`. For label comparisons, run `python -m pip install .`.

<details>
<summary>Install from wheels</summary>

Run these commands from the directory containing both wheels. Adjust the filenames to match your versions.

```bash
python -m pip install ./spatialmibench-0.3.3-py3-none-any.whl './spatial_oec-0.2.5-py3-none-any.whl[tutorial]'
python - <<'PYTHON'
from importlib.metadata import files
from shutil import copytree

guide = next(p for p in files("spatialmibench") if p.match("share/spatialmibench/README.md"))
copytree(guide.locate().parent, "spatialmibench-tutorials")
PYTHON
cd spatialmibench-tutorials
```

</details>

<details>
<summary>Run the tests from source</summary>

```bash
python -m pip install '.[test,markers]' ./Spatial-OEC
python -m pytest
```

</details>

## Quick start and demo

The [Spatial-OEC tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) integrates RNA and ATAC measurements from 9,193 spots in a P22 mouse brain section. Launch it from the repository root and select **Run All**.

```bash
python -m jupyterlab 'Spatial-OEC/Tutorial for Spatial-OEC.ipynb'
```

1. Align spots by barcode and select 32 RNA principal components and 32 ATAC latent semantic indexing (LSI) components.
2. Combine each spot’s features with its neighbors’ mean features to form a 128-dimensional embedding.
3. Fit k-means with nine clusters and seed 0, then visualize the clusters in the embedding and on the tissue.
4. Evaluate the fitted labels with all 11 metrics and export the results.

## Expected outputs

The demo displays two plots and a score table. One run took about six minutes on two CPU threads and used 1.7 GiB of peak kernel memory. Both notebooks write to `results/p22_mouse_brain_atac/`.

| Notebook | Output | Contents |
| --- | --- | --- |
| Spatial-OEC | `spatial_oec.csv.gz` | 9,193 barcodes, nine predicted clusters and 128 embedding dimensions |
| Spatial-OEC | `model_scores.csv` | Scores for the new fit |
| [Evaluation](Tutorial/tutorial.ipynb) | `evaluation_scores.csv` | Scores for `Data/spatial_oec.csv.gz` by default |

All 11 metrics should report `status=ok`. The example below shows one fit and the bundled predictions. Scores can vary slightly between fits. Arrows indicate the preferred direction.

| Metric | New fit | Bundled | Required input beyond predictions |
| --- | ---: | ---: | --- |
| Adjusted Rand index (`ARI`) ↑ | 0.4395 | 0.4392 | Reference labels |
| Adjusted mutual information (`AMI`) ↑ | 0.5648 | 0.5649 | Reference labels |
| Normalized mutual information (`NMI`) ↑ | 0.5656 | 0.5656 | Reference labels |
| Percentage of abnormal spots (`PAS`) ↓ | 0.1272 | 0.1274 | Coordinates |
| Spatial average silhouette width (`ASW_spatial`) ↑ | 0.4927 | 0.4920 | Coordinates |
| Connectedness (`connectedness`) ↑ | 0.8168 | 0.8163 | Coordinates |
| Marker Moran’s I (`MarkerMoran`) ↑ | 0.1618 | 0.1666 | Coordinates and RNA expression |
| Marker Geary’s C (`MarkerGeary`) ↓ | 0.8365 | 0.8328 | Coordinates and RNA expression |
| Silhouette score (`Silhouette`) ↑ | 0.0587 | 0.0588 | Embedding |
| Calinski–Harabasz index (`CH`) ↑ | 218.0707 | 218.0715 | Embedding |
| Davies–Bouldin index (`DB`) ↓ | 3.6234 | 3.6218 | Embedding |

To rescore the new fit in the evaluation notebook, set `predictions_path = Path("../results/p22_mouse_brain_atac/spatial_oec.csv.gz")` and select **Run All**.

## Usage on custom datasets

### Fit Spatial-OEC

Supply one [AnnData file per modality](Spatial-OEC/README.md#input-requirements) with matching barcodes and coordinates. In the model tutorial, update the file paths, `representation_keys`, `n_clusters` and `output_dir`.

### Evaluate predictions

For a label-only comparison, use one row per spot or cell in `labels.csv`.

```python
import pandas as pd
from spatialmibench import evaluate

labels = pd.read_csv("labels.csv", dtype=str).set_index("cell_id", verify_integrity=True)
scores = evaluate(
    labels["predicted"],
    reference=labels["reference"],
    metrics=["ARI", "AMI", "NMI"],
)
print(scores[["value", "status", "n_annotated"]])
```

For all 11 metrics, update the input and output paths in the [evaluation notebook](Tutorial/tutorial.ipynb).

- **Prediction CSV** — `cell_id`, `predicted` and one numeric column per embedding dimension.
- **RNA H5AD** — barcodes in `obs_names`, reference labels in `obs["reference"]`, coordinates in `obsm["spatial"]` and full filtered counts in `X`. For log-normalized data, set `expression_state="log1p_normalized"`.

All inputs must contain the same unique IDs. For multiple tissue sections, pass section IDs as `groups` to restrict spatial neighbors to each section. Check `status` and `detail` for missing inputs or undefined scores.

## Data availability

The [P22 mouse brain data](Data/README.md) include all tutorial inputs. The [benchmark paper](https://doi.org/10.64898/2026.12.10.772854) lists the other datasets and their sources.

## Third-party methods

Export cluster labels and any embedding in the [evaluation format](#evaluate-predictions). Compare methods on the same observations using identical coordinates and reference annotations.

## Citation and contact

If you use SpatialMIBench or Spatial-OEC, please cite the following preprint.

Xiao, G. et al. Benchmarking computational methods for spatial multi-omics integration. Preprint at bioRxiv <https://doi.org/10.64898/2026.12.10.772854> (2026).

For support, [open an issue](https://github.com/KEAML-JLU/SpatialMIBench/issues) with the relevant command or cell, package versions and error message.

## License

The original code and tutorials are released under the [MIT License](LICENSE). The processed P22 data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Data](Data/README.md) for attribution.
