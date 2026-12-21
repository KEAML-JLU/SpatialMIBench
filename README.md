# SpatialMIBench

## Overview

[SpatialMIBench](https://doi.org/10.64898/2026.12.10.772854) compares 15 integration methods across 39 tissue sections from 23 paired spatial multi-omics datasets. The study examines clustering quality, the benefit of combining modalities, robustness to data quality, scalability and usability.

This repository provides **Spatial-OEC** for integrating paired measurements and **SpatialMIBench** for evaluating spatial clusters. The two packages share observation IDs, so you can [fit and score Spatial-OEC](#quick-start-and-demo) or [evaluate predictions from another method](#usage-on-custom-datasets).

## Repository structure

| Path | Contents |
| --- | --- |
| [Spatial-OEC/](Spatial-OEC/README.md) | Integration model, command-line interface and [end-to-end tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) |
| [spatialmibench/](spatialmibench/) | Python implementation of the 11 clustering metrics |
| [Tutorial/tutorial.ipynb](Tutorial/tutorial.ipynb) | Evaluation of saved predictions, independent of model fitting |
| [Data/](Data/README.md) | Paired P22 mouse brain measurements and example predictions |
| [tests/](tests/) and [Spatial-OEC/tests/](Spatial-OEC/tests/) | Evaluation and model tests |

## System requirements

- Use Python 3.10 or later with pip. The demo runs on CPU and the bundled inputs occupy about 66 MiB.
- The notebooks use JupyterLab. The demo was tested on Debian 12 with Python 3.10, NumPy 1.26.4, pandas 2.1.4, SciPy 1.11.4, scikit-learn 1.7.2, AnnData 0.11.4, Scanpy 1.11.2 and Squidpy 1.6.5.
- The [evaluation](pyproject.toml) and [model](Spatial-OEC/pyproject.toml) package files declare the dependencies that pip installs.

## Installation

### From source

Run these commands in a terminal on Linux or macOS. If you downloaded the ZIP, open a terminal in the extracted repository and start at the virtual environment step.

```bash
git clone https://github.com/KEAML-JLU/SpatialMIBench.git
cd SpatialMIBench
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install . './Spatial-OEC[tutorial]'
```

For evaluation alone, run `python -m pip install '.[notebook]'`. For label comparisons in a Python script, `python -m pip install .` is sufficient.

### Starting from wheels

From the folder containing your downloaded wheel files, choose the command for the tutorials you want. Use the filenames supplied with your release.

```bash
# Evaluation notebook
python -m pip install './spatialmibench-0.3.3-py3-none-any.whl[notebook]'

# Both the Spatial-OEC tutorial and the evaluation notebook
python -m pip install ./spatialmibench-0.3.3-py3-none-any.whl './spatial_oec-0.2.5-py3-none-any.whl[tutorial]'
```

The evaluation wheel installs this guide under `share/spatialmibench/` and the notebook under `share/spatialmibench/Tutorial/`. The model wheel adds its tutorial and CLI guide under `Spatial-OEC/` in that same folder. In a writable working directory, copy the installed guides and notebooks together into a new folder, then open it in JupyterLab.

```bash
python -c "from importlib.metadata import files; from shutil import copytree; guide = next(p for p in files('spatialmibench') if p.match('share/spatialmibench/README.md')); copytree(guide.locate().parent, 'spatialmibench-tutorials')"
python -m jupyterlab spatialmibench-tutorials
```

### Check the installation

To run both test suites from the repository root, use the same environment as the demo.

```bash
python -m pip install '.[test,markers]' ./Spatial-OEC
python -m pytest
```

## Quick start and demo

**Fit Spatial-OEC and evaluate its clusters on one P22 mouse brain section.** The [model tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) starts with paired RNA and ATAC measurements from 9,193 spots. All inputs are included.

From the repository root, launch the notebook and choose **Run All** with the Python kernel from the installation above.

```bash
python -m jupyterlab 'Spatial-OEC/Tutorial for Spatial-OEC.ipynb'
```

1. Match the RNA and ATAC observations by barcode. Read the precomputed RNA principal components and ATAC latent semantic indexing (LSI) components.
2. Run `run_spatial_oec` with 32 components per modality. Combine the 64 features of each spot with its neighbors' mean features on a Delaunay graph to obtain a 128-dimensional embedding.
3. Fit k-means with seed 0 and nine clusters, matching the number of anatomical reference categories. Inspect the predicted clusters in a two-dimensional projection and on the tissue map.
4. Pass the newly fitted labels, full embedding, coordinates, RNA counts and reference annotations to `evaluate`. The reference labels enter at scoring time. The last cell saves the predictions and scores.

## Expected outputs

The demo displays two plots and an 11-row score table. A run with two CPU threads took about six minutes, including kernel startup, and used about 1.7 GiB of peak kernel memory. Look in `results/p22_mouse_brain_atac/` for the following files.

| File | Created by | What to check |
| --- | --- | --- |
| `spatial_oec.csv.gz` | Model tutorial | 9,193 unique barcodes, a `predicted` column with nine clusters and 128 embedding columns |
| `model_scores.csv` | Model tutorial | One row per metric for the newly fitted partition |
| `evaluation_scores.csv` | [Evaluation notebook](Tutorial/tutorial.ipynb) | Scores for the saved partition in `Data/spatial_oec.csv.gz` by default |

For the bundled section, all 11 rows should have `status=ok`. The first column of scores shows one run of the model tutorial. The second uses the predictions shipped with the repository. Small differences between fits can occur even with the same seed. Scores are rounded to four decimal places.

| Metric | Spatial-OEC fit | Bundled predictions |
| --- | ---: | ---: |
| ARI | 0.4395 | 0.4392 |
| AMI | 0.5648 | 0.5649 |
| NMI | 0.5656 | 0.5656 |
| PAS | 0.1272 | 0.1274 |
| ASW_spatial | 0.4927 | 0.4920 |
| connectedness | 0.8168 | 0.8163 |
| MarkerMoran | 0.1618 | 0.1666 |
| MarkerGeary | 0.8365 | 0.8328 |
| Silhouette | 0.0587 | 0.0588 |
| CH | 218.0707 | 218.0715 |
| DB | 3.6234 | 3.6218 |

To score the new predictions again, open the evaluation notebook, set `predictions_path = Path("../results/p22_mouse_brain_atac/spatial_oec.csv.gz")` and run all cells. Compare the two score files by `metric`.

## Usage on custom datasets

### Fit Spatial-OEC

Prepare one AnnData file per modality with matching, unique `obs_names`, matching physical coordinates in `obsm["spatial"]` and dense modality representations. In the model tutorial, replace the input paths, set `representation_keys` to the keys in your files and choose `n_clusters` for your tissue. Set a new `output_dir` for each analysis. See the [input and CLI guide](Spatial-OEC/README.md#prepare-paired-inputs) for multi-section data and other options.

### Evaluate predictions

For a label-only comparison, prepare `labels.csv` with columns `cell_id`, `predicted` and `reference`. Each row represents one spot or cell. Run the following in Python.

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

For all 11 metrics, open the [evaluation notebook](Tutorial/tutorial.ipynb). Replace the prediction CSV and RNA H5AD paths and choose a new output path. The CSV must contain `cell_id`, `predicted` and one numeric column per embedding dimension. The RNA file supplies matching barcodes in `obs_names`, reference labels in `obs["reference"]`, physical coordinates in `obsm["spatial"]` and full filtered counts in `X`. Adjust the keys to match your data.

The scorer aligns inputs by ID. Every input must cover the same unique IDs. Missing reference labels exclude those observations from agreement scores. A missing prediction marks the partition as incomplete.

| Metric and output ID | Input in addition to predictions | Preferred direction |
| --- | --- | --- |
| Adjusted Rand index (`ARI`), adjusted mutual information (`AMI`), normalized mutual information (`NMI`) | Reference labels | Higher |
| Percentage of abnormal spots (`PAS`) | Physical x and y coordinates | Lower |
| Spatial average silhouette width (`ASW_spatial`), connectedness (`connectedness`) | Physical x and y coordinates | Higher |
| Marker Moran’s I (`MarkerMoran`), marker Geary’s C (`MarkerGeary`) | Physical coordinates and full filtered RNA expression | Higher for Moran’s I, lower for Geary’s C |
| Silhouette score (`Silhouette`), Calinski–Harabasz index (`CH`), Davies–Bouldin index (`DB`) | Learned embedding | Higher for Silhouette and CH, lower for DB |

- **Multiple tissue sections.** Pass section IDs as `groups` to keep spatial neighbors within sections. When comparing methods, reuse the same coordinates and sections.
- **RNA marker scores.** Set `expression_state="counts"` for normalization to 10,000 per observation followed by log1p, or `"log1p_normalized"` for an already normalized reference. Scores summarize the median across the union of the five highest-ranked genes per eligible cluster.
- **Silhouette scores.** Embedding silhouette uses the full cohort through 20,000 observations, then the median across five shared samples of 5,000. Spatial ASW uses physical coordinates within each section.

Omit `metrics` to request all 11 scores. Inspect `status` and `detail` for unavailable inputs or undefined scores before comparing methods.

## Data availability

The [demo data](Data/README.md) include the filtered RNA and ATAC matrices, modality representations, atlas-aligned annotations and a saved Spatial-OEC result. The original study is available through [GEO GSE205055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205055). The processed inputs come from the [COSMOS data release](https://doi.org/10.5281/zenodo.13932144). See the [benchmark paper](https://doi.org/10.64898/2026.12.10.772854) for the other datasets and their sources.

## Third-party methods

Run external methods such as [SpatialGlue](https://github.com/JinmiaoChenLab/SpatialGlue), [SpaMV](https://github.com/ericcombiolab/SpaMV) or [COSMOS](https://github.com/Lin-Xu-lab/COSMOS) in their own environments using the authors' installation and training instructions. Export one cluster label per barcode and the embedding if available. Use the [same evaluation inputs](#evaluate-predictions) across methods to compare their partitions on the same spots.

## Citation and contact

If any part of the project is useful for your work, please cite:

Xiao, G. et al. Benchmarking computational methods for spatial multi-omics integration. Preprint at bioRxiv <https://doi.org/10.64898/2026.12.10.772854> (2026).

For questions and bug reports, use [GitHub Issues](https://github.com/KEAML-JLU/SpatialMIBench/issues). Include the command or notebook cell, package versions and any error message.

## License

The original code and tutorials are released under the [MIT License](LICENSE). The processed P22 data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Data](Data/README.md) for attribution.
