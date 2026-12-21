# SpatialMIBench

## Overview

SpatialMIBench provides a [benchmark evaluation workflow](Tutorial/tutorial.ipynb) for comparing clustering results across spatial multi-omics integration methods.

To address the computational challenges of integrating large-scale spatial multi-omics data, we developed Spatial Omics-wise Embedding Concatenation ([Spatial-OEC](Spatial-OEC/README.md)), a lightweight and highly reproducible method for constructing spatially aware integrated representations.

## System requirements

The benchmark evaluation workflow runs on **Python 3.10+** with NumPy, pandas, SciPy, scikit-learn ≥ 1.3, AnnData and Scanpy. The notebooks use JupyterLab and ipykernel.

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
python -m pip install ./spatialmibench-0.4.0-py3-none-any.whl './spatial_oec-0.2.6-py3-none-any.whl[tutorial]'
python - <<'PYTHON'
from importlib.metadata import files
from shutil import copytree

guide = next(p for p in files("spatialmibench") if p.match("share/spatialmibench/README.md"))
copytree(guide.locate().parent, "spatialmibench-tutorials")
PYTHON
cd spatialmibench-tutorials
```

</details>

## Quick start and demo

From the repository root, launch JupyterLab.

```bash
python -m jupyterlab
```

[Spatial-OEC tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) · [Benchmark evaluation tutorial](Tutorial/tutorial.ipynb)

## Expected outputs

Both tutorials save results in `results/p22_mouse_brain_atac/`.

- `spatial_oec.csv.gz` — Spatial-OEC cluster labels and joint embedding.
- `model_scores.csv` — Scores for the newly fitted clusters.
- `evaluation_scores.csv` — Scores for the predictions loaded by the evaluation notebook.

Each score CSV contains `metric`, `value`, `direction` and `status`. The notebooks display four decimal places and export full precision. In Python, `scores.attrs` holds sample counts and diagnostics. Pass `detailed=True` to restore the original column layout.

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
print(scores)
```

For all 11 metrics, update the input and output paths in the [evaluation notebook](Tutorial/tutorial.ipynb).

- **Prediction CSV** — `cell_id`, `predicted` and one numeric column per embedding dimension.
- **RNA H5AD** — barcodes in `obs_names`, reference labels in `obs["reference"]`, coordinates in `obsm["spatial"]` and full filtered counts in `X`. For log-normalized data, set `expression_state="log1p_normalized"`.

All inputs must contain the same unique IDs. For multiple tissue sections, pass section IDs as `groups` to restrict spatial neighbors to each section. Use `scores.attrs["details"]` for explanations of missing scores.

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
