# SpatialMIBench

## Overview

In SpatialMIBench, we benchmarked 15 spatial multi-omics integration methods across 39 tissue sections from 23 datasets spanning 12 technologies. We assessed [integration quality](Tutorial/tutorial.ipynb), integration gain over single-modality methods, robustness, scalability and usability.

To address the computational challenges of integrating large-scale spatial multi-omics data, we developed Spatial Omics-wise Embedding Concatenation ([Spatial-OEC](Spatial-OEC/README.md)), a lightweight and highly reproducible method for constructing spatially aware integrated representations.

### Benchmarked methods

<details>
<summary>Spatial multi-omics integration methods (15)</summary>

- **spaMultiVAE**: 《[Dependency-aware deep generative models for multitasking analysis of spatial omics data](https://doi.org/10.1038/s41592-024-02257-y)》
- **SpatialGlue**: 《[Deciphering spatial domains from spatial multi-omics with SpatialGlue](https://doi.org/10.1038/s41592-024-02316-4)》
- **SSGATE**: 《[Multi-omics integration for both single-cell and spatially resolved data based on dual-path graph attention auto-encoder](https://doi.org/10.1093/bib/bbae450)》
- **COSMOS**: 《[Cooperative integration of spatially resolved multi-omics data with COSMOS](https://doi.org/10.1038/s41467-024-55204-y)》
- **MISO**: 《[Resolving tissue complexity by multimodal spatial omics modeling with MISO](https://doi.org/10.1038/s41592-024-02574-2)》
- **PRAGA**: 《[PRAGA: Prototype-aware Graph Adaptive Aggregation for Spatial Multi-modal Omics Analysis](https://doi.org/10.1609/aaai.v39i1.32010)》
- **SMOPCA**: 《[SMOPCA: spatially aware dimension reduction integrating multi-omics improves the efficiency of spatial domain detection](https://doi.org/10.1186/s13059-025-03576-9)》
- **soFusion**: 《[soFusion: facilitating tissue structure identification via spatial multi-omics data fusion](https://doi.org/10.1093/bib/bbaf513)》
- **SpaBalance**: 《[SpaBalance: Balanced Learning for Efficient Spatial Multi-Omics Decoding](https://doi.org/10.1002/advs.202512973)》
- **MultiGATE**: 《[MultiGATE: integrative analysis and regulatory inference in spatial multi-omics data via graph representation learning](https://doi.org/10.1038/s41467-025-63418-x)》
- **SpaFusion**: 《[SpaFusion: A multi-level fusion model for clustering spatial multi-omics data](https://doi.org/10.1016/j.inffus.2025.103372)》
- **SpaMICS**: 《[Identifying spatial domains from spatial multi-omics data using consistent and specific deep subspace learning](https://doi.org/10.1016/j.inffus.2025.103428)》
- **SpatialCOC**: 《[SpatialCOC: an integrative framework for spatial continuous mapping and cross-omics correction in spatial multi-omics data](https://doi.org/10.1038/s41467-026-71882-2)》
- **PRESENT**: 《[Cross-modality representation and multi-sample integration of spatially resolved omics data](https://doi.org/10.1093/bib/bbag214)》
- **SpaMV**: 《[Interpretable spatial multi-omics data integration and dimensionality reduction with SpaMV](https://doi.org/10.1038/s41467-026-74718-1)》

</details>

<details>
<summary>Single-modality reference methods (3)</summary>

- **GraphST**: 《[Spatially informed clustering, integration, and deconvolution of spatial transcriptomics with GraphST](https://doi.org/10.1038/s41467-023-36796-3)》
- **STAGATE**: 《[Deciphering spatial domains from spatially resolved transcriptomics with an adaptive graph attention auto-encoder](https://doi.org/10.1038/s41467-022-29439-6)》
- **SEDR**: 《[Unsupervised spatially embedded deep representation of spatial transcriptomics](https://doi.org/10.1186/s13073-024-01283-x)》

</details>

## System requirements

**Benchmark evaluation.** Run the evaluation workflow for all methods in the same Python 3.10+ environment with NumPy, pandas, SciPy, scikit-learn ≥ 1.3, AnnData and Scanpy. The notebooks also require JupyterLab and ipykernel.

**Method training.** Train each method in the environment recommended by its developers. Follow the official installation instructions for that method. The SpatialGlue tutorial requires an NVIDIA GPU and a CUDA-enabled build of PyTorch.

## Installation

Clone the repository or [download the ZIP](https://github.com/KEAML-JLU/SpatialMIBench/archive/refs/heads/main.zip). For a ZIP download, start with `python -m venv .venv` in the extracted directory.

```bash
git clone https://github.com/KEAML-JLU/SpatialMIBench.git
cd SpatialMIBench
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install . './Spatial-OEC[tutorial]'
```

For the [evaluation notebook](Tutorial/tutorial.ipynb) alone, run `python -m pip install '.[notebook]'`. For label comparisons, run `python -m pip install .`.

**Typical install time**

Installing both packages from source takes about 2 minutes with dependencies in place. Allow additional time for dependency downloads and installation in a new environment.

<details>
<summary>Install from wheels</summary>

Sign in to GitHub and download the **wheels** artifact from a successful [build](https://github.com/KEAML-JLU/SpatialMIBench/actions/workflows/tests.yml). Extract the archive, activate a virtual environment and run these commands in the directory containing both wheels.

```bash
python -m pip install ./*.whl 'spatial-oec[tutorial]'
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

Launch JupyterLab from the repository root or the extracted tutorial directory.

```bash
python -m jupyterlab
```

[Spatial-OEC tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) · [SpatialGlue tutorial](Tutorial/spatialglue.ipynb) · [Benchmark evaluation tutorial](Tutorial/tutorial.ipynb)

**Expected run time for demo**

With the bundled P22 mouse brain data, allow about 6 minutes for Spatial-OEC and 1–2 minutes for benchmark evaluation on a CPU. The full SpatialGlue tutorial takes about 6–7 minutes with an NVIDIA GeForce RTX 3090, including graph construction and evaluation.

## Expected outputs

The tutorials save results in `results/p22_mouse_brain_atac/`.

- `spatial_oec.csv.gz` — Spatial-OEC cluster labels and joint embedding.
- `model_scores.csv` — Scores for the Spatial-OEC clusters.
- `spatialglue.csv.gz` and `spatialglue_scores.csv` — SpatialGlue predictions, joint embedding and scores.
- `evaluation_scores.csv` — Scores for the predictions loaded by the evaluation notebook.

Each score CSV contains `metric`, `value`, `direction` and `status`. The notebooks round scores for display and export full precision. In Python, `scores.attrs` holds sample counts and diagnostics. Pass `detailed=True` to include counts and diagnostics in the table.

## Usage on custom datasets

### Fit Spatial-OEC

Supply one [AnnData file per modality](Spatial-OEC/README.md#input-requirements) with matching barcodes and coordinates. In the model tutorial, update the file paths, `representation_keys`, `n_clusters` and `output_dir`.

### Evaluate predictions

For a label-only comparison, use one row per spot or cell in `labels.csv`.

```python
import pandas as pd
from spatialmibench import evaluate

labels = pd.read_csv("labels.csv", dtype=str, keep_default_na=False).set_index("cell_id", verify_integrity=True)
scores = evaluate(
    labels["predicted"],
    reference=labels["reference"],
    metrics=["ARI", "AMI", "NMI"],
)
print(scores)
```

Leave missing reference labels blank. For all 11 metrics, update the input and output paths in the [evaluation notebook](Tutorial/tutorial.ipynb).

- **Prediction CSV** — `cell_id`, `predicted` and one numeric column per embedding dimension.
- **RNA H5AD** — barcodes in `obs_names`, reference labels in `obs["reference"]`, coordinates in `obsm["spatial"]` and full filtered counts in `X`. For log-normalized data, set `expression_state="log1p_normalized"`.

All inputs must contain the same unique IDs. For multiple tissue sections, pass section IDs as `groups` to restrict spatial neighbors to each section. Use `scores.attrs["details"]` for explanations of missing scores.

## Data availability

The [P22 mouse brain data](Data/README.md) include all tutorial inputs. The [benchmark paper](https://doi.org/10.64898/2026.12.10.772854) lists the other datasets and their sources.

## Third-party methods

Export cluster labels and embeddings from each training environment in the [evaluation format](#evaluate-predictions). Load the files in the [evaluation notebook](Tutorial/tutorial.ipynb) using the common evaluation environment. Use the same observations, coordinates and reference annotations across methods.

The [SpatialGlue tutorial](Tutorial/spatialglue.ipynb) shows how to run GPU training and benchmark evaluation in a single environment.

## Citation and contact

If you use SpatialMIBench or Spatial-OEC, please cite the following preprint. [Citation metadata](https://github.com/KEAML-JLU/SpatialMIBench/blob/main/CITATION.cff)

Xiao, G. et al. Benchmarking computational methods for spatial multi-omics integration. Preprint at bioRxiv <https://doi.org/10.64898/2026.12.10.772854> (2026).

For support, [open an issue](https://github.com/KEAML-JLU/SpatialMIBench/issues) with the relevant command or cell, package versions and error message.

## License

The original code and tutorials are released under the [MIT License](LICENSE). The processed P22 data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Data](Data/README.md) for attribution.
