# SpatialMIBench

SpatialMIBench evaluates spatial multi-omics partitions with 11 benchmark metrics. Bring one predicted cluster label per spot or cell from any method. Reference annotations, tissue coordinates, learned embeddings and RNA expression each support a different set of scores.

| I want to… | Start here |
| --- | --- |
| Evaluate a spatial partition from predictions and RNA measurements | [Evaluation notebook](Tutorial/tutorial.ipynb) |
| Integrate paired modalities and predict clusters with Spatial-OEC | [Spatial-OEC tutorial](Spatial-OEC/Tutorial%20for%20Spatial-OEC.ipynb) |
| Run Spatial-OEC from the command line | [Model installation and CLI](Spatial-OEC/README.md) |

## Quick start

Use Python 3.10 or later. From the root of the downloaded repository, install the evaluation package and launch its notebook in the same environment.

```bash
python -m pip install '.[notebook]'
jupyter lab Tutorial/tutorial.ipynb
```

Choose **Run All** to score the bundled Spatial-OEC predictions for 9,193 paired RNA and ATAC spots from a postnatal day 22 (P22) mouse brain section. All tutorial inputs are available locally in [Data](Data/README.md). The result has one row per metric, with its value, preferred direction, status and observation counts. For Python scripts, install with `python -m pip install .` or use `python -m pip install '.[markers]'` for RNA marker scoring.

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

## Evaluate your own data

The evaluation notebook reads a prediction CSV and an RNA H5AD. Use one CSV row per spot with a unique `cell_id`, a `predicted` label and numeric embedding dimensions. In the RNA file, use the same barcodes as `obs_names`, a reference label column in `obs`, x and y in `obsm["spatial"]`, and full filtered counts in `X`. Change the paths and column names in the notebook to match your files. The scorer aligns all inputs by observation ID.

For a label-only comparison in Python, pass the prediction and reference columns as indexed pandas Series to `evaluate(predicted, reference=reference, metrics=["ARI", "AMI", "NMI"])`. Missing reference annotations affect the agreement scores. A missing prediction marks the partition as incomplete.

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

## Run the tests

From the repository root, install both packages and run the evaluation and model suites together.

```bash
python -m pip install '.[test,markers]' ./Spatial-OEC
python -m pytest
```

## Citation

If any part of the project is useful for your work, please cite:

Xiao, G., Wang, C., Liu, Y., Wang, W., Liang, S., Qi, J., Huang, Y., Zhang, K., Li, J., Li, Y., Guo, J., Zheng, Y., Li, Z., Wang, Z., Yuan, Z., & Guan, R. (2026). *Benchmarking computational methods for spatial multi-omics integration*. bioRxiv. <https://doi.org/10.64898/2026.12.10.772854>

## License

The project's original code and tutorials are released under the [MIT License](LICENSE).
