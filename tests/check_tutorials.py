"""Run the CPU tutorials from the installed wheels in a clean directory."""
import csv
import math
from importlib.metadata import files
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory

import nbformat
from nbclient import NotebookClient
from spatialmibench import RAW_METRICS


def check_tutorials(root):
    guide = next(p for p in files("spatialmibench") if p.match("share/spatialmibench/README.md"))
    copytree(guide.locate().parent, root)
    notebooks = {
        "Tutorial/tutorial.ipynb": "evaluation_scores.csv",
        "Spatial-OEC/Tutorial for Spatial-OEC.ipynb": "model_scores.csv",
        "Tutorial/spatialglue.ipynb": None,
    }
    for name, output in notebooks.items():
        path = root / name
        notebook = nbformat.read(path, as_version=4)
        nbformat.validate(notebook)
        for cell in notebook.cells:
            if cell.cell_type == "code":
                compile(cell.source, name, "exec")
        if output is None:  # SpatialGlue training requires CUDA.
            continue
        print(f"Running {name}", flush=True)
        NotebookClient(notebook, timeout=600, kernel_name="python3").execute(cwd=str(path.parent))
        with (root / "results" / "p22_mouse_brain_atac" / output).open() as stream:
            reader = csv.DictReader(stream)
            assert reader.fieldnames == ["metric", "value", "direction", "status"]
            rows = list(reader)
        assert tuple(row["metric"] for row in rows) == RAW_METRICS
        assert all(row["status"] == "ok" and math.isfinite(float(row["value"])) for row in rows)


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        check_tutorials(Path(directory) / "demo")
