"""Integrate modality embeddings from AnnData files and optionally cluster observations."""
import argparse
import json
from pathlib import Path
from time import perf_counter

from .inputs import read_shared
from .runner import run_spatial_oec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path, default=Path("."),
                        help="Base directory for relative input and output paths (default: current directory).")
    parser.add_argument("--modality", action="append", required=True, metavar="NAME=H5AD")
    parser.add_argument("--representation", default="X_pca")
    parser.add_argument("--dimension", type=lambda x: None if x.lower() == "none" else int(x), default=32)
    parser.add_argument("--spatial-key", default="spatial")
    parser.add_argument("--sample-key", default="auto")
    parser.add_argument("--n-clusters", type=int, default=None, help="Omit for embedding-only execution")
    parser.add_argument("--n-layers", type=int, default=1)
    parser.add_argument("--spatial-weight", type=lambda x: None if x.lower() == "none" else ("auto" if x.lower() == "auto" else float(x)), default="auto",
                        help="Default auto: 0.5 for positive layers, 0 for L=0; 'none' preserves unweighted blocks")
    parser.add_argument("--post-pca-dim", type=int, default=None,
                        help="Optional post-aggregation PCA dimension; disabled by default")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--device", choices=["cpu"], default="cpu")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    output_dir = args.project_dir / args.out
    output_dir.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    try:
        modalities = {}
        for item in args.modality:
            name, path = item.split("=", 1)
            if name in modalities:
                raise ValueError(f"Duplicate modality {name}")
            modalities[name] = read_shared(args.project_dir / path, representation=args.representation, spatial_key=args.spatial_key)
        loading_sec = perf_counter() - start
        result = run_spatial_oec(modalities, n_clusters=args.n_clusters,
            representation_keys={m: args.representation for m in modalities},
            dimensions={m: args.dimension for m in modalities}, sample_key=args.sample_key,
            spatial_key=args.spatial_key, n_layers=args.n_layers,
            seed=args.seed, device=args.device, spatial_weight=args.spatial_weight,
            post_pca_dim=args.post_pca_dim)
        result.runtime["loading_sec"] = loading_sec
        result.runtime["total_with_loading_sec"] = perf_counter() - start
        result.save(output_dir)
    except Exception as exc:
        (output_dir / "failure.json").write_text(json.dumps({"status": "error", "error_type": type(exc).__name__,
            "message": str(exc), "elapsed_sec": perf_counter() - start}, indent=2), encoding="utf-8")
        raise


if __name__ == "__main__":
    main()
