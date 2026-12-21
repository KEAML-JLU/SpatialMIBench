"""Joint embedding and clustering of spatial multi-omics data."""
__version__ = "0.2.6"

from .runner import SpatialOECResult, run_spatial_oec

__all__ = ["SpatialOECResult", "run_spatial_oec"]
