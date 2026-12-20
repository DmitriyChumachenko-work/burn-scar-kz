"""Burned area mapping from Sentinel-2 (dNBR) with a fire-hotspot cross-check."""
from .severity import nbr, dnbr, classify, SEVERITY_CLASSES, area_by_class
from .hotspots import read_firms_csv, cluster_hotspots, share_inside

__all__ = ["nbr", "dnbr", "classify", "SEVERITY_CLASSES", "area_by_class",
           "read_firms_csv", "cluster_hotspots", "share_inside"]
__version__ = "0.1.0"
