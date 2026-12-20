"""NBR, dNBR and burn-severity classes (Key & Benson 2006, as used by USGS/UN-SPIDER)."""
import numpy as np

# (upper bound of dNBR, label). Values below 0.10 are treated as unburned.
SEVERITY_CLASSES = [
    (0.10, "unburned"),
    (0.27, "low"),
    (0.44, "moderate-low"),
    (0.66, "moderate-high"),
    (np.inf, "high"),
]


def nbr(nir, swir2):
    """Normalized Burn Ratio: (NIR - SWIR2) / (NIR + SWIR2). NaN where both are zero."""
    nir = np.asarray(nir, dtype="float32")
    swir2 = np.asarray(swir2, dtype="float32")
    total = nir + swir2
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (nir - swir2) / total
    out[total == 0] = np.nan
    return out


def dnbr(pre_nir, pre_swir2, post_nir, post_swir2):
    """Pre-fire NBR minus post-fire NBR. Burned vegetation gives positive values."""
    return nbr(pre_nir, pre_swir2) - nbr(post_nir, post_swir2)


def classify(d):
    """dNBR -> class index 0..4 (0 = unburned); 255 for NaN (masked)."""
    d = np.asarray(d, dtype="float32")
    bounds = [b for b, _ in SEVERITY_CLASSES[:-1]]
    cls = np.digitize(d, bounds).astype("uint8")
    cls[np.isnan(d)] = 255
    return cls


def area_by_class(cls, pixel_area_m2):
    """Hectares per severity class (masked pixels ignored)."""
    return {label: float((cls == i).sum() * pixel_area_m2 / 1e4)
            for i, (_, label) in enumerate(SEVERITY_CLASSES)}
