"""
comet_utils.py - shared helpers for the MAPS-T1D COMET pipeline.

Imported by the numbered notebooks (01_setup.ipynb, 02_background_model.ipynb, ...).
Keep this file in the same folder as the notebooks: ~/T1D_Spatial/code/
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

# --------------------------------------------------------------------------- paths
ROOT = Path(os.environ.get("T1D_ROOT", str(Path.home() / "T1D_Spatial")))
RAW_DIR = ROOT / "Comet" / "Raw_files"
META_DIR = ROOT / "metadata"
CONFIG_DIR = ROOT / "config"
RESULTS_DIR = ROOT / "results"
PROCESSED_DIR = ROOT / "processed"

PIXEL_SIZE_UM = 0.28  # checked for every slide in 01_setup


def step_dir(step: str, sub: str | None = None) -> Path:
    """results/<step>[/<sub>], created if missing."""
    p = RESULTS_DIR / step if sub is None else RESULTS_DIR / step / sub
    p.mkdir(parents=True, exist_ok=True)
    return p


def load_channels() -> pd.DataFrame:
    """Channel table written by 01_setup (one row per TIFF channel)."""
    return pd.read_csv(CONFIG_DIR / "channels.csv")


def load_slides(only_ok: bool = True) -> pd.DataFrame:
    """Slide table written by 01_setup (sample sheet + TIFF path + header checks)."""
    df = pd.read_csv(CONFIG_DIR / "slides.csv", dtype={"donor_id": str})
    return df[df["header_ok"]].reset_index(drop=True) if only_ok else df


# --------------------------------------------------------------------------- OME metadata
def _attrs(tag: str) -> dict:
    return dict(re.findall(r'(\w+)="([^"]*)"', tag))


def ome_channel_names(xml: str) -> list[str]:
    """Channel names in OME order."""
    return [_attrs(t).get("Name", "") for t in re.findall(r"<Channel\s[^>]*>", xml)]


def ome_pixel_size(xml: str) -> float:
    m = re.search(r'PhysicalSizeX="([0-9.eE+-]+)"', xml)
    return float(m.group(1)) if m else float("nan")


def ome_exposures(xml: str) -> dict:
    """{channel index: exposure time} from <Plane> elements (empty if absent)."""
    out = {}
    for tag in re.findall(r"<Plane\s[^>]*>", xml):
        a = _attrs(tag)
        if "TheC" in a and "ExposureTime" in a:
            out[int(a["TheC"])] = float(a["ExposureTime"])
    return out


def ome_channel_priv(xml: str) -> pd.DataFrame:
    """COMET instrument annotation per channel (LED current, gain, filter); empty if absent."""
    rows = [_attrs(t) for t in re.findall(r"<ChannelPriv\s[^>]*>", xml)]
    df = pd.DataFrame(rows)
    if df.empty or "ChannelID" not in df:
        return pd.DataFrame()
    df["index"] = df["ChannelID"].str.split(":").str[-1].astype(int)
    for c in ("LedCurrent", "SensorGain"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df.sort_values("index").reset_index(drop=True)


# --------------------------------------------------------------------------- slide access
class Slide:
    """Lazy, windowed access to one COMET OME-TIFF pyramid.

    with Slide(path) as sl:
        dapi_lowres = sl.read("DAPI", level=4)                 # whole channel at level 4
        crop = sl.read("Insulin", 0, (y0, x0, h, w))            # window at full resolution
    """

    def __init__(self, path, channels: pd.DataFrame | None = None):
        self.path = Path(path)
        ch = channels if channels is not None else load_channels()
        self._idx = {n: int(i) for n, i in zip(ch["name"], ch["index"])}

    def __enter__(self):
        import tifffile
        import zarr

        self._tif = tifffile.TiffFile(self.path)
        self._pyr = zarr.open(self._tif.series[0].aszarr(), mode="r")
        self.n_levels = len(self._tif.series[0].levels)
        return self

    def __exit__(self, *exc):
        self._tif.close()

    def level(self, k: int):
        return self._pyr[str(k)]

    def shape(self, k: int = 0) -> tuple:
        """(C, Y, X) at pyramid level k."""
        return tuple(self.level(k).shape)

    def factor(self, k: int) -> float:
        """Full-resolution pixels per pixel at level k."""
        return self.shape(0)[1] / self.shape(k)[1]

    def idx(self, ch) -> int:
        return int(ch) if isinstance(ch, (int, np.integer)) else self._idx[ch]

    def read(self, ch, level: int = 0, window=None) -> np.ndarray:
        """Whole channel at `level`, or window=(y0, x0, h, w) in that level's pixels."""
        arr = self.level(level)
        c = self.idx(ch)
        if window is None:
            return np.asarray(arr[c])
        y0, x0, h, w = (int(v) for v in window)
        return np.asarray(arr[c, y0:y0 + h, x0:x0 + w])


# --------------------------------------------------------------------------- image helpers
def norm01(x, p=(1, 99.7)) -> np.ndarray:
    """Percentile contrast stretch to [0, 1] for display (zeros ignored)."""
    x = np.asarray(x, dtype=np.float32)
    v = x[x > 0]
    if v.size == 0:
        return np.zeros_like(x)
    lo, hi = np.percentile(v, p)
    return np.clip((x - lo) / (hi - lo + 1e-9), 0, 1)


def resize_mask(mask: np.ndarray, shape: tuple) -> np.ndarray:
    """Nearest-neighbour resize of a boolean mask to (H, W)."""
    H, W = shape
    rows = np.minimum((np.arange(H) * mask.shape[0] / H).astype(int), mask.shape[0] - 1)
    cols = np.minimum((np.arange(W) * mask.shape[1] / W).astype(int), mask.shape[1] - 1)
    return mask[rows][:, cols]


def tissue_mask(slide: Slide, level: int = 4, min_area_px: int = 200) -> np.ndarray:
    """DAPI-positive tissue inside the imaged area, at pyramid level `level`."""
    from skimage.filters import threshold_otsu

    dapi = slide.read("DAPI", level=level).astype(np.float32)
    imaged = slide.read("AF_Cy5", level=level) > 0          # unscanned FOVs are 0
    sm = ndi.gaussian_filter(np.log1p(dapi), 2)
    thr = threshold_otsu(sm[imaged]) if imaged.sum() > 100 else threshold_otsu(sm)
    m = (sm > thr) & imaged
    m = ndi.binary_closing(m, structure=np.ones((5, 5)))
    lab, n = ndi.label(m)
    if n:
        sizes = np.bincount(lab.ravel())
        keep = sizes >= min_area_px
        keep[0] = False
        m = keep[lab]
    return m & imaged


def tissue_windows(mask: np.ndarray, factor: float, shape0: tuple, size: int, n: int,
                   seed: int = 0, min_frac: float = 0.8) -> list:
    """Up to n non-overlapping full-resolution windows (y0, x0, size, size) lying in tissue.

    mask: tissue mask at a low-resolution level; factor: full-res px per mask px.
    """
    k = max(1, int(round(size / factor)))
    frac = ndi.uniform_filter(mask.astype(np.float32), size=k, mode="constant")
    H, W = mask.shape
    ys, xs = np.nonzero(frac >= min_frac)
    inside = (ys >= k // 2) & (xs >= k // 2) & (ys < H - k // 2) & (xs < W - k // 2)
    ys, xs = ys[inside], xs[inside]
    rng = np.random.default_rng(seed)
    chosen = []
    for i in rng.permutation(len(ys)):
        y, x = ys[i], xs[i]
        if all(abs(y - cy) > k or abs(x - cx) > k for cy, cx in chosen):
            chosen.append((y, x))
            if len(chosen) == n:
                break
    H0, W0 = shape0
    out = []
    for y, x in chosen:
        y0 = int(np.clip(y * factor - size // 2, 0, H0 - size))
        x0 = int(np.clip(x * factor - size // 2, 0, W0 - size))
        out.append((y0, x0, size, size))
    return out


def brightest_window(slide: Slide, channel, size: int, level: int = 3, sigma: float = 6) -> tuple:
    """Full-resolution window (y0, x0, size, size) centred on the strongest smoothed signal
    of `channel` (e.g. Synaptophysin -> an islet), kept away from the image border."""
    img = slide.read(channel, level=level).astype(np.float32)
    s = ndi.gaussian_filter(norm01(img), sigma)
    f = slide.factor(level)
    k = int(np.ceil(size / f / 2)) + 2
    s[:k], s[-k:], s[:, :k], s[:, -k:] = 0, 0, 0, 0
    y, x = np.unravel_index(np.argmax(s), s.shape)
    H0, W0 = slide.shape(0)[1:]
    y0 = int(np.clip(y * f - size // 2, 0, H0 - size))
    x0 = int(np.clip(x * f - size // 2, 0, W0 - size))
    return (y0, x0, size, size)


# --------------------------------------------------------------------------- background model
def fit_background_floor(marker, af, q: float = 10, n_bins: int = 40, af_pct=(2, 98),
                         min_per_bin: int = 200, alpha_max: float | None = None) -> dict:
    """Fit  marker ~ alpha * AF + beta  on the background floor.

    Pixels are binned by AF intensity; in each bin the q-th percentile of the marker is taken
    as the signal-free level (most pixels are marker-negative), and a robust Theil-Sen line is
    fitted through these floor points. alpha is bounded to [0, alpha_max].
    """
    from scipy.stats import theilslopes

    m = np.asarray(marker, dtype=np.float64)
    a = np.asarray(af, dtype=np.float64)
    lo, hi = np.percentile(a, af_pct)
    sel = (a >= lo) & (a <= hi)
    a, m = a[sel], m[sel]
    edges = np.unique(np.quantile(a, np.linspace(0, 1, n_bins + 1)))
    which = np.digitize(a, edges[1:-1])
    xb, yb = [], []
    for b in range(len(edges) - 1):
        ii = which == b
        if ii.sum() >= min_per_bin:
            xb.append(np.median(a[ii]))
            yb.append(np.percentile(m[ii], q))
    xb, yb = np.asarray(xb), np.asarray(yb)
    if len(xb) < 5:
        return dict(alpha=np.nan, beta=np.nan, n_bins=len(xb), clipped=False, xb=xb, yb=yb)
    slope, intercept = theilslopes(yb, xb)[:2]
    clipped = False
    if slope < 0:
        slope, clipped = 0.0, True
    if alpha_max is not None and np.isfinite(alpha_max) and slope > alpha_max:
        slope, clipped = float(alpha_max), True
    if clipped:
        intercept = float(np.median(yb - slope * xb))
    return dict(alpha=float(slope), beta=float(intercept), n_bins=len(xb), clipped=clipped, xb=xb, yb=yb)


MIN_SHIFT_APPLY_PX = 0.25  # AF/marker offsets smaller than this (full-res px) are ignored


def subtract_background(marker, af, alpha: float, beta: float, shift=(0.0, 0.0)) -> np.ndarray:
    """marker - (alpha * AF + beta), with AF shifted by (dy, dx) full-res px first; clipped at 0 (float32)."""
    a = np.asarray(af, dtype=np.float32)
    shift = tuple(np.nan_to_num(np.asarray(shift, dtype=float)))
    if max(abs(shift[0]), abs(shift[1])) >= MIN_SHIFT_APPLY_PX:
        a = ndi.shift(a, shift, order=1, mode="nearest")
    out = np.asarray(marker, dtype=np.float32) - (alpha * a + beta)
    return np.clip(out, 0, None)


def estimate_shift(af_crop, marker_crop, upsample: int = 10):
    """Sub-pixel (dy, dx) to apply to the AF image (scipy.ndimage.shift convention) so it lines up
    with the marker image, and the correlation of the two after alignment (higher = more reliable).

    Phase correlation on Hann-windowed, mean-centred crops. No smoothing: smoothing before phase
    normalisation destroys the high-frequency texture the method relies on.
    """
    from skimage.registration import phase_cross_correlation

    r = np.asarray(marker_crop, dtype=np.float64)
    m = np.asarray(af_crop, dtype=np.float64)
    r = r - r.mean()
    m = m - m.mean()
    w = np.outer(np.hanning(r.shape[0]), np.hanning(r.shape[1]))
    shift = phase_cross_correlation(r * w, m * w, upsample_factor=upsample, normalization="phase")[0]
    shift = np.asarray(shift, dtype=float)
    m_al = ndi.shift(m, shift, order=1, mode="nearest") if np.abs(shift).max() >= MIN_SHIFT_APPLY_PX else m
    b = 8  # ignore the border affected by the shift
    rr = np.corrcoef(r[b:-b, b:-b].ravel(), m_al[b:-b, b:-b].ravel())[0, 1]
    return shift, float(rr)


def sample_shifted(img: np.ndarray, ys: np.ndarray, xs: np.ndarray, shift_level: tuple) -> np.ndarray:
    """Values of `img` at (ys, xs) after shifting the image by shift_level=(dy, dx) (same convention
    as scipy.ndimage.shift), using bilinear interpolation. Used to align AF to a marker at low res."""
    dy, dx = shift_level
    if max(abs(dy), abs(dx)) < 1e-3:
        return img[ys, xs].astype(np.float32)
    coords = np.vstack([ys - dy, xs - dx])
    return ndi.map_coordinates(img, coords, order=1, mode="nearest").astype(np.float32)


def residual_af_slope(corrected, af, n_bins: int = 20, af_pct=(2, 98)) -> float:
    """How much AF is left after subtraction: Theil-Sen slope of the median corrected marker
    across AF bins. ~0 = AF removed; +0.1 = 10 % of the AF intensity remains; < 0 = over-subtracted."""
    from scipy.stats import theilslopes

    c = np.asarray(corrected, dtype=np.float64)
    a = np.asarray(af, dtype=np.float64)
    lo, hi = np.percentile(a, af_pct)
    sel = (a >= lo) & (a <= hi)
    a, c = a[sel], c[sel]
    edges = np.unique(np.quantile(a, np.linspace(0, 1, n_bins + 1)))
    which = np.digitize(a, edges[1:-1])
    xb = np.array([np.median(a[which == b]) for b in range(len(edges) - 1) if (which == b).sum() > 50])
    yb = np.array([np.median(c[which == b]) for b in range(len(edges) - 1) if (which == b).sum() > 50])
    return float(theilslopes(yb, xb)[0]) if len(xb) >= 5 else float("nan")
