"""
Script 1 - Vertical accuracy of DEMs against ICESat-2 ATL06 and the resulting
GlabTop2 ice-thickness uncertainty (set up here for Stok glacier, Ladakh).

Method (after Okolie et al., 2024, with ICESat-2 in place of LiDAR):
  1. Download ICESat-2 ATL06 for BBOX (resumes, retries, skips if complete).
  2. Keep good segments (quality flag 0, h_li_sigma < 1 m), snow-free months only,
     and stable terrain: glacier outlines, ESA WorldCover 2021 snow/ice (70) and
     water (80) removed with a 30 m buffer.
  3. Reference everything to EGM2008 (H = h - N; EGM96 DEMs converted).
  4. dH = H_DEM - H_ICESat2, DEM sampled bilinearly.
  5. Horizontal co-registration (Nuth and Kaab, 2011); vertical bias kept.
  6. Outliers removed with |dH - median| <= 3 x NMAD (Hohle and Hohle, 2009).
  7. ME, SD, RMSE, MAE, MAD, NMAD, LE95, 95th percentile |dH|; ranks after
     Poudel and Cao (2013); by slope and aspect class.
  8. Vertical accuracy at 95% = 1.96 x RMSE (FGDC, 1998; ASPRS, 2015).
  9. u(sin a)/sin a = RMSE/100 (Ramsankaran et al., 2018) and
     u(h)/h = sqrt(tau^2 + f^2 + rho^2 + (u(sin a)/sin a)^2).

Outputs (OUT_DIR): vertical_accuracy.xlsx, atl06_points_dH.csv, PNG figures.
"""

import os
import re
import glob
import datetime as dt

import numpy as np
import pandas as pd
import h5py
import rasterio
from rasterio.windows import from_bounds
from pyproj import Transformer
from scipy.ndimage import map_coordinates


def _fix_proj_database():
    """Some conda environments leave pyproj without a PROJ database
    ('no database context specified'). Find a proj.db and point pyproj to it."""
    import sys
    import pyproj
    from pyproj import CRS
    try:
        CRS.from_epsg(4979)
        return
    except Exception:
        pass
    pkg = os.path.dirname(pyproj.__file__)
    cands = [os.path.join(pkg, "proj_dir", "share", "proj"),
             os.path.join(sys.prefix, "Library", "share", "proj"),
             os.path.join(sys.prefix, "share", "proj"),
             os.path.join(os.path.dirname(rasterio.__file__), "proj_data")]
    for env in ("PROJ_DATA", "PROJ_LIB", "CONDA_PREFIX"):
        v = os.environ.get(env)
        if v:
            cands += [v, os.path.join(v, "Library", "share", "proj"), os.path.join(v, "share", "proj")]
    for c in cands:
        if os.path.exists(os.path.join(c, "proj.db")):
            try:
                pyproj.datadir.set_data_dir(c)
                CRS.from_epsg(4979)
                print("PROJ database set to:", c)
                return
            except Exception:
                continue
    raise SystemExit("No working PROJ database found for pyproj. Reinstall pyproj in this "
                     "environment (conda install -c conda-forge pyproj proj --force-reinstall).")


_fix_proj_database()

# =========================== settings ===========================
DEM_DIR = r"D:\stok_glacier"                         # folder with the DEMs and outlines
WORK_DIR = r"D:\stok_glacier\accuracy_work"          # ICESat-2 files, WorldCover cache, results

DEMS = {                                                 # name: (file, native vertical datum)
    "Copernicus": (os.path.join(DEM_DIR, "cop_prj.tif"), "EGM2008"),
    "NASADEM": (os.path.join(DEM_DIR, "mosaic_nasadem.tif"), "EGM96"),
}
COMMON_DATUM = "EGM2008"
TERRAIN_FILE = os.path.join(DEM_DIR, "cop_prj.tif")   # slope/aspect classes come from this DEM
MIN_VALID_ELEV = 500.0              # m; fill values / scene borders below this are ignored

BBOX = (77.25, 33.735, 77.81, 34.10)        # (west, south, east, north) in degrees
TEMPORAL = ("2018-10-14", "2026-12-31")     # ICESat-2 mission period
ATL06_DIR = os.path.join(WORK_DIR, "ATL06")
OUT_DIR = os.path.join(WORK_DIR, "accuracy_results")

# --- masks ---------------------------------------------------------------------------
# ESA WorldCover 2021 (10 m, free, no login): class 70 snow/ice and 80 water are removed.
USE_WORLDCOVER = True
WORLDCOVER_FILE = None   # optional: a manually downloaded WorldCover tile (.tif)
WORLDCOVER_URL = ("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/"
                  "ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")
GLACIER_MASK = os.path.join(DEM_DIR, "Stok_Shapefile", "Stok_Shapefile.shp")   # or None
LAKE_MASK = None         # optional lake polygons
MASK_BUFFER_M = 30    # buffer around glaciers/lakes (m), to drop edge pixels

MONTHS = [7, 8, 9, 10]          # snow-free tracks; set to None to use all months
MAX_H_SIGMA = 1.0               # m, drop noisy ATL06 segments
NMAD_K = 3.0                    # robust outlier threshold

COREG = True
COREG_MAX_ITER = 8
COREG_TOL_M = 0.5               # stop when the extra shift is below this (m)
COREG_SLOPE_RANGE = (5, 50)     # degrees; points used to fit the shift

SLOPE_CLASSES = [
    ("Flat/gentle (<=10°)", 0, 10), ("Moderate (10-20°)", 10, 20),
    ("Steep (20-30°)", 20, 30), ("Very steep (30-40°)", 30, 40),
    ("Extremely steep (40-50°)", 40, 50), ("Excessively steep (>50°)", 50, 90.01),
]
ASPECTS = ["North", "North-east", "East", "South-east", "South", "South-west", "West", "North-west"]
BEAMS = ["gt1l", "gt1r", "gt2l", "gt2r", "gt3l", "gt3r"]
ATLAS_EPOCH = dt.datetime(2018, 1, 1)
METRICS = ["ME", "SD", "RMSE", "MAE", "MAD", "NMAD", "LE95", "P95_absdH"]


# =========================== ATL06 ===========================
MANIFEST_NAME = "_atl06_manifest.txt"


def _bad_h5(path):
    """True if an ATL06 file is incomplete (e.g. cut off by a lost connection)."""
    try:
        with h5py.File(path, "r") as h:
            return not any(f"{b}/land_ice_segments" in h for b in BEAMS)
    except Exception:
        return True


def ensure_atl06():
    """Skip the download when every ATL06 file is already here and readable;
    otherwise download only the missing or incomplete ones."""
    manifest = os.path.join(ATL06_DIR, MANIFEST_NAME)
    if os.path.exists(manifest):
        names = [n for n in open(manifest).read().split() if n]
        missing = [n for n in names if not os.path.exists(os.path.join(ATL06_DIR, n))
                   or _bad_h5(os.path.join(ATL06_DIR, n))]
        if names and not missing:
            print(f"All {len(names)} ATL06 files already downloaded and readable - skipping download")
            return
        print(f"{len(missing)} of {len(names)} ATL06 files missing or incomplete - downloading them")
    try:
        download_atl06()
    except Exception as err:
        have = glob.glob(os.path.join(ATL06_DIR, "ATL06_*.h5"))
        if not have:
            raise
        print(f"Could not check/download ATL06 ({type(err).__name__}); "
              f"continuing with the {len(have)} files already here")


def download_atl06(max_attempts=10, wait_s=60):
    """Search and download ATL06 for BBOX, resuming after interruptions."""
    import time
    import earthaccess
    os.makedirs(ATL06_DIR, exist_ok=True)
    earthaccess.login()
    res = earthaccess.search_data(short_name="ATL06", bounding_box=BBOX, temporal=TEMPORAL)

    def key(g):
        m = re.match(r"(ATL06_\d{14}_\d{8})_(\d{3})_(\d{2})", g["meta"]["native-id"])
        return (m.group(1), int(m.group(2))) if m else (g["meta"]["native-id"], 0)
    best = {}                                    # keep the newest version of each granule
    for g in res:
        b, v = key(g)
        if b not in best or v > key(best[b])[1]:
            best[b] = g
    granules = list(best.values())
    print(f"ATL06 granules for the study area: {len(granules)}")
    names = sorted(os.path.basename(str(u)) for g in granules for u in g.data_links()
                   if str(u).endswith(".h5"))
    with open(os.path.join(ATL06_DIR, MANIFEST_NAME), "w") as fh:
        fh.write("\n".join(names))

    for attempt in range(1, max_attempts + 1):
        for f in glob.glob(os.path.join(ATL06_DIR, "ATL06_*.h5")):
            if _bad_h5(f):
                print("  removing incomplete file", os.path.basename(f))
                os.remove(f)
        have = {os.path.basename(f) for f in glob.glob(os.path.join(ATL06_DIR, "ATL06_*.h5"))}
        todo = [g for g in granules
                if not any(os.path.basename(str(u)) in have for u in g.data_links())]
        print(f"Attempt {attempt}: {len(granules) - len(todo)} done, {len(todo)} to download")
        if not todo:
            return
        try:
            earthaccess.download(todo, local_path=ATL06_DIR)
        except Exception as err:
            print(f"  download interrupted ({type(err).__name__}); retrying in {wait_s} s ...")
            time.sleep(wait_s)
    raise SystemExit("Download did not complete - check the internet connection and run again "
                     "(already downloaded files are kept).")


def read_atl06():
    rows = []
    files = sorted(glob.glob(os.path.join(ATL06_DIR, "ATL06_*.h5")))
    w, s, e, n = BBOX
    for f in files:
        try:
            with h5py.File(f, "r") as h:
                for b in BEAMS:
                    p = f"{b}/land_ice_segments"
                    if p not in h:
                        continue
                    g = h[p]
                    lat, lon = g["latitude"][:], g["longitude"][:]
                    hli = g["h_li"][:].astype("f8")
                    sig = g["h_li_sigma"][:].astype("f8")
                    q = g["atl06_quality_summary"][:]
                    t = g["delta_time"][:]
                    gh = (g["dem/geoid_h"][:].astype("f8") if "dem/geoid_h" in g
                          else np.full(lat.shape, np.nan))
                    ok = ((lon >= w) & (lon <= e) & (lat >= s) & (lat <= n)
                          & (q == 0) & (hli < 1e30) & (sig < MAX_H_SIGMA))
                    if ok.any():
                        rows.append(pd.DataFrame({
                            "lon": lon[ok], "lat": lat[ok], "h_ell": hli[ok], "h_sigma": sig[ok],
                            "delta_time": t[ok], "geoid_h_atl06": gh[ok], "beam": b,
                            "granule": os.path.basename(f)}))
        except OSError as err:
            print("  skipping unreadable file", os.path.basename(f), err)
    if not rows:
        raise SystemExit("No good ATL06 points found in the box.")
    df = pd.concat(rows, ignore_index=True)
    df["date"] = [ATLAS_EPOCH + dt.timedelta(seconds=float(x)) for x in df["delta_time"]]
    return df, len(files)


# =========================== geoid ===========================
GEOID_CRS = {"EGM2008": "EPSG:4326+3855", "EGM96": "EPSG:4326+5773"}


def geoid_undulation(lon, lat, geoid, fallback=None):
    import pyproj
    pyproj.network.set_network_enabled(True)
    tr = Transformer.from_crs("EPSG:4979", GEOID_CRS[geoid], always_xy=True)
    h0 = np.full(len(lon), 1000.0)
    _, _, H = tr.transform(lon, lat, h0)
    N = h0 - np.asarray(H, dtype="f8")
    if np.all(np.isfinite(N)) and np.abs(N).max() > 0.01:
        return N
    if geoid == "EGM2008" and fallback is not None and np.isfinite(fallback).all():
        print("  PROJ EGM2008 grid unavailable - using ATL06 dem/geoid_h")
        return fallback
    raise SystemExit(f"Geoid grid for {geoid} could not be loaded (needs internet).")


# =========================== DEM handling ===========================
class DEM:
    """DEM cropped to BBOX, with slope/aspect and sub-pixel sampling."""

    def __init__(self, path):
        with rasterio.open(path) as src:
            self.crs = src.crs
            to_dem = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
            xs, ys = to_dem.transform([BBOX[0], BBOX[2], BBOX[0], BBOX[2]],
                                      [BBOX[1], BBOX[1], BBOX[3], BBOX[3]])
            pad = 20 * abs(src.res[0])
            win = from_bounds(min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad,
                              src.transform).round_offsets().round_lengths()
            win = win.intersection(rasterio.windows.Window(0, 0, src.width, src.height))
            arr = src.read(1, window=win).astype("f4")
            if src.nodata is not None:
                arr[arr == src.nodata] = np.nan
            arr[arr < MIN_VALID_ELEV] = np.nan
            self.arr = arr
            self.transform = src.window_transform(win)
            self.res = abs(src.res[0]), abs(src.res[1])
        dz_drow, dz_dcol = np.gradient(self.arr, self.res[1], self.res[0])
        dz_e, dz_n = dz_dcol, -dz_drow
        self.slope = np.degrees(np.arctan(np.hypot(dz_e, dz_n))).astype("f4")
        self.aspect = ((np.degrees(np.arctan2(-dz_e, -dz_n)) + 360) % 360).astype("f4")  # downslope, from N
        self.inv = ~self.transform

    def _rc(self, x, y):
        col, row = self.inv * (np.asarray(x), np.asarray(y))
        return row - 0.5, col - 0.5

    def z(self, x, y):
        r, c = self._rc(x, y)
        return map_coordinates(self.arr, [r, c], order=1, mode="constant", cval=np.nan)

    def terrain(self, x, y):
        r, c = self._rc(x, y)
        return (map_coordinates(self.slope, [r, c], order=0, mode="constant", cval=np.nan),
                map_coordinates(self.aspect, [r, c], order=0, mode="constant", cval=np.nan))


def nuth_kaab(dem, x, y, H_ref, dz_datum, use):
    """Iterative Nuth & Kaab (2011) horizontal co-registration.
    A DEM displaced by vector s gives dH = tan(slope) * |s| * cos(aspect - dir(s)),
    with aspect = downslope direction. The corrected DEM is sampled at (x + sx, y + sy)."""
    sx = sy = 0.0
    log = []
    for it in range(1, COREG_MAX_ITER + 1):
        z = dem.z(x + sx, y + sy) + dz_datum
        dh = z - H_ref
        slope, aspect = dem.terrain(x + sx, y + sy)
        m = (use & np.isfinite(dh) & np.isfinite(slope)
             & (slope > COREG_SLOPE_RANGE[0]) & (slope < COREG_SLOPE_RANGE[1]))
        med = np.median(dh[m]); nmad = 1.4826 * np.median(np.abs(dh[m] - med))
        m &= np.abs(dh - med) <= NMAD_K * nmad
        yv = (dh[m] - med) / np.tan(np.radians(slope[m]))   # vertical bias removed before the fit
        psi = np.radians(aspect[m])
        A = np.column_stack([np.cos(psi), np.sin(psi), np.ones_like(psi)])
        (ca, sa, c), *_ = np.linalg.lstsq(A, yv, rcond=None)
        a = np.hypot(ca, sa); b = np.arctan2(sa, ca)
        dx, dy = a * np.sin(b), a * np.cos(b)
        sx += dx; sy += dy
        log.append(dict(iteration=it, add_dx=dx, add_dy=dy, total_dx=sx, total_dy=sy,
                        shift_m=np.hypot(sx, sy), NMAD_before_step=nmad, n_fit=int(m.sum())))
        if np.hypot(dx, dy) < COREG_TOL_M:
            break
    return sx, sy, pd.DataFrame(log)


# =========================== masks ===========================
def polygon_mask(path, lon, lat, buffer_m):
    import geopandas as gpd
    import shapely
    g = gpd.read_file(path)
    utm = g.estimate_utm_crs()
    geom = g.to_crs(utm).buffer(buffer_m).union_all()
    x, y = Transformer.from_crs("EPSG:4326", utm, always_xy=True).transform(lon, lat)
    return shapely.contains_xy(geom, np.asarray(x), np.asarray(y))


def worldcover_masks(lon, lat, buffer_m):
    """Snow/ice (70) and water (80) flags from ESA WorldCover 2021, with a buffer.
    The study-area window is cached as a small .npz file (array + geotransform)."""
    from scipy.ndimage import binary_dilation
    from affine import Affine
    cache = os.path.join(WORK_DIR, "worldcover_bbox.npz")
    lc = tr = None
    if os.path.exists(cache):
        try:
            z = np.load(cache)
            lc, tr = z["lc"], Affine(*z["transform"])
        except Exception:
            lc = None
    if lc is None:
        if WORLDCOVER_FILE:
            src_path = WORLDCOVER_FILE
        else:
            tiles = set()
            for la in (BBOX[1], BBOX[3] - 1e-9):
                for lo in (BBOX[0], BBOX[2] - 1e-9):
                    la3, lo3 = int(np.floor(la / 3) * 3), int(np.floor(lo / 3) * 3)
                    tiles.add(f"{'N' if la3 >= 0 else 'S'}{abs(la3):02d}{'E' if lo3 >= 0 else 'W'}{abs(lo3):03d}")
            if len(tiles) > 1:
                raise SystemExit("Study area spans several WorldCover tiles - set WORLDCOVER_FILE.")
            src_path = WORLDCOVER_URL.format(tile=tiles.pop())
        print("Reading ESA WorldCover for the study area:", os.path.basename(src_path))
        try:
            with rasterio.open(src_path) as src:
                pad = 0.01
                win = from_bounds(BBOX[0] - pad, BBOX[1] - pad, BBOX[2] + pad, BBOX[3] + pad,
                                  src.transform).round_offsets().round_lengths()
                lc = src.read(1, window=win)
                tr = src.window_transform(win)
        except Exception as err:
            raise SystemExit(f"Could not read WorldCover ({err}). Download the tile from "
                             "https://worldcover2021.esa.int/download and set WORLDCOVER_FILE.")
        os.makedirs(WORK_DIR, exist_ok=True)
        np.savez_compressed(cache, lc=lc, transform=np.array(tr)[:6])
    px_m = abs(tr.a) * 111320 * np.cos(np.radians(np.mean(BBOX[1::2])))
    it = max(1, int(round(buffer_m / px_m)))
    snow = binary_dilation(lc == 70, iterations=it)
    water = binary_dilation(lc == 80, iterations=it)
    col, row = ~tr * (np.asarray(lon), np.asarray(lat))
    r = np.clip(np.floor(row).astype(int), 0, lc.shape[0] - 1)
    c = np.clip(np.floor(col).astype(int), 0, lc.shape[1] - 1)
    print(f"WorldCover: snow/ice {100 * (lc == 70).mean():.1f}% and water "
          f"{100 * (lc == 80).mean():.1f}% of the area (buffer {it} px)")
    return snow[r, c], water[r, c]


# =========================== statistics ===========================
def metrics(dh):
    dh = np.asarray(dh, dtype="f8")
    dh = dh[np.isfinite(dh)]
    n = dh.size
    if n < 2:
        return dict(N=n, **{k: np.nan for k in METRICS})
    sd = dh.std(ddof=1)
    mad = np.median(np.abs(dh - np.median(dh)))
    return dict(N=n, ME=dh.mean(), SD=sd, RMSE=np.sqrt(np.mean(dh ** 2)), MAE=np.mean(np.abs(dh)),
                MAD=mad, NMAD=1.4826 * mad, LE95=1.96 * sd, P95_absdH=np.percentile(np.abs(dh), 95))


def relative_rank(v):
    v = np.asarray(v, dtype="f8")
    if len(v) < 2 or np.nanmax(v) == np.nanmin(v):
        return np.ones(len(v))
    return 1 + (len(v) - 1) * (v - np.nanmin(v)) / (np.nanmax(v) - np.nanmin(v))


def ranked(dhs):
    t = pd.DataFrame({d: metrics(v) for d, v in dhs.items()}).T
    r = pd.DataFrame(index=t.index)
    for m in METRICS:
        r[m] = relative_rank((t[m].abs() if m == "ME" else t[m]).values)
    t["Total Rank"] = r.sum(axis=1)
    t["Overall Rank"] = relative_rank(t["Total Rank"].values)
    out = pd.DataFrame(index=t.index)
    out["N"] = t["N"].astype(int)
    for m in METRICS:
        out[m] = [f"{a:.2f} ({b:.2f})" for a, b in zip(t[m], r[m])]
    out["Total Rank"] = t["Total Rank"].round(2)
    out["Overall Rank"] = t["Overall Rank"].round(2)
    return t, out


def robust_keep(dh):
    med = np.nanmedian(dh)
    nmad = 1.4826 * np.nanmedian(np.abs(dh - med))
    return np.abs(dh - med) <= NMAD_K * nmad


# =========================== figures ===========================
def figures(kept, names, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import norm

    fig, axes = plt.subplots(1, len(names), figsize=(6 * len(names), 4.5), squeeze=False)
    for ax, d in zip(axes[0], names):
        v = kept[f"dH_{d}"].values
        ax.hist(v, bins=50, color="#bdbdbd", edgecolor="#555555")
        x = np.linspace(v.min(), v.max(), 300); bw = (v.max() - v.min()) / 50
        ax.plot(x, norm.pdf(x, v.mean(), v.std(ddof=1)) * len(v) * bw, color="#c53030", lw=2)
        ax.set_xlabel("ΔH (m)"); ax.set_ylabel("Frequency"); ax.set_title(f"{d} (co-registered)")
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig_histograms.png"), dpi=200); plt.close(fig)

    for col, order, fname, lab in [("slope_class", [c[0] for c in SLOPE_CLASSES], "fig_slope.png", "slope"),
                                   ("aspect_class", ASPECTS, "fig_aspect.png", "aspect")]:
        labels, vals = [], {m: [] for m in ["ME", "SD", "RMSE"]}
        for c in order:
            g = kept[kept[col] == c]
            for d in names:
                st = metrics(g[f"dH_{d}"].values)
                labels.append(f"{c} | {d}")
                for m in vals:
                    vals[m].append(st[m])
        y = np.arange(len(labels))
        fig, ax = plt.subplots(figsize=(9, 0.35 * len(labels) + 1.5))
        for i, (m, colr) in enumerate([("ME", "#f6c000"), ("SD", "#3182ce"), ("RMSE", "#38a169")]):
            ax.barh(y + (i - 1) * 0.27, vals[m], height=0.27, color=colr, label=m)
        ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8); ax.axvline(0, color="k", lw=0.6)
        ax.set_xlabel("Accuracy measure (m)"); ax.set_title(f"ME, SD and RMSE by {lab}")
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
        fig.tight_layout(); fig.savefig(os.path.join(out, fname), dpi=200); plt.close(fig)


# =========================== main ===========================
def main():
    for d, (p, _) in DEMS.items():
        if not os.path.exists(p):
            raise SystemExit(f"{d} DEM not found: {p}")
    for p in (GLACIER_MASK, LAKE_MASK):
        if p and not os.path.exists(p):
            raise SystemExit(f"Mask file not found: {p}")
    os.makedirs(OUT_DIR, exist_ok=True)
    ensure_atl06()

    df, nfiles = read_atl06()
    log = [("ATL06 good-quality segments in box", len(df))]
    print(f"ATL06: {len(df):,} good segments from {nfiles} files "
          f"({df['date'].min():%Y-%m-%d} to {df['date'].max():%Y-%m-%d})")

    if MONTHS:
        df = df[df["date"].dt.month.isin(MONTHS)].reset_index(drop=True)
        log.append((f"Snow-free months only {MONTHS}", len(df)))

    lon, lat = df["lon"].values, df["lat"].values
    stable = np.ones(len(df), bool)
    if GLACIER_MASK:
        on = polygon_mask(GLACIER_MASK, lon, lat, MASK_BUFFER_M)
        df["on_glacier"] = on; stable &= ~on
        log.append(("After removing glacier points", int(stable.sum())))
    if LAKE_MASK:
        on = polygon_mask(LAKE_MASK, lon, lat, MASK_BUFFER_M)
        df["on_lake"] = on; stable &= ~on
        log.append(("After removing lake points", int(stable.sum())))
    if USE_WORLDCOVER:
        snow, water = worldcover_masks(lon, lat, MASK_BUFFER_M)
        df["wc_snow_ice"] = snow; df["wc_water"] = water
        stable &= ~snow
        log.append(("After removing WorldCover snow/ice points", int(stable.sum())))
        stable &= ~water
        log.append(("After removing WorldCover water points", int(stable.sum())))
    if not (GLACIER_MASK or LAKE_MASK or USE_WORLDCOVER):
        print("WARNING: no glacier/lake masks set - results include unstable terrain.")
    df["stable"] = stable

    N_common = geoid_undulation(lon, lat, COMMON_DATUM, df["geoid_h_atl06"].values)
    df["H_ref"] = df["h_ell"] - N_common

    names = list(DEMS)
    coreg_rows, coreg_logs = [], []
    dems = {}
    for d, (path, datum) in DEMS.items():
        dem = DEM(path); dems[d] = dem
        x, y = Transformer.from_crs("EPSG:4326", dem.crs, always_xy=True).transform(lon, lat)
        x, y = np.asarray(x), np.asarray(y)
        dz = (geoid_undulation(lon, lat, datum) - N_common) if datum != COMMON_DATUM else 0.0
        z0 = dem.z(x, y) + dz
        df[f"dH_raw_{d}"] = z0 - df["H_ref"]
        if COREG:
            sx, sy, lg = nuth_kaab(dem, x, y, df["H_ref"].values, dz, stable)
            lg.insert(0, "DEM", d); coreg_logs.append(lg)
        else:
            sx = sy = 0.0
        z = dem.z(x + sx, y + sy) + dz
        df[f"H_{d}"] = z
        df[f"dH_{d}"] = z - df["H_ref"]
        coreg_rows.append(dict(DEM=d, shift_east_m=sx, shift_north_m=sy, shift_total_m=np.hypot(sx, sy),
                               shift_total_pixels=np.hypot(sx, sy) / dem.res[0]))
        print(f"{d}: co-registration shift E={sx:.2f} m, N={sy:.2f} m (|s| = {np.hypot(sx, sy):.2f} m)")

    tdem = DEM(TERRAIN_FILE)                     # slope/aspect for the class tables
    tx, ty = Transformer.from_crs("EPSG:4326", tdem.crs, always_xy=True).transform(lon, lat)
    df["slope"], df["aspect"] = tdem.terrain(np.asarray(tx), np.asarray(ty))
    del tdem

    valid = stable & np.isfinite(df["H_ref"]) & np.isfinite(df["slope"])
    for d in names:
        valid &= np.isfinite(df[f"dH_{d}"]) & np.isfinite(df[f"dH_raw_{d}"]) & (df[f"H_{d}"] >= 0)
    log.append(("Stable points with values in both DEMs", int(valid.sum())))

    keep = valid.copy(); keep_raw = valid.copy()
    for d in names:
        keep &= robust_keep(df[f"dH_{d}"].where(valid))
        keep_raw &= robust_keep(df[f"dH_raw_{d}"].where(valid))
    log.append((f"After {NMAD_K:g} x NMAD filter (both DEMs)", int(keep.sum())))
    df["kept"] = keep

    kept = df[keep].copy()
    kept["slope_class"] = pd.cut(kept["slope"], [c[1] for c in SLOPE_CLASSES] + [90.01],
                                 labels=[c[0] for c in SLOPE_CLASSES], include_lowest=True).astype(str)
    idx = (((kept["aspect"].values + 22.5) % 360) // 45).astype(int)
    kept["aspect_class"] = np.array(ASPECTS)[idx]

    # tables
    t_after, tab_after = ranked({d: kept[f"dH_{d}"] for d in names})
    t_before, tab_before = ranked({d: df.loc[keep_raw, f"dH_raw_{d}"] for d in names})
    t_unf = pd.DataFrame({d: metrics(df.loc[valid, f"dH_{d}"]) for d in names}).T

    def by(col, order):
        blocks = []
        for c in order:
            g = kept[kept[col] == c]
            if len(g) < 2:
                continue
            _, f = ranked({d: g[f"dH_{d}"] for d in names})
            f.insert(0, col.replace("_", " ").title(), c); blocks.append(f)
        return pd.concat(blocks)
    tab_slope = by("slope_class", [c[0] for c in SLOPE_CLASSES])
    tab_aspect = by("aspect_class", ASPECTS)

    nssda = pd.DataFrame({
        "RMSE (m)": t_after["RMSE"],
        "Vertical accuracy 95% = 1.96 x RMSE (m)": 1.96 * t_after["RMSE"],
        "LE90 = 1.6449 x RMSE (m)": 1.6449 * t_after["RMSE"],
        "95th percentile |dH| (m)": t_after["P95_absdH"],
    }).astype(float).round(2)

    # ice-thickness uncertainty (Ramsankaran et al., 2018, Eq. 4) with tau 5 %, f 12.5 %, rho 10 %
    base = 0.05 ** 2 + 0.125 ** 2 + 0.10 ** 2
    ice = pd.DataFrame({
        "RMSE (m)": t_after["RMSE"].astype(float),
        "u(sin a)/sin a (RMSE/100)": t_after["RMSE"].astype(float) / 100,
    })
    ice["u(h)/h (%)"] = 100 * np.sqrt(base + ice["u(sin a)/sin a (RMSE/100)"] ** 2)
    ice["upper bound: u(sin a)/sin a = sqrt(2) x RMSE / 50"] = np.sqrt(2) * ice["RMSE (m)"] / 50
    ice["u(h)/h upper bound (%)"] = 100 * np.sqrt(base + ice.iloc[:, 3] ** 2)
    ice = ice.round(4)

    corr = kept[[f"dH_{d}" for d in names]].corr()
    num_cols = ["N"] + METRICS
    comparison = pd.concat({
        "Before co-registration": t_before[num_cols].astype(float),
        "After co-registration": t_after[num_cols].astype(float),
        "After co-reg, no outlier filter": t_unf[num_cols].astype(float)}).round(2)

    cleaning = pd.DataFrame(log, columns=["Step", "Points"])
    shifts = pd.DataFrame(coreg_rows).round(2)

    xlsx = os.path.join(OUT_DIR, "vertical_accuracy.xlsx")
    with pd.ExcelWriter(xlsx) as xw:
        cleaning.to_excel(xw, sheet_name="Cleaning", index=False)
        shifts.to_excel(xw, sheet_name="Co-registration", index=False)
        if coreg_logs:
            pd.concat(coreg_logs).round(3).to_excel(xw, sheet_name="Co-reg iterations", index=False)
        tab_after.to_excel(xw, sheet_name="Whole area (ranked)")
        comparison.to_excel(xw, sheet_name="Before vs after")
        tab_slope.to_excel(xw, sheet_name="By slope")
        tab_aspect.to_excel(xw, sheet_name="By aspect")
        nssda.to_excel(xw, sheet_name="Vertical accuracy 95%")
        ice.to_excel(xw, sheet_name="Ice-thickness uncertainty")
        corr.round(3).to_excel(xw, sheet_name="Error correlation")
    df.drop(columns=["delta_time"]).to_csv(os.path.join(OUT_DIR, "atl06_points_dH.csv"), index=False)
    figures(kept, names, OUT_DIR)

    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print("\n=== Cleaning ==="); print(cleaning.to_string(index=False))
    print("\n=== Co-registration shifts ==="); print(shifts.to_string(index=False))
    print("\n=== Vertical error, stable terrain, co-registered (ranks in brackets) ===")
    print(tab_after.to_string())
    print("\n=== Before vs after co-registration ==="); print(comparison.to_string())
    print("\n=== By slope ==="); print(tab_slope.to_string())
    print("\n=== By aspect ==="); print(tab_aspect.to_string())
    print("\n=== Vertical accuracy at 95% ==="); print(nssda.to_string())
    print("\n=== Ice-thickness uncertainty (tau 5%, f 12.5%, rho 10%) ==="); print(ice.to_string())
    print(f"\nAll tables: {xlsx}")


if __name__ == "__main__":
    main()
