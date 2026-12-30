# -*- coding: utf-8 -*-
"""Replication pipeline for Habib et al. (2027), Next Research 16, 102824.

Article DOI: 10.1016/j.nexres.2026.102824.
Run from the repository root: python Code/Run_Wind_Energy_Analysis.py
Verify the archived inputs: python Code/Run_Wind_Energy_Analysis.py --verify-only

The original analysis calculations and numerical export routines are retained.
This release checks the 5 September 2026 snapshot without modifying raw files.
BMD's original PDF is obtained separately; see README.md.
The Section 2.7 temporal-representation check is an explicitly identified addition.
Figure 1 (the geographic study-area map) needs separately supplied mapping assets.
"""
# %% [markdown]
# ## Stage A. Configuration

# %%
import sys
import json
import math
import hashlib
import warnings
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gamma as Gamma
from scipy import stats
from scipy.integrate import quad

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

warnings.filterwarnings("ignore", category=RuntimeWarning)


def find_project_root():
    """Locate the repository root containing the Code and Data folders."""
    try:
        start = Path(__file__).resolve().parent
    except NameError:
        start = Path.cwd()
    for p in [start, *start.parents]:
        if (p / "Data").is_dir() and (p / "Code").is_dir():
            return p
    raise RuntimeError("Project folder not found: run this script from inside the project's Code folder")


ROOT = find_project_root()
DIR_RAW, DIR_PROC = ROOT / "Data" / "Raw", ROOT / "Data" / "Processed"
DIR_TAB, DIR_FIG, DIR_RES = ROOT / "Tables", ROOT / "Figures", ROOT / "Results"
for _d in (DIR_RAW, DIR_PROC, DIR_TAB, DIR_FIG, DIR_RES):
    _d.mkdir(parents=True, exist_ok=True)

SEED = 20240901
YEARS = (2014, 2023)          # analysis period: ten complete calendar years
TZ = "Asia/Dhaka"             # local standard time (UTC+6, no daylight saving)
RHO_STD = 1.225               # kg m-3
R_DRY = 287.05                # J kg-1 K-1
ALPHA_REF = 1.0 / 7.0
HEIGHTS = (10, 30, 50, 80, 100, 120, 150)
HUB_HEIGHTS = (80, 100, 120)
TURBINE = dict(v_ci=3.0, v_r=11.0, v_co=25.0)
V_GRID = np.linspace(0.02, 14.0, 700)
HIST_EDGES = np.arange(0.0, 14.5, 0.5)

# Data sources (see DATA_LICENSE.md and the archived download manifest)
SOURCES = {
    "era5": dict(name="ERA5 hourly data on single levels from 1940 to present", producer="ECMWF / Copernicus Climate Change Service (C3S)",
                 doi="10.24381/cds.adbb2d47", landing="https://doi.org/10.24381/cds.adbb2d47",
                 access="Open-Meteo Historical Weather API (models=era5)", api="https://archive-api.open-meteo.com/v1/archive",
                 docs="https://open-meteo.com/en/docs/historical-weather-api", licence="Copernicus licence; Open-Meteo CC-BY 4.0"),
    "merra2": dict(name="MERRA-2 hourly single-level diagnostics via NASA POWER", producer="NASA Global Modeling and Assimilation Office; NASA Langley Research Center POWER project",
                   landing="https://power.larc.nasa.gov/", api="https://power.larc.nasa.gov/api/temporal/hourly/point",
                   docs="https://power.larc.nasa.gov/docs/services/api/temporal/hourly/", licence="NASA data: public domain, acknowledgement requested"),
    "bmd": dict(name="Normal Wind Speed (m/s) of the BMD station network", producer="Bangladesh Meteorological Department",
                landing="https://live6.bmd.gov.bd/p/Normal-Wind-Speed", file="https://live6.bmd.gov.bd/file/2016/08/17/pdf/6206.pdf",
                licence="Public government publication"),
    "geocoding": dict(name="Open-Meteo geocoding API (coordinate check of the site names)", api="https://geocoding-api.open-meteo.com/v1/search"),
}

MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
MONTH_FULL = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"]
SEASONS = {"Winter": [12, 1, 2], "Pre-monsoon": [3, 4, 5], "Monsoon": [6, 7, 8, 9], "Post-monsoon": [10, 11]}
SEASON_TXT = {"Winter": "Dec--Feb", "Pre-monsoon": "Mar--May", "Monsoon": "Jun--Sep", "Post-monsoon": "Oct--Nov"}
SEASON_TAG = {"Winter": "Win", "Pre-monsoon": "Pre", "Monsoon": "Mon", "Post-monsoon": "Post"}

# The five study sites.  Four are district headquarters; Kuakata is the coastal town (Kalapara
# upazila) of Patuakhali District that the original study used for the southern coast.  The
# coordinates are those of the towns; the reanalysis grid cells containing them are recorded in
# the download manifest.  `bmd_station` is the BMD synoptic station whose climatological normal
# is used as an observational reference (Sirajganj District has no BMD station).
SITES = {
    "Rajshahi":  dict(district="Rajshahi", division="Rajshahi", place="Rajshahi city (district headquarters)", lat=24.3746, lon=88.6004,
                      bmd_station="Rajshahi", setting="North-west; Barind tract / Padma floodplain (inland)"),
    "Rangamati": dict(district="Rangamati", division="Chattogram", place="Rangamati town (district headquarters)", lat=22.6620, lon=92.1611,
                      bmd_station="Rangamati", setting="South-east; Chittagong Hill Tracts (hilly, forested)"),
    "Sirajganj": dict(district="Sirajganj", division="Rajshahi", place="Sirajganj town (district headquarters)", lat=24.4616, lon=89.7053,
                      bmd_station=None, setting="North-centre; Jamuna floodplain (inland, open)"),
    "Sylhet":    dict(district="Sylhet", division="Sylhet", place="Sylhet city (district headquarters)", lat=24.9048, lon=91.8600,
                      bmd_station="Sylhet", setting="North-east; Surma basin at the foot of the Meghalaya plateau"),
    "Kuakata":   dict(district="Patuakhali", division="Barishal", place="Kuakata, Kalapara upazila (coastal town)", lat=21.8182, lon=90.1398,
                      bmd_station="Khepupara", setting="South coast; Bay of Bengal shoreline (coastal)"),
}
DISTRICTS = list(SITES)
BMD_NEAREST = {"Sirajganj": ["Bogra", "Tangail", "Ishurdi"]}     # nearest BMD stations for the site without one
GROUPS = {"All": DISTRICTS, "Inland": ["Rajshahi", "Sirajganj"], "Open": ["Rajshahi", "Sirajganj", "Kuakata"],
          "Calm": ["Rangamati", "Sylhet"], "NonCoast": ["Rajshahi", "Rangamati", "Sirajganj", "Sylhet"]}

COL = {"Rajshahi": "#2a78d6", "Rangamati": "#eb6834", "Sirajganj": "#1baf7a", "Sylhet": "#eda100", "Kuakata": "#e87ba4"}
MK = {"Rajshahi": "o", "Rangamati": "s", "Sirajganj": "^", "Sylhet": "D", "Kuakata": "v"}
SEASON_COL = {"Winter": "#2a78d6", "Pre-monsoon": "#eb6834", "Monsoon": "#1baf7a", "Post-monsoon": "#eda100"}
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUES = LinearSegmentedColormap.from_list("blues_ref", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"])
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9, "axes.labelsize": 8.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "lines.linewidth": 1.6, "lines.markersize": 4, "legend.frameon": False,
    "figure.dpi": 110, "savefig.dpi": 300, "pdf.fonttype": 42,
})
np.random.seed(SEED)
print("Project root :", ROOT)
print("Period       :", YEARS, "| sites:", DISTRICTS)

# %% [markdown]
# ## Functions: Weibull model, power density, pooling, extrapolation, capacity factor

# %%
def weibull_k_c(mean, sd):
    """Shape k and scale c by the standard-deviation (moment) method, Justus et al. (1978)."""
    mean, sd = np.asarray(mean, float), np.asarray(sd, float)
    k = (sd / mean) ** (-1.086)
    return k, mean / Gamma(1.0 + 1.0 / k)


def weibull_mle(x):
    """Maximum-likelihood Weibull fit (location fixed at zero) to a sample of wind speeds."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x) & (x > 0)]
    k, _, c = stats.weibull_min.fit(x, floc=0)
    return float(k), float(c)


def wpdf(v, k, c):
    v = np.asarray(v, float)
    return (k / c) * (v / c) ** (k - 1.0) * np.exp(-(v / c) ** k)


def wcdf(v, k, c):
    v = np.asarray(v, float)
    return 1.0 - np.exp(-(v / c) ** k)


def v_mp(k, c):
    return c * ((k - 1.0) / k) ** (1.0 / k) if k > 1.0 else 0.0


def v_maxe(k, c):
    return c * ((k + 2.0) / k) ** (1.0 / k)


def p_weibull(k, c, rho=RHO_STD):
    return 0.5 * rho * c ** 3 * Gamma(1.0 + 3.0 / k)


def p_rayleigh(vm, rho=RHO_STD):
    return (3.0 / math.pi) * rho * vm ** 3


def rayleigh_c(vm):
    return vm / Gamma(1.5)


def epf(k):
    return Gamma(1.0 + 3.0 / k) / Gamma(1.0 + 1.0 / k) ** 3


def p_empirical(v, rho=RHO_STD):
    """Mean power density of a sample of wind speeds (rho may be an array of the same length)."""
    return float(np.mean(0.5 * rho * np.asarray(v, float) ** 3))


def pooled(means, sds):
    """Mean and pooled SD of equally weighted sub-populations (law of total variance)."""
    means, sds = np.asarray(means, float), np.asarray(sds, float)
    return float(means.mean()), math.sqrt(float(np.mean(sds ** 2) + np.var(means, ddof=0)))


def power_law(v, h, alpha, h0=10.0):
    return v * (h / h0) ** alpha


def shear_exponent(v_hi, v_lo, h_hi, h_lo):
    return np.log(v_hi / v_lo) / np.log(h_hi / h_lo)


def air_density(t_c, p_hpa):
    """Dry-air density from temperature (C) and pressure (hPa)."""
    return p_hpa * 100.0 / (R_DRY * (t_c + 273.15))


def wind_power_class(P, height):
    """Wind power class of Elliott et al. (1986) from the power density at 10 m or 50 m."""
    edges = [100, 150, 200, 250, 300, 400] if height <= 10 else [200, 300, 400, 500, 600, 800]
    return 1 + int(sum(P >= e for e in edges))


def power_curve(v, v_ci=3.0, v_r=11.0, v_co=25.0, curve="cubic"):
    """Normalised output of the generic turbine for wind speed(s) v."""
    v = np.asarray(v, float)
    out = np.zeros_like(v)
    ramp = (v >= v_ci) & (v < v_r)
    if curve == "cubic":
        out[ramp] = (v[ramp] ** 3 - v_ci ** 3) / (v_r ** 3 - v_ci ** 3)
    elif curve == "linear":
        out[ramp] = (v[ramp] - v_ci) / (v_r - v_ci)
    else:
        raise ValueError(curve)
    out[(v >= v_r) & (v < v_co)] = 1.0
    return out


def cf_empirical(v, curve="cubic", **turb):
    return float(np.mean(power_curve(v, curve=curve, **turb)))


def cf_weibull(k, c, v_ci=3.0, v_r=11.0, v_co=25.0, curve="cubic"):
    """Capacity factor under a Weibull(k, c) distribution by numerical integration of the power
    curve; curve='powell' gives the closed form of Powell (1981), which assumes P ~ v^k."""
    if curve == "powell":
        a, b, d_ = (v_ci / c) ** k, (v_r / c) ** k, (v_co / c) ** k
        return (math.exp(-a) - math.exp(-b)) / (b - a) - math.exp(-d_)
    f_ = lambda v: (k / c) * (v / c) ** (k - 1.0) * math.exp(-(v / c) ** k)
    ramp = (lambda v: (v ** 3 - v_ci ** 3) / (v_r ** 3 - v_ci ** 3)) if curve == "cubic" else (lambda v: (v - v_ci) / (v_r - v_ci))
    return quad(lambda v: ramp(v) * f_(v), v_ci, v_r, limit=200)[0] + quad(f_, v_r, v_co, limit=200)[0]


def t_ci95(x):
    x = np.asarray(x, float)
    return float(stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / math.sqrt(len(x)))


def gof_against_sample(v, k, c):
    """R2 and RMSE of a Weibull density against the empirical histogram (0.5 m/s bins) and the
    maximum absolute difference between the empirical and fitted CDFs."""
    v = np.asarray(v, float)
    dens, edges = np.histogram(v, bins=HIST_EDGES, density=True)
    mid = 0.5 * (edges[1:] + edges[:-1])
    fit = wpdf(mid, k, c)
    r2 = 1 - np.sum((dens - fit) ** 2) / np.sum((dens - dens.mean()) ** 2)
    rmse = math.sqrt(np.mean((dens - fit) ** 2))
    xs = np.sort(v)
    ecdf = np.arange(1, len(xs) + 1) / len(xs)
    return dict(R2=float(r2), RMSE=float(rmse), D=float(np.max(np.abs(ecdf - wcdf(xs, k, c)))))


def haversine_km(lat1, lon1, lat2, lon2):
    p = math.pi / 180
    a = 0.5 - math.cos((lat2 - lat1) * p) / 2 + math.cos(lat1 * p) * math.cos(lat2 * p) * (1 - math.cos((lon2 - lon1) * p)) / 2
    return 2 * 6371.0 * math.asin(math.sqrt(a))


_k, _c = weibull_k_c(3.0, 1.0)
assert abs(_c * Gamma(1 + 1 / _k) - 3.0) < 1e-12
assert abs(p_rayleigh(3.0) - p_weibull(2.0, rayleigh_c(3.0))) < 1e-9
_v = stats.weibull_min.rvs(2.0, scale=4.0, size=200000, random_state=1)
assert abs(cf_empirical(_v) - cf_weibull(2.0, 4.0)) < 0.005, "empirical and integrated CF must agree"
print("function self-checks passed")

# %% [markdown]
# ## Stage B. Verify the exact archived inputs (no network access)

# %%
MANIFEST = DIR_RAW / "download_manifest.json"
with MANIFEST.open(encoding="utf-8") as fh:
    manifest = json.load(fh)

expected_names = (
    {f"era5_openmeteo_{st}.json" for st in SITES}
    | {f"nasa_power_merra2_hourly_{st}_{yr}.json"
       for st in SITES for yr in range(YEARS[0], YEARS[1] + 1)}
    | {f"openmeteo_geocoding_{st}.json" for st in SITES}
    | {"bmd_normal_wind_speed.pdf"}
)
if set(manifest["files"]) != expected_names:
    raise RuntimeError("Archived manifest does not contain the expected 61 raw inputs.")


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


verify_only = "--verify-only" in sys.argv[1:]
matched, errors = 0, []
for name, entry in sorted(manifest["files"].items()):
    path = DIR_RAW / name
    if not path.is_file():
        if name == "bmd_normal_wind_speed.pdf" and verify_only:
            print("BMD PDF not redistributed; obtain separately as described in README.md.")
            continue
        errors.append(f"Missing: {name}")
    elif path.stat().st_size != entry["bytes"] or sha256(path) != entry["sha256"]:
        errors.append(f"Hash or file size mismatch: {name}")
    else:
        matched += 1
print(f"Archived raw-file verification: {matched}/{len(expected_names)} matched")
if errors:
    raise RuntimeError("\n".join(errors) + "\nSee README.md for obtaining the original BMD PDF.")
if verify_only:
    raise SystemExit(0)

# %% [markdown]
# ## Stage C. Cleaning and validation
#
# The raw JSON files are parsed into tidy hourly tables.  Every series is checked for
# completeness (hours per site and per local day), duplicates, fill values, physical range and
# unit consistency before anything is computed from it.  Nothing is imputed or modified.

# %%
def merra2_cell(lat, lon):
    """Centre of the MERRA-2 grid cell (0.5 deg latitude x 0.625 deg longitude) containing a point."""
    return round(round(lat / 0.5) * 0.5, 3), round(round(lon / 0.625) * 0.625, 4)


site_meta = {}
frames_e5, frames_m2 = [], []
for st, info in SITES.items():
    js = json.load(open(DIR_RAW / f"era5_openmeteo_{st}.json", encoding="utf-8"))
    assert js["hourly_units"]["wind_speed_10m"] == "m/s" and js["hourly_units"]["surface_pressure"] == "hPa" and js["hourly_units"]["temperature_2m"] == "°C"
    h = pd.DataFrame(js["hourly"]).rename(columns={"wind_speed_10m": "v10", "wind_speed_100m": "v100", "temperature_2m": "t2m", "surface_pressure": "ps"})
    h.insert(0, "site", st)
    h["time"] = pd.to_datetime(h["time"])
    frames_e5.append(h)
    m2 = []
    for y in range(YEARS[0], YEARS[1] + 1):
        jp = json.load(open(DIR_RAW / f"nasa_power_merra2_hourly_{st}_{y}.json", encoding="utf-8"))
        par = jp["properties"]["parameter"]
        assert jp["parameters"]["WS10M"]["units"] == "m/s" and jp["parameters"]["PS"]["units"] == "kPa" and jp["header"]["time_standard"] == "LST"
        keys = sorted(par["WS10M"])
        m2.append(pd.DataFrame(dict(site=st, time=pd.to_datetime(keys, format="%Y%m%d%H"),
                                    ws10=[par["WS10M"][k] for k in keys], ws50=[par["WS50M"][k] for k in keys],
                                    t2m=[par["T2M"][k] for k in keys], ps=[par["PS"][k] * 10.0 for k in keys])))   # kPa -> hPa
        geom = jp.get("geometry", {}).get("coordinates", [None, None, None])
    m2 = pd.concat(m2, ignore_index=True).replace(-999.0 * 10.0, np.nan).replace(-999.0, np.nan)
    frames_m2.append(m2)
    gc = json.load(open(DIR_RAW / f"openmeteo_geocoding_{st}.json", encoding="utf-8")).get("results", [])
    best = next((r for r in gc if r.get("country_code") == "BD"), None)
    site_meta[st] = dict(district=info["district"], division=info["division"], place=info["place"], lat=info["lat"], lon=info["lon"],
                         era5_cell=(js["latitude"], js["longitude"]), era5_elevation_m=js.get("elevation"),
                         merra2_cell=merra2_cell(info["lat"], info["lon"]), power_point_elevation_m=geom[2] if geom else None,
                         geocoder_name=best.get("name") if best else None, geocoder_admin1=best.get("admin1") if best else None,
                         geocoder_lat=best.get("latitude") if best else None, geocoder_lon=best.get("longitude") if best else None,
                         geocoder_distance_km=round(haversine_km(info["lat"], info["lon"], best["latitude"], best["longitude"]), 1) if best else None,
                         # FIX 7: .get() so a missing manifest entry no longer raises KeyError
                         era5_retrieved=manifest["files"].get(f"era5_openmeteo_{st}.json", {}).get("retrieved", "unknown"),
                         merra2_retrieved=manifest["files"].get(f"nasa_power_merra2_hourly_{st}_{YEARS[0]}.json", {}).get("retrieved", "unknown"))
hourly = pd.concat(frames_e5, ignore_index=True)
m2h = pd.concat(frames_m2, ignore_index=True)
for df_ in (hourly, m2h):
    df_["year"], df_["month"], df_["day"] = df_.time.dt.year, df_.time.dt.month, df_.time.dt.day

N_HOURS = 24 * ((pd.Timestamp(f"{YEARS[1]}-12-31") - pd.Timestamp(f"{YEARS[0]}-01-01")).days + 1)
audit_rows = []
for prod, df_, cols in (("ERA5", hourly, ["v10", "v100", "t2m", "ps"]), ("MERRA-2", m2h, ["ws10", "ws50", "t2m", "ps"])):
    for st in DISTRICTS:
        g = df_[df_.site == st]
        vlo, vhi = (("v10", "v100") if prod == "ERA5" else ("ws10", "ws50"))
        days = g.groupby(["year", "month", "day"]).size()
        audit_rows.append(dict(product=prod, site=st, hours=len(g), hours_expected=N_HOURS, duplicates=int(g.time.duplicated().sum()),
                               missing=int(g[cols].isna().sum().sum()), days_not_24h=int((days != 24).sum()),
                               v_low_min=float(g[vlo].min()), v_low_max=float(g[vlo].max()), v_high_min=float(g[vhi].min()), v_high_max=float(g[vhi].max()),
                               calm_pct=float((g[vlo] == 0).mean() * 100), t2m_min=float(g.t2m.min()), t2m_max=float(g.t2m.max()),
                               ps_min=float(g.ps.min()), ps_max=float(g.ps.max()), start=str(g.time.min()), end=str(g.time.max()),
                               retrieved=site_meta[st]["era5_retrieved" if prod == "ERA5" else "merra2_retrieved"]))
audit = pd.DataFrame(audit_rows)
# hard checks: complete, unique, no fill values, physically plausible
assert (audit.hours == audit.hours_expected).all() and (audit.duplicates == 0).all() and (audit.missing == 0).all() and (audit.days_not_24h == 0).all()
assert audit.v_low_min.min() >= 0 and audit.v_high_max.max() < 60 and audit.ps_min.min() > 950 and audit.ps_max.max() < 1050 and audit.t2m_min.min() > -5 and audit.t2m_max.max() < 50
for st in DISTRICTS:
    assert site_meta[st]["geocoder_distance_km"] is None or site_meta[st]["geocoder_distance_km"] < 25, f"{st}: geocoded position far from the configured coordinates"
print(audit[["product", "site", "hours", "missing", "duplicates", "v_low_max", "v_high_max", "calm_pct"]].to_string(index=False))
print("\nsite check (configured coordinates versus geocoder):")
for st, m in site_meta.items():
    print(f"  {st:10s} {m['district']:11s} ERA5 cell {m['era5_cell']}  MERRA-2 cell {m['merra2_cell']}  geocoder: {m['geocoder_name']} ({m['geocoder_admin1']}), {m['geocoder_distance_km']} km")

# BMD normals: parse the PDF table (station name followed by twelve monthly values and an annual value, m/s)
import re
try:
    from pypdf import PdfReader
except ImportError as e:
    raise ImportError("pypdf is required to parse the BMD table: pip install pypdf") from e
tokens = [t.strip() for t in "\n".join(pg.extract_text() for pg in PdfReader(DIR_RAW / "bmd_normal_wind_speed.pdf").pages).split("\n") if t.strip()]
assert tokens[0].startswith("Normal Wind Speed") and "/s" in tokens[1], "unexpected BMD table header"
brows, i = [], 0
while i < len(tokens):
    nums, j = [], i + 1
    while j < len(tokens) and re.fullmatch(r"-?\d+(\.\d+)?", tokens[j]):
        nums.append(float(tokens[j])); j += 1
    if len(nums) == 13 and not re.fullmatch(r"-?\d+(\.\d+)?", tokens[i]):
        brows.append([tokens[i]] + nums); i = j
    else:
        i += 1
bmd = pd.DataFrame(brows, columns=["station"] + MONTHS + ["annual"])
assert len(bmd) >= 30 and all(s in set(bmd.station) for s in ["Rajshahi", "Rangamati", "Sylhet", "Khepupara", "Bogra", "Tangail", "Ishurdi"])
_dev = float(np.max(np.abs(bmd[MONTHS].mean(axis=1) - bmd.annual)))
assert _dev < 0.15, f"annual column inconsistent with the monthly values (max deviation {_dev:.2f} m/s): parsing misaligned?"
print(f"\nBMD normal wind speed table: {len(bmd)} stations parsed (annual column within {_dev:.2f} m/s of the mean of the months); "
      "Sirajganj and Kuakata are not BMD stations")

# %% [markdown]
# ## Stage D. Analytical data sets (`Data/Processed`)

# %%
hourly["rho"] = air_density(hourly["t2m"], hourly["ps"])
m2h["rho"] = air_density(m2h["t2m"], m2h["ps"])
for st in DISTRICTS:
    hourly[hourly.site == st].drop(columns=["year", "month", "day"]).to_csv(DIR_PROC / f"era5_hourly_{st}.csv", index=False, float_format="%.4f")
    m2h[m2h.site == st].drop(columns=["year", "month", "day"]).to_csv(DIR_PROC / f"merra2_hourly_{st}.csv", index=False, float_format="%.4f")
daily = hourly.groupby(["site", "year", "month", "day"], as_index=False).agg(v10=("v10", "mean"), v100=("v100", "mean"), n=("v10", "size"))
assert (daily.n == 24).all()
daily.to_csv(DIR_PROC / "era5_daily_means.csv", index=False, float_format="%.4f")
bmd.to_csv(DIR_PROC / "bmd_normal_wind_speed.csv", index=False)
audit.to_csv(DIR_PROC / "data_validation.csv", index=False)
with open(DIR_PROC / "site_metadata.json", "w", encoding="utf-8") as fh:
    json.dump(site_meta, fh, indent=2, default=str)


def month_rows():
    """Two descriptions of every ERA5 site-month: the monthly summary (mean and SD of the daily
    means, the form used in the regional literature) and the hourly reference (MLE fit,
    empirical power density)."""
    rows = []
    for (st, y, mo), g in hourly.groupby(["site", "year", "month"]):
        dd = daily[(daily.site == st) & (daily.year == y) & (daily.month == mo)]
        m = float(g.v10.mean()); sd_d = float(dd.v10.std(ddof=1)); sd_h = float(g.v10.std(ddof=1))
        k_s, c_s = (float(x) for x in weibull_k_c(m, sd_d)); k_sh, c_sh = (float(x) for x in weibull_k_c(m, sd_h))
        k_h, c_h = weibull_mle(g.v10.values); k_h100, c_h100 = weibull_mle(g.v100.values)
        rows.append(dict(site=st, year=int(y), month=int(mo), n_hours=len(g), n_days=len(dd), mean=m, sd_daily=sd_d, sd_hourly=sd_h, cv_daily=sd_d / m,
                         k_s=k_s, c_s=c_s, P_Ws=p_weibull(k_s, c_s), k_sh=k_sh, c_sh=c_sh, P_Wsh=p_weibull(k_sh, c_sh), k_h=k_h, c_h=c_h, P_Wh=p_weibull(k_h, c_h),
                         P_emp=p_empirical(g.v10.values), P_emp_rho=p_empirical(g.v10.values, g.rho.values), P_R=p_rayleigh(m), EPF_h=epf(k_h), EPF_s=epf(k_s),
                         v100=float(g.v100.mean()), sd100_h=float(g.v100.std(ddof=1)), k_h100=k_h100, c_h100=c_h100, P_emp100=p_empirical(g.v100.values),
                         rho=float(g.rho.mean()), t2m=float(g.t2m.mean()), ps=float(g.ps.mean()), alpha_era5=float(shear_exponent(g.v100.mean(), g.v10.mean(), 100, 10))))
    return pd.DataFrame(rows)


d = month_rows()
m2_month = m2h.groupby(["site", "year", "month"], as_index=False).agg(ws10=("ws10", "mean"), ws50=("ws50", "mean"), t2m=("t2m", "mean"), ps=("ps", "mean"), rho=("rho", "mean"))
d.to_csv(DIR_PROC / "era5_monthly_summaries_and_hourly_stats.csv", index=False, float_format="%.5f")
m2_month.to_csv(DIR_PROC / "merra2_monthly_means.csv", index=False, float_format="%.5f")
print(d.groupby("site")[["mean", "sd_daily", "sd_hourly", "k_s", "k_h", "P_emp", "v100", "alpha_era5"]].mean().round(3).to_string())

# %% [markdown]
# ## Stage E. Main analysis (ERA5): climatology, seasons, years, whole period, hub height, capacity factor, goodness of fit

# %%
def summary_stats(sub):
    m, sd = pooled(sub["mean"], sub["sd_daily"])
    k, c = (float(x) for x in weibull_k_c(m, sd))
    return dict(mean=m, sd_pooled=sd, k_s=k, c_s=c, P_single=p_weibull(k, c), P_mix=float(sub["P_Ws"].mean()),
                v_mp_s=v_mp(k, c), v_maxe_s=v_maxe(k, c), EPF_s=epf(k), sd_avg_old=float(sub["sd_daily"].mean()))


def hourly_stats(g):
    k, c = weibull_mle(g.v10.values); k100, c100 = weibull_mle(g.v100.values)
    return dict(mean_h=float(g.v10.mean()), sd_h=float(g.v10.std(ddof=1)), k_h=k, c_h=c, P_Wh=p_weibull(k, c),
                P_emp=p_empirical(g.v10.values), P_emp_rho=p_empirical(g.v10.values, g.rho.values),
                v_mp_h=v_mp(k, c), v_maxe_h=v_maxe(k, c), EPF_h=epf(k), P_R=p_rayleigh(float(g.v10.mean())),
                v100=float(g.v100.mean()), sd100_h=float(g.v100.std(ddof=1)), k_h100=k100, c_h100=c100,
                P_emp100=p_empirical(g.v100.values), P_emp100_rho=p_empirical(g.v100.values, g.rho.values), P_Wh100=p_weibull(k100, c100),
                rho=float(g.rho.mean()), alpha_era5=float(shear_exponent(g.v100.mean(), g.v10.mean(), 100, 10)),
                energy10=float(np.sum(g.v10.values ** 3)), n_hours=len(g))


clim_rows, seas_rows, ann_rows = [], [], []
for st in DISTRICTS:
    for mo in range(1, 13):
        r = dict(site=st, month=mo); r.update(summary_stats(d[(d.site == st) & (d.month == mo)])); r.update(hourly_stats(hourly[(hourly.site == st) & (hourly.month == mo)])); clim_rows.append(r)
    for sn, mos in SEASONS.items():
        r = dict(site=st, season=sn, months=SEASON_TXT[sn]); r.update(summary_stats(d[(d.site == st) & (d.month.isin(mos))])); r.update(hourly_stats(hourly[(hourly.site == st) & (hourly.month.isin(mos))])); seas_rows.append(r)
    for y in range(YEARS[0], YEARS[1] + 1):
        r = dict(site=st, year=y); r.update(summary_stats(d[(d.site == st) & (d.year == y)])); r.update(hourly_stats(hourly[(hourly.site == st) & (hourly.year == y)])); ann_rows.append(r)
clim, seas, ann_year = pd.DataFrame(clim_rows), pd.DataFrame(seas_rows), pd.DataFrame(ann_rows)
clim["E_share"] = clim.groupby("site")["energy10"].transform(lambda x: x / x.sum())
seas["E_share"] = seas.groupby("site")["energy10"].transform(lambda x: x / x.sum())

all_rows = []
for st in DISTRICTS:
    sub, g, ay = d[d.site == st], hourly[hourly.site == st], ann_year[ann_year.site == st]
    r = dict(site=st); r.update(summary_stats(sub)); r.update(hourly_stats(g))
    k_old, c_old = (float(x) for x in weibull_k_c(r["mean"], r["sd_avg_old"]))
    msh = pooled(sub["mean"], sub["sd_hourly"]); k_sh, c_sh = (float(x) for x in weibull_k_c(*msh))
    r.update(k_old=k_old, c_old=c_old, P_old=p_weibull(k_old, c_old), sd_pooled_hourly=msh[1], k_sh=k_sh, c_sh=c_sh, P_sh=p_weibull(k_sh, c_sh),
             k_s_median=float(sub["k_s"].median()), k_h_median=float(sub["k_h"].median()), k_ratio_median=float((sub["k_s"] / sub["k_h"]).median()),
             ci95_mean=t_ci95(ay["mean"]), ci95_P_emp=t_ci95(ay["P_emp"]), ci95_v100=t_ci95(ay["v100"]), ci95_P100=t_ci95(ay["P_emp100"]),
             ann_mean_min=ay["mean"].min(), ann_mean_max=ay["mean"].max(), ann_cv=ay["mean"].std(ddof=1) / ay["mean"].mean(),
             P_emp_min=ay["P_emp"].min(), P_emp_max=ay["P_emp"].max(), P100_min=ay["P_emp100"].min(), P100_max=ay["P_emp100"].max(),
             share_pre_mon=float(seas[(seas.site == st) & seas.season.isin(["Pre-monsoon", "Monsoon"])]["E_share"].sum()),
             share_mar_sep=float(clim[(clim.site == st) & clim.month.between(3, 9)]["E_share"].sum()), wpc10=wind_power_class(r["P_emp"], 10))
    # FIX 3: the 50 m power density was scaled UP from 10 m here but DOWN from 100 m in the hub-height
    # table (and in the text, Section 2.6), giving two different values (e.g. Kuakata 97 vs 93 W/m2).
    # It is now derived from the 100 m level everywhere.
    r["v50_era5"] = power_law(r["mean_h"], 50, r["alpha_era5"]); r["P50_era5"] = r["P_emp100"] * 0.5 ** (3 * r["alpha_era5"]); r["wpc50"] = wind_power_class(r["P50_era5"], 50)
    all_rows.append(r)
ann_all = pd.DataFrame(all_rows).set_index("site")
print(ann_all[["mean_h", "ci95_mean", "k_h", "k_s", "P_emp", "P_mix", "v100", "P_emp100", "alpha_era5", "wpc10", "wpc50"]].round(3).to_string())

# %%
# Hub height and capacity factor (ERA5 100 m directly; power law from 10 m with 1/7, alpha_E5 and alpha_M2 for comparison)
alpha_m2_site = {st: float(shear_exponent(m2h[m2h.site == st].ws50.mean(), m2h[m2h.site == st].ws10.mean(), 50, 10)) for st in DISTRICTS}
hub_rows, cf_rows = [], []
for st in DISTRICTS:
    a, g = ann_all.loc[st], hourly[hourly.site == st]
    al_e5, al_m2 = float(a["alpha_era5"]), alpha_m2_site[st]
    r = dict(site=st, alpha_era5=al_e5, alpha_merra=al_m2, v10=a["mean_h"], v100_era5=a["v100"], P100_era5=a["P_emp100"], k_h100=a["k_h100"])
    for h in HEIGHTS:
        r[f"v{h}_a17"] = power_law(a["mean_h"], h, ALPHA_REF); r[f"v{h}_e5"] = power_law(a["mean_h"], h, al_e5); r[f"v{h}_m2"] = power_law(a["mean_h"], h, al_m2)
        r[f"P{h}_a17"] = a["P_emp"] * (h / 10.0) ** (3 * ALPHA_REF); r[f"P{h}_e5"] = a["P_emp100"] * (h / 100.0) ** (3 * al_e5)
    r["wpc50_e5"] = wind_power_class(r["P50_e5"], 50); r["wpc50_a17"] = wind_power_class(r["P50_a17"], 50)
    r["v100_a17_error_pct"] = 100 * (r["v100_a17"] / a["v100"] - 1); r["P100_a17_error_pct"] = 100 * (r["P100_a17"] / a["P_emp100"] - 1)
    hub_rows.append(r)
    c = dict(site=st, k_h100=a["k_h100"], c_h100=a["c_h100"], k_s=a["k_s"])
    v100 = g.v100.values
    for h in HUB_HEIGHTS:
        vh = v100 * (h / 100.0) ** al_e5
        c[f"CF{h}_emp"] = cf_empirical(vh, **TURBINE); c[f"CF{h}_emp_lin"] = cf_empirical(vh, curve="linear", **TURBINE)
        c[f"CF{h}_Wh"] = cf_weibull(a["k_h100"], a["c_h100"] * (h / 100.0) ** al_e5, **TURBINE)
        c[f"CF{h}_s_e5"] = cf_weibull(a["k_s"], a["c_s"] * (h / 10.0) ** al_e5, **TURBINE); c[f"CF{h}_s_a17"] = cf_weibull(a["k_s"], a["c_s"] * (h / 10.0) ** ALPHA_REF, **TURBINE)
        c[f"CF{h}_ray"] = cf_weibull(2.0, rayleigh_c(float(vh.mean())), **TURBINE)
        c[f"f_ci{h}"] = float(np.mean(vh >= TURBINE["v_ci"])); c[f"f_r{h}"] = float(np.mean(vh >= TURBINE["v_r"])); c[f"v{h}"] = float(vh.mean())
    c["CF100_powell"] = cf_weibull(a["k_h100"], a["c_h100"], curve="powell", **TURBINE)
    cf_rows.append(c)
hub, cf = pd.DataFrame(hub_rows).set_index("site"), pd.DataFrame(cf_rows).set_index("site")
print(hub[["v10", "v100_era5", "v100_a17", "alpha_era5", "alpha_merra", "P100_era5", "P100_a17", "wpc50_e5"]].round(3).to_string())
print(cf[["CF100_emp", "CF100_Wh", "CF100_s_e5", "CF100_s_a17", "CF80_emp", "CF120_emp", "f_ci100"]].round(4).to_string())

# %%
# Goodness of fit of every representation against the empirical hourly distribution
gof_rows, mixture_pdf, emp_hist = [], {}, {}
for st in DISTRICTS:
    g, sub, a = hourly[hourly.site == st], d[d.site == st], ann_all.loc[st]
    v = g.v10.values
    f_mix = np.mean([wpdf(V_GRID, k, c) for k, c in zip(sub.k_s, sub.c_s)], axis=0); F_mix = np.mean([wcdf(V_GRID, k, c) for k, c in zip(sub.k_s, sub.c_s)], axis=0)
    mixture_pdf[st] = (f_mix, F_mix)
    dens, edges = np.histogram(v, bins=HIST_EDGES, density=True); emp_hist[st] = (dens, edges)
    mid = 0.5 * (edges[1:] + edges[:-1]); xs = np.sort(v); ecdf = np.arange(1, len(xs) + 1) / len(xs)
    fm, Fm = np.interp(mid, V_GRID, f_mix), np.interp(xs, V_GRID, F_mix)
    r = dict(site=st)
    for tag, (k, c) in {"hourly": (a["k_h"], a["c_h"]), "summary": (a["k_s"], a["c_s"]), "summaryH": (a["k_sh"], a["c_sh"]), "rayleigh": (2.0, rayleigh_c(a["mean_h"]))}.items():
        gg = gof_against_sample(v, k, c); r.update({f"R2_{tag}": gg["R2"], f"RMSE_{tag}": gg["RMSE"], f"D_{tag}": gg["D"]})
    r.update(R2_mix=float(1 - np.sum((dens - fm) ** 2) / np.sum((dens - dens.mean()) ** 2)), RMSE_mix=float(math.sqrt(np.mean((dens - fm) ** 2))), D_mix=float(np.max(np.abs(ecdf - Fm))))
    gg100 = gof_against_sample(g.v100.values, a["k_h100"], a["c_h100"]); r.update(R2_hourly100=gg100["R2"], D_hourly100=gg100["D"])
    r.update(k_ratio=a["k_s"] / a["k_h"], P_ratio_summary=a["P_mix"] / a["P_emp"], P_ratio_hourly=a["P_Wh"] / a["P_emp"], P_ratio_rayleigh=a["P_R"] / a["P_emp"], P_ratio_summaryH=a["P_sh"] / a["P_emp"])
    gof_rows.append(r)
gof = pd.DataFrame(gof_rows).set_index("site")
print(gof[["R2_hourly", "D_hourly", "R2_summary", "D_summary", "R2_mix", "R2_rayleigh", "k_ratio", "P_ratio_summary"]].round(3).to_string())

# %% [markdown]
# ## Stage F. Robustness: MERRA-2 hourly as a second reanalysis, BMD normals as observational reference, method sensitivities

# %%
# F1. MERRA-2 hourly: the same hourly statistics at 10 m and 50 m, and 100 m values scaled from 50 m with the MERRA-2 exponent
rean_rows, m2_hist = [], {}
for st in DISTRICTS:
    g5, g2, a = hourly[hourly.site == st], m2h[m2h.site == st], ann_all.loc[st]
    k10, c10 = weibull_mle(g2.ws10.values); k50, c50 = weibull_mle(g2.ws50.values)
    al_m2 = alpha_m2_site[st]
    v100_m2 = g2.ws50.values * 2.0 ** al_m2
    m2_hist[st] = np.histogram(g2.ws10.values, bins=HIST_EDGES, density=True)[0]
    # monthly and hourly correlations (both series in local standard time)
    s5 = d[d.site == st].set_index(["year", "month"])["mean"]; s2 = m2_month[m2_month.site == st].set_index(["year", "month"])["ws10"]
    both = pd.concat([s5, s2], axis=1, keys=["e5", "m2"]).dropna()
    e5_an = both.e5 - both.groupby(level="month").e5.transform("mean"); m2_an = both.m2 - both.groupby(level="month").m2.transform("mean")
    hh = g5[["time", "v10"]].merge(g2[["time", "ws10"]], on="time", how="inner")
    rean_rows.append(dict(
        site=st, n_months=len(both), n_hours=len(hh), era5_mean=a["mean_h"], merra_mean=float(g2.ws10.mean()), bias=float(g2.ws10.mean() - a["mean_h"]),
        ratio=float(g2.ws10.mean() / a["mean_h"]), mae=float(np.mean(np.abs(both.m2 - both.e5))), rmse=float(math.sqrt(np.mean((both.m2 - both.e5) ** 2))),
        r_hourly=float(stats.pearsonr(hh.v10, hh.ws10)[0]), r_month=float(stats.pearsonr(both.e5, both.m2)[0]), r_anom=float(stats.pearsonr(e5_an, m2_an)[0]),
        r_clim=float(stats.pearsonr(both.groupby(level="month").e5.mean(), both.groupby(level="month").m2.mean())[0]),
        era5_k10=a["k_h"], merra_k10=k10, merra_c10=c10, era5_P10=a["P_emp"], merra_P10=p_empirical(g2.ws10.values), ratio_P10=p_empirical(g2.ws10.values) / a["P_emp"],
        merra_ws50=float(g2.ws50.mean()), era5_v50=a["v50_era5"], ratio50=float(g2.ws50.mean() / a["v50_era5"]), merra_k50=k50, merra_P50=p_empirical(g2.ws50.values), era5_P50=a["P50_era5"],
        alpha_merra=al_m2, alpha_era5=a["alpha_era5"], merra_v100=float(v100_m2.mean()), merra_P100=p_empirical(v100_m2), era5_v100=a["v100"], era5_P100=a["P_emp100"],
        ratio_P100=p_empirical(v100_m2) / a["P_emp100"], merra_CF100=cf_empirical(v100_m2, **TURBINE), era5_CF100=cf.loc[st, "CF100_emp"],
        merra_fci100=float(np.mean(v100_m2 >= TURBINE["v_ci"])), rho_era5=a["rho"], rho_merra=float(g2.rho.mean()), t2m_era5=float(g5.t2m.mean()), t2m_merra=float(g2.t2m.mean()),
        wpc50_merra=wind_power_class(p_empirical(g2.ws50.values), 50)))
rean = pd.DataFrame(rean_rows).set_index("site")
print(rean[["era5_mean", "merra_mean", "ratio", "r_hourly", "r_month", "r_anom", "era5_k10", "merra_k10", "ratio_P10", "ratio50", "alpha_era5", "alpha_merra", "era5_CF100", "merra_CF100"]].round(3).to_string())

# Additional replication check: Section 2.7 (temporal representation of hourly data).
# Reimplemented from the published description; not present in the submitted archive.
# Average each pair of consecutive ERA5 hours, omitting the final unmatched endpoint.
# Compare both plausible assignments of the average's timestamp, and +/-1 hour shifts.
temporal_rows = []
for st in DISTRICTS:
    hh = (hourly.loc[hourly.site == st, ["time", "v10", "v100"]]
          .merge(m2h.loc[m2h.site == st, ["time", "ws10"]], on="time", validate="one_to_one")
          .sort_values("time"))
    if len(hh) != N_HOURS or not hh.time.diff().dropna().eq(pd.Timedelta(hours=1)).all():
        raise RuntimeError(f"Incomplete time alignment for {st}")
    v10 = hh.v10.to_numpy()
    v100 = hh.v100.to_numpy()
    m10 = hh.ws10.to_numpy()
    av10 = (v10[:-1] + v10[1:]) / 2
    av100 = (v100[:-1] + v100[1:]) / 2
    base_r = float(stats.pearsonr(v10, m10)[0])
    r_avg_left = float(stats.pearsonr(av10, m10[:-1])[0])
    r_avg_right = float(stats.pearsonr(av10, m10[1:])[0])
    r_lag = float(stats.pearsonr(v10[:-1], m10[1:])[0])
    r_lead = float(stats.pearsonr(v10[1:], m10[:-1])[0])
    kh10, _ = weibull_mle(v10)
    kh10_avg, _ = weibull_mle(av10)
    temporal_rows.append(dict(
        site=st, n_original=len(v10), n_averaged=len(av10),
        mean10_original=v10.mean(), mean10_averaged=av10.mean(),
        kh10_original=kh10, kh10_averaged=kh10_avg, delta_kh10=kh10_avg-kh10,
        P10_original=p_empirical(v10), P10_averaged=p_empirical(av10),
        P10_reduction_pct=100*(1-p_empirical(av10)/p_empirical(v10)),
        P100_original=p_empirical(v100), P100_averaged=p_empirical(av100),
        P100_reduction_pct=100*(1-p_empirical(av100)/p_empirical(v100)),
        CF100_original_pct=100*cf_empirical(v100, **TURBINE),
        CF100_averaged_pct=100*cf_empirical(av100, **TURBINE),
        CF100_change_pp=100*(cf_empirical(av100, **TURBINE)-cf_empirical(v100, **TURBINE)),
        r_original=base_r, r_avg_left=r_avg_left, r_avg_right=r_avg_right,
        r_era5_lag_one=r_lag, r_era5_lead_one=r_lead,
        max_abs_r_change=max(abs(r-base_r) for r in (r_avg_left, r_avg_right, r_lag, r_lead))))
temporal = pd.DataFrame(temporal_rows)
temporal.to_csv(DIR_RES / "temporal_averaging_sensitivity.csv", index=False)
print(temporal[["site", "delta_kh10", "P10_reduction_pct", "P100_reduction_pct",
                "CF100_change_pp", "max_abs_r_change"]].round(4).to_string(index=False))

# F2. BMD climatological normals against the two reanalyses (stations that exist; nearest stations listed for Sirajganj)
bmd_rows = []
bmd_idx = bmd.set_index("station")
for st in DISTRICTS:
    stations = [SITES[st]["bmd_station"]] if SITES[st]["bmd_station"] else BMD_NEAREST[st]
    c5 = clim[clim.site == st].sort_values("month")["mean_h"].values
    c2 = m2_month[m2_month.site == st].groupby("month")["ws10"].mean().values
    for bs in stations:
        ref = bmd_idx.loc[bs, MONTHS].values.astype(float)
        bmd_rows.append(dict(site=st, station=bs, same_district=SITES[st]["bmd_station"] == bs, bmd_annual=float(ref.mean()), era5_annual=float(c5.mean()), merra_annual=float(c2.mean()),
                             ratio_era5=float(c5.mean() / ref.mean()), ratio_merra=float(c2.mean() / ref.mean()),
                             r_era5=float(np.corrcoef(ref, c5)[0, 1]), r_merra=float(np.corrcoef(ref, c2)[0, 1]),
                             bmd_max_month=MONTHS[int(np.argmax(ref))], era5_max_month=MONTHS[int(np.argmax(c5))], merra_max_month=MONTHS[int(np.argmax(c2))],
                             **{f"bmd_{m}": float(x) for m, x in zip(MONTHS, ref)}))
bmdc = pd.DataFrame(bmd_rows)
print(bmdc[["site", "station", "bmd_annual", "era5_annual", "merra_annual", "ratio_era5", "ratio_merra", "r_era5", "r_merra"]].round(2).to_string(index=False))

# %% [markdown]
# ## Save every derived result (`Results/`)

# %%
for name, obj, idx in [("monthly_climatology", clim, False), ("seasonal", seas, False), ("annual_by_year", ann_year, False), ("annual_whole_period", ann_all, True),
                       ("hub_height", hub, True), ("capacity_factor", cf, True), ("reanalysis_comparison", rean, True), ("goodness_of_fit", gof, True),
                       ("bmd_normals_comparison", bmdc, False), ("data_validation", audit, False)]:
    obj.to_csv(DIR_RES / f"{name}.csv", index=idx)
print("results written to", DIR_RES)

# %% [markdown]
# ## Stage G. LaTeX tables (`Tables/`)

# %%
def minus(s):
    return "\\ensuremath{-}" + s[1:] if s.startswith("-") else s


def f(x, n=2):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "--"
    return minus(f"{x:.{n}f}")


def pct(x, n=1):
    return minus(f"{100 * x:.{n}f}")


def write_tex(name, body):
    (DIR_TAB / name).write_text(body, encoding="utf-8")
    print("wrote", name)


def tex_table(caption, label, colspec, header, rows, notes=None, size="\\small", placement="[!htbp]", tabcolsep=None, stretch=None):
    if label in ("tab:qc", "tab:annual_by_year", "tab:sensitivity", "tab:monthly100", "tab:bmd"):
        placement = "[H]"   # FIX 10 (layout): appendix tables stay in order instead of floating onto half-empty pages
    L = ["\\begin{table}" + placement, "\\centering", size]
    if tabcolsep:
        L.append(f"\\setlength{{\\tabcolsep}}{{{tabcolsep}}}")
    if stretch:
        L.append(f"\\renewcommand{{\\arraystretch}}{{{stretch}}}")
    L += [f"\\caption{{{caption}}}", f"\\label{{{label}}}", f"\\begin{{tabular}}{{{colspec}}}", "\\toprule"] + header + ["\\midrule"] + rows + ["\\bottomrule", "\\end{tabular}"]
    if notes:
        L += ["\\par\\vspace{1mm}", "\\begin{minipage}{0.96\\linewidth}\\footnotesize", notes, "\\end{minipage}"]
    L.append("\\end{table}")
    return "\n".join(L) + "\n"


def district_header():
    return ["& " + " & ".join(DISTRICTS) + " \\\\"]


DIST_COLSPEC = "l" + "c" * len(DISTRICTS)


def dist_row(label, key, n=2, src=None, scale=1.0, fmt=None):
    src = ann_all if src is None else src
    return f"{label} & " + " & ".join((fmt(src.loc[st, key] * scale) if fmt else f(src.loc[st, key] * scale, n)) for st in DISTRICTS) + " \\\\"


N_MONTHS = 12 * (YEARS[1] - YEARS[0] + 1)

# Table 1: study sites, districts and grid cells
rows = []
for st in DISTRICTS:
    i, m = SITES[st], site_meta[st]
    rows.append(f"{i['district']} & {st} & {i['lat']:.2f}, {i['lon']:.2f} & {m['era5_cell'][0]:.2f}, {m['era5_cell'][1]:.2f} & "
                f"{m['merra2_cell'][0]:.1f}, {m['merra2_cell'][1]:.3f} & {i['bmd_station'] or '--'} & {i['setting']} \\\\")
write_tex("table_01_study_sites.tex", tex_table(
    f"Study sites. Hourly ERA5 (0.25\\textdegree) and MERRA-2 (0.5\\textdegree$\\times$0.625\\textdegree) series were taken from the grid cells "
    f"containing the site coordinates for {YEARS[0]}--{YEARS[1]} ({N_MONTHS} months, {N_HOURS:,} hours per site and product). Coordinates are "
    "latitude \\textdegree N, longitude \\textdegree E.",
    # FIX 9 (layout): ragged-right "Setting" column (the justified p{3.0cm} column left large word gaps) and a clear header
    "tab:sites", "llcccl>{\\raggedright\\arraybackslash}p{3.4cm}",
    ["District & Site & Site coordinates & ERA5 cell & MERRA-2 cell & BMD station & Setting \\\\"], rows,
    notes="Four sites are district headquarters; Kuakata is the coastal town of Patuakhali District (Kalapara upazila) used for the southern coast. "
          "BMD station: synoptic station of the Bangladesh Meteorological Department in the same district whose published climatological normal is "
          "used as an observational reference (Sirajganj District has none).", size="\\scriptsize", tabcolsep="3pt"))

# Table 2: monthly climatology
rows = []
for mo in range(1, 13):
    cells = [f"{f(r['mean_h'])} & {f(r['P_emp'], 1)}" for r in (clim[(clim.site == st) & (clim.month == mo)].iloc[0] for st in DISTRICTS)]
    rows.append(f"{MONTH_FULL[mo - 1]} & " + " & ".join(cells) + " \\\\")
rows += ["\\midrule", "Annual & " + " & ".join(f"{f(ann_all.loc[st, 'mean_h'])} & {f(ann_all.loc[st, 'P_emp'], 1)}" for st in DISTRICTS) + " \\\\",
         "Mar--Sep share of energy (\\%) & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{pct(ann_all.loc[st, 'share_mar_sep'], 0)}}}" for st in DISTRICTS) + " \\\\"]
head = ["Month & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{st}}}" for st in DISTRICTS) + " \\\\", " ".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(5)),
        " & " + " & ".join("$v_m$ & $P$" for _ in DISTRICTS) + " \\\\"]
write_tex("table_02_monthly_climatology.tex", tex_table(
    f"Whole-period ({YEARS[0]}--{YEARS[1]}) monthly mean wind speed $v_m$ (m/s) and empirical wind power density $P$ (W/m$^2$, $\\rho = 1.225$~kg/m$^3$) at 10~m from the hourly ERA5 series.",
    "tab:monthly_clim", "l" + "cc" * 5, head, rows,
    notes="$P$ is the mean of $\\tfrac{1}{2}\\rho v^3$ over all hours of the calendar month. The last row gives the share of the ten-year wind energy carried by March--September.", tabcolsep="4.5pt"))

# Table 3: monthly Weibull shape, hourly versus summary
rows = []
for mo in range(1, 13):
    cells = [f"{f(r['k_h'])} & {f(r['k_s'])}" for r in (clim[(clim.site == st) & (clim.month == mo)].iloc[0] for st in DISTRICTS)]
    rows.append(f"{MONTH_FULL[mo - 1]} & " + " & ".join(cells) + " \\\\")
rows += ["\\midrule", "Annual & " + " & ".join(f"{f(ann_all.loc[st, 'k_h'])} & {f(ann_all.loc[st, 'k_s'])}" for st in DISTRICTS) + " \\\\",
         "Scale $c$, annual (m/s) & " + " & ".join(f"{f(ann_all.loc[st, 'c_h'])} & {f(ann_all.loc[st, 'c_s'])}" for st in DISTRICTS) + " \\\\"]
head = ["Month & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{st}}}" for st in DISTRICTS) + " \\\\", " ".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(5)),
        " & " + " & ".join("$k_h$ & $k_s$" for _ in DISTRICTS) + " \\\\"]
write_tex("table_03_monthly_weibull_shape.tex", tex_table(
    "Whole-period monthly Weibull shape parameter at 10~m from the hourly series by maximum likelihood ($k_h$) and from the monthly summaries by the standard-deviation method ($k_s$).",
    "tab:monthly_weibull", "l" + "cc" * 5, head, rows,
    notes="The annual rows use all hours ($k_h$) or the pooled annual summary ($k_s$). $k_s$ exceeds $k_h$ everywhere because the standard deviation of daily means omits the within-day variability (Section~\\ref{sec:disc_method}).", tabcolsep="4.5pt"))

# Table 4: seasonal
rows = []
for st in DISTRICTS:
    first = True
    for sn in SEASONS:
        r = seas[(seas.site == st) & (seas.season == sn)].iloc[0]
        rows.append(f"{st if first else ''} & {sn} & {f(r['mean_h'])} & {f(r['k_h'])} & {f(r['c_h'])} & {f(r['P_emp'], 1)} & {f(r['P_Wh'], 1)} & {f(r['k_s'])} & {f(r['P_mix'], 1)} & {f(r['v100'])} & {f(r['P_emp100'], 0)} & {pct(r['E_share'], 0)} \\\\")
        first = False
    rows.append("\\addlinespace")
write_tex("table_04_seasonal.tex", tex_table(
    "Seasonal wind characteristics (whole period). Hourly reference at 10~m: mean $v_m$, Weibull $k_h$, $c_h$, empirical power density $P$ and Weibull power density $P_{W}$; "
    "monthly-summary route: $k_s$ and mixture power density $P_{mix}$; ERA5 100~m: mean $v_{100}$ and empirical power density $P_{100}$; $E$: share of the annual energy at 10~m.",
    "tab:seasonal", "llcccccccccc",
    ["District & Season & $v_m$ & $k_h$ & $c_h$ & $P$ & $P_{W}$ & $k_s$ & $P_{mix}$ & $v_{100}$ & $P_{100}$ & $E$ \\\\",
     " & & (m/s) & & (m/s) & (W/m$^2$) & (W/m$^2$) & & (W/m$^2$) & (m/s) & (W/m$^2$) & (\\%) \\\\"], rows[:-1],
    notes="Seasons: winter December--February, pre-monsoon March--May, monsoon June--September, post-monsoon October--November. $\\rho = 1.225$~kg/m$^3$.", size="\\footnotesize", tabcolsep="3.5pt"))

# Table 5: annual
rows = ["\\multicolumn{6}{l}{\\textit{Hourly reference, 10~m}} \\\\",
        dist_row("\\quad Mean wind speed $v_m$ (m/s)", "mean_h"), dist_row("\\quad 95\\,\\% CI of $v_m$ ($\\pm$, m/s)", "ci95_mean"),
        dist_row("\\quad SD of the hourly values (m/s)", "sd_h"), dist_row("\\quad Shape $k_h$", "k_h"), dist_row("\\quad Scale $c_h$ (m/s)", "c_h"),
        dist_row("\\quad Most probable speed $v_{MP}$ (m/s)", "v_mp_h"), dist_row("\\quad Maximum-energy speed $v_{MaxE}$ (m/s)", "v_maxe_h"),
        dist_row("\\quad Energy pattern factor", "EPF_h"), dist_row("\\quad Empirical power density $P$ (W/m$^2$)", "P_emp", 1),
        dist_row("\\quad 95\\,\\% CI of $P$ ($\\pm$, W/m$^2$)", "ci95_P_emp", 1), dist_row("\\quad $P$ with hourly site air density (W/m$^2$)", "P_emp_rho", 1),
        dist_row("\\quad Weibull power density $P_{W}$ (W/m$^2$)", "P_Wh", 1), dist_row("\\quad Rayleigh ($k=2$) power density (W/m$^2$)", "P_R", 1),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Monthly-summary route, 10~m}} \\\\",
        dist_row("\\quad Pooled SD of daily means (m/s)", "sd_pooled"), dist_row("\\quad Shape $k_s$", "k_s"), dist_row("\\quad Scale $c_s$ (m/s)", "c_s"),
        dist_row("\\quad Single-fit power density (W/m$^2$)", "P_single", 1), dist_row("\\quad Mixture power density $P_{mix}$ (W/m$^2$)", "P_mix", 1),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Classification}} \\\\",
        dist_row("\\quad Wind power class at 10~m", "wpc10", fmt=lambda v: str(int(v))), dist_row("\\quad Wind power class at 50~m", "wpc50", fmt=lambda v: str(int(v)))]
write_tex("table_05_annual.tex", tex_table(
    f"Whole-period ({YEARS[0]}--{YEARS[1]}) annual wind characteristics at 10~m from the hourly ERA5 series.", "tab:annual", DIST_COLSPEC, district_header(), rows, tabcolsep="3.5pt",
    notes="Hourly reference: maximum-likelihood Weibull fit to all hours; $P$ is the mean of $\\tfrac{1}{2}\\rho v^3$ ($\\rho = 1.225$~kg/m$^3$ unless stated). Monthly-summary route: "
          "standard-deviation method applied to the pooled mean and standard deviation of the daily means (Eq.~\\ref{eq:pooled}); $P_{mix}$ is the average of the 120 monthly Weibull "
          "power densities. Confidence intervals are $t$-intervals of the mean of the ten annual values. The 50~m class uses the power law with the ERA5 exponent of Table~\\ref{tab:hub}; "
          "classes follow Elliott et al.\\ (1986)."))

# Table 6: hub height
rows = ["ERA5 mean wind speed at 10~m (m/s) & " + " & ".join(f(hub.loc[st, "v10"]) for st in DISTRICTS) + " \\\\",
        "ERA5 mean wind speed at 100~m (m/s) & " + " & ".join(f(hub.loc[st, "v100_era5"]) for st in DISTRICTS) + " \\\\",
        "\\quad 95\\,\\% CI ($\\pm$, m/s) & " + " & ".join(f(ann_all.loc[st, "ci95_v100"]) for st in DISTRICTS) + " \\\\",
        "ERA5 shear exponent $\\alpha_{E5}$ (10--100~m) & " + " & ".join(f(hub.loc[st, "alpha_era5"], 3) for st in DISTRICTS) + " \\\\",
        "MERRA-2 shear exponent $\\alpha_{M2}$ (10--50~m) & " + " & ".join(f(hub.loc[st, "alpha_merra"], 3) for st in DISTRICTS) + " \\\\",
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Power law from 10~m with $\\alpha_{E5}$ (m/s)}} \\\\"]
rows += [f"\\quad {h}~m & " + " & ".join(f(hub.loc[st, f"v{h}_e5"]) for st in DISTRICTS) + " \\\\" for h in (30, 50, 80, 120, 150)]
rows += ["\\addlinespace", "\\multicolumn{6}{l}{\\textit{Power law from 10~m with $\\alpha = 1/7$ (m/s)}} \\\\"]
rows += [f"\\quad {h}~m & " + " & ".join(f(hub.loc[st, f"v{h}_a17"]) for st in DISTRICTS) + " \\\\" for h in (50, 80, 100, 150)]
rows += ["\\quad Error of the 100~m value (\\%) & " + " & ".join(f(hub.loc[st, "v100_a17_error_pct"], 0) for st in DISTRICTS) + " \\\\",
         "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Power density (W/m$^2$)}} \\\\",
         "\\quad 100~m, ERA5 empirical & " + " & ".join(f(hub.loc[st, "P100_era5"], 0) for st in DISTRICTS) + " \\\\",
         "\\quad 100~m, $\\alpha = 1/7$ from 10~m & " + " & ".join(f(hub.loc[st, "P100_a17"], 0) for st in DISTRICTS) + " \\\\",
         "\\quad 80~m, scaled from 100~m with $\\alpha_{E5}$ & " + " & ".join(f(hub.loc[st, "P80_e5"], 0) for st in DISTRICTS) + " \\\\",
         "\\quad 120~m, scaled from 100~m with $\\alpha_{E5}$ & " + " & ".join(f(hub.loc[st, "P120_e5"], 0) for st in DISTRICTS) + " \\\\",
         "\\quad 50~m, scaled with $\\alpha_{E5}$ & " + " & ".join(f(hub.loc[st, "P50_e5"], 0) for st in DISTRICTS) + " \\\\",
         "Wind power class at 50~m & " + " & ".join(str(int(hub.loc[st, "wpc50_e5"])) for st in DISTRICTS) + " \\\\"]
write_tex("table_06_hub_height.tex", tex_table(
    "Hub-height wind speed and power density: ERA5 100~m values, shear exponents, and power-law extrapolations from 10~m.", "tab:hub", DIST_COLSPEC, district_header(), rows, tabcolsep="3.5pt",
    notes="$\\alpha_{E5}$ connects the ten-year mean ERA5 wind speeds at 10~m and 100~m; $\\alpha_{M2}$ connects the ten-year mean MERRA-2 wind speeds at 10~m and 50~m. Power densities scale as "
          "$(h/h_0)^{3\\alpha}$ with the shape parameter held constant; $\\rho = 1.225$~kg/m$^3$. Wind power classes follow Elliott et al.\\ (1986)."))

# Table 7: capacity factor
rows = ["Hourly Weibull shape at 100~m, $k_{h,100}$ & " + " & ".join(f(cf.loc[st, "k_h100"]) for st in DISTRICTS) + " \\\\"]
for h in HUB_HEIGHTS:
    rows += ["\\addlinespace", f"\\multicolumn{{6}}{{l}}{{\\textit{{Hub height {h}~m}}}} \\\\",
             "\\quad Mean wind speed (m/s) & " + " & ".join(f(cf.loc[st, f"v{h}"]) for st in DISTRICTS) + " \\\\",
             "\\quad CF, hourly distribution (\\%) & " + " & ".join(pct(cf.loc[st, f"CF{h}_emp"]) for st in DISTRICTS) + " \\\\",
             "\\quad CF, hourly Weibull fit (\\%) & " + " & ".join(pct(cf.loc[st, f"CF{h}_Wh"]) for st in DISTRICTS) + " \\\\",
             "\\quad CF, summary route, $\\alpha_{E5}$ (\\%) & " + " & ".join(pct(cf.loc[st, f"CF{h}_s_e5"]) for st in DISTRICTS) + " \\\\",
             "\\quad CF, summary route, $\\alpha = 1/7$ (\\%) & " + " & ".join(pct(cf.loc[st, f"CF{h}_s_a17"]) for st in DISTRICTS) + " \\\\",
             "\\quad Time above cut-in (\\%) & " + " & ".join(pct(cf.loc[st, f"f_ci{h}"], 0) for st in DISTRICTS) + " \\\\",
             "\\quad Time at or above rated speed (\\%) & " + " & ".join(pct(cf.loc[st, f"f_r{h}"]) for st in DISTRICTS) + " \\\\"]
write_tex("table_07_capacity_factor.tex", tex_table(
    "Indicative capacity factor (CF) of a generic low-wind turbine (cut-in 3~m/s, rated 11~m/s, cut-out 25~m/s, cubic power curve) at three hub heights, ERA5.", "tab:cf", DIST_COLSPEC, district_header(), rows, tabcolsep="3.5pt",
    notes="Hourly distribution: mean of the power curve over the hourly ERA5 100~m series, scaled to 80 and 120~m with $\\alpha_{E5}$ (exact for the generic turbine). Hourly Weibull fit: "
          "Eq.~\\ref{eq:cf} with the 100~m Weibull parameters. Monthly-summary route: Eq.~\\ref{eq:cf} with the 10~m summary parameters $k_s$, $c_s$ scaled by the power law, which is all that a summary-only study could do."))

# Table 8: ERA5 versus MERRA-2 (hourly) and BMD normals
bmd_same = {st: bmdc[(bmdc.site == st) & bmdc.same_district].iloc[0] if SITES[st]["bmd_station"] else None for st in DISTRICTS}
rows = ["\\multicolumn{6}{l}{\\textit{Hourly series at 10~m}} \\\\",
        dist_row("\\quad ERA5 mean (m/s)", "era5_mean", src=rean), dist_row("\\quad MERRA-2 mean (m/s)", "merra_mean", src=rean), dist_row("\\quad Ratio MERRA-2/ERA5", "ratio", src=rean),
        dist_row("\\quad ERA5 Weibull shape $k_h$", "era5_k10", src=rean), dist_row("\\quad MERRA-2 Weibull shape $k_h$", "merra_k10", src=rean),
        dist_row("\\quad ERA5 power density (W/m$^2$)", "era5_P10", src=rean, n=1), dist_row("\\quad MERRA-2 power density (W/m$^2$)", "merra_P10", src=rean, n=1),
        dist_row("\\quad Ratio of power densities", "ratio_P10", src=rean),
        dist_row("\\quad $r$ of hourly values", "r_hourly", src=rean), dist_row("\\quad $r_{clim}$ (12 climatological months)", "r_clim", src=rean),
        dist_row("\\quad $r_{month}$ (all months)", "r_month", src=rean), dist_row("\\quad $r_{anom}$ (deseasonalised anomalies)", "r_anom", src=rean),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{50~m}} \\\\",
        dist_row("\\quad MERRA-2 mean at 50~m (m/s)", "merra_ws50", src=rean), dist_row("\\quad ERA5 at 50~m, interpolated (m/s)", "era5_v50", src=rean), dist_row("\\quad Ratio MERRA-2/ERA5", "ratio50", src=rean),
        dist_row("\\quad MERRA-2 Weibull shape", "merra_k50", src=rean), dist_row("\\quad MERRA-2 power density (W/m$^2$)", "merra_P50", src=rean, n=0),
        dist_row("\\quad ERA5 power density, scaled (W/m$^2$)", "era5_P50", src=rean, n=0),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{100~m (MERRA-2: 50~m series scaled with $\\alpha_{M2}$)}} \\\\",
        dist_row("\\quad ERA5 mean (m/s)", "era5_v100", src=rean), dist_row("\\quad MERRA-2 mean (m/s)", "merra_v100", src=rean),
        dist_row("\\quad ERA5 power density (W/m$^2$)", "era5_P100", src=rean, n=0), dist_row("\\quad MERRA-2 power density (W/m$^2$)", "merra_P100", src=rean, n=0),
        dist_row("\\quad ERA5 capacity factor (\\%)", "era5_CF100", src=rean, fmt=lambda v: pct(v)), dist_row("\\quad MERRA-2 capacity factor (\\%)", "merra_CF100", src=rean, fmt=lambda v: pct(v)),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Other}} \\\\",
        dist_row("\\quad Site air density, ERA5 (kg/m$^3$)", "rho_era5", src=rean, n=3), dist_row("\\quad Site air density, MERRA-2 (kg/m$^3$)", "rho_merra", src=rean, n=3),
        "\\quad BMD station normal at 10~m (m/s) & " + " & ".join(f(bmd_same[st].bmd_annual) if bmd_same[st] is not None else "--" for st in DISTRICTS) + " \\\\",
        "\\quad Ratio ERA5/BMD normal & " + " & ".join(f(bmd_same[st].ratio_era5) if bmd_same[st] is not None else "--" for st in DISTRICTS) + " \\\\",
        "\\quad Ratio MERRA-2/BMD normal & " + " & ".join(f(bmd_same[st].ratio_merra) if bmd_same[st] is not None else "--" for st in DISTRICTS) + " \\\\"]
write_tex("table_08_source_comparison.tex", tex_table(
    f"Comparison of the two hourly reanalysis series ({YEARS[0]}--{YEARS[1]}) and of both with the published BMD climatological normal of the station in the same district.",
    "tab:reanalysis", DIST_COLSPEC, district_header(), rows, tabcolsep="3.5pt", size="\\footnotesize",
    notes="Both hourly series are in local standard time. $r_{clim}$, $r_{month}$ and $r_{anom}$ are Pearson correlations of the twelve climatological monthly means, of all monthly means, "
          "and of the deseasonalised anomalies. The ERA5 50~m values are interpolated between 10 and 100~m with $\\alpha_{E5}$; the MERRA-2 100~m values scale the hourly 50~m series with "
          "$\\alpha_{M2}$. Capacity factors refer to the generic turbine of Table~\\ref{tab:cf}. BMD normals: Table~\\ref{tab:bmd}; Kuakata is compared with the Khepupara station of "
          "Patuakhali District; Sirajganj District has no station."))

# Table 9: goodness of fit
rows = ["\\multicolumn{6}{l}{\\textit{Annual distribution at 10~m, hourly Weibull fit (maximum likelihood)}} \\\\",
        dist_row("\\quad $R^2$ of the density", "R2_hourly", src=gof, n=3), dist_row("\\quad RMSE of the density (s/m)", "RMSE_hourly", src=gof, n=4),
        dist_row("\\quad $D_{max}$ of the CDF", "D_hourly", src=gof, n=3), dist_row("\\quad $P_W/P$", "P_ratio_hourly", src=gof, n=3),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Monthly-summary route: single annual fit}} \\\\",
        dist_row("\\quad $R^2$ of the density", "R2_summary", src=gof, n=3), dist_row("\\quad $D_{max}$ of the CDF", "D_summary", src=gof, n=3), dist_row("\\quad $k_s/k_h$", "k_ratio", src=gof, n=2),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Monthly-summary route: mixture of the 120 monthly components}} \\\\",
        dist_row("\\quad $R^2$ of the density", "R2_mix", src=gof, n=3), dist_row("\\quad $D_{max}$ of the CDF", "D_mix", src=gof, n=3), dist_row("\\quad $P_{mix}/P$", "P_ratio_summary", src=gof, n=3),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{Rayleigh ($k = 2$) at the annual mean}} \\\\",
        dist_row("\\quad $R^2$ of the density", "R2_rayleigh", src=gof, n=3), dist_row("\\quad $D_{max}$ of the CDF", "D_rayleigh", src=gof, n=3), dist_row("\\quad $P_R/P$", "P_ratio_rayleigh", src=gof, n=3),
        "\\addlinespace", dist_row("100~m hourly Weibull fit: $R^2$", "R2_hourly100", src=gof, n=3), dist_row("100~m hourly Weibull fit: $D_{max}$", "D_hourly100", src=gof, n=3)]
write_tex("table_09_goodness_of_fit.tex", tex_table(
    "Goodness of fit of the Weibull representations against the empirical hourly ERA5 distribution of the whole period.", "tab:gof", DIST_COLSPEC, district_header(), rows, tabcolsep="3.5pt",
    notes="$R^2$ and RMSE compare the fitted density with the empirical histogram (0.5~m/s bins); $D_{max}$ is the largest absolute difference between the fitted and empirical cumulative "
          "distributions. $P$ is the empirical power density of Table~\\ref{tab:annual}. With about 88,000 hourly values any parametric test rejects every representation, so the statistics are "
          "reported as descriptive measures of agreement rather than as tests."))

# Appendix A1: data validation
rows = []
for _, r in audit.iterrows():
    rows.append(f"{r['product']} & {r['site']} & {int(r['hours']):,} & {int(r['missing'])} & {int(r['duplicates'])} & {r['v_low_min']:.1f}--{r['v_low_max']:.1f} & "
                f"{r['v_high_min']:.1f}--{r['v_high_max']:.1f} & {r['calm_pct']:.1f} & {r['ps_min']:.0f}--{r['ps_max']:.0f} & {r['retrieved']} \\\\")
write_tex("table_A01_data_validation.tex", tex_table(
    f"Validation of the two hourly reanalysis series ({N_HOURS:,} hours expected per site and product).", "tab:qc", "llcccccccc",
    ["Product & Site & Hours & Missing & Dupl. & $v_{low}$ range & $v_{high}$ range & Calm & $p_s$ range & Retrieved \\\\",
     " & & & & & (m/s) & (m/s) & (\\%) & (hPa) & \\\\"], rows,
    notes="$v_{low}$ is the 10~m wind speed; $v_{high}$ the 100~m (ERA5) or 50~m (MERRA-2) wind speed. Calm: share of hours with a reported 10~m wind speed of exactly zero. "
          "Every local day has 24 hours in both series; no value was modified or imputed.", size="\\scriptsize", tabcolsep="3.5pt"))

# Appendix A2: annual by year
rows = []
for st in DISTRICTS:
    first = True
    for _, r in ann_year[ann_year.site == st].iterrows():
        rows.append(f"{st if first else ''} & {int(r['year'])} & {f(r['mean_h'])} & {f(r['k_h'])} & {f(r['c_h'])} & {f(r['P_emp'], 1)} & {f(r['k_s'])} & {f(r['P_mix'], 1)} & {f(r['v100'])} & {f(r['P_emp100'], 0)} & {f(r['alpha_era5'], 3)} \\\\")
        first = False
    rows.append("\\addlinespace")
write_tex("table_A02_annual_by_year.tex", tex_table(
    "Year-by-year annual wind characteristics (ERA5): hourly reference at 10~m ($v_m$, $k_h$, $c_h$, $P$), monthly-summary route ($k_s$, $P_{mix}$), 100~m ($v_{100}$, $P_{100}$) and shear exponent.",
    "tab:annual_by_year", "llccccccccc",
    ["District & Year & $v_m$ & $k_h$ & $c_h$ & $P$ & $k_s$ & $P_{mix}$ & $v_{100}$ & $P_{100}$ & $\\alpha_{E5}$ \\\\", " & & (m/s) & & (m/s) & (W/m$^2$) & & (W/m$^2$) & (m/s) & (W/m$^2$) & \\\\"],
    rows[:-1], size="\\scriptsize", tabcolsep="4pt", stretch="0.92", placement="[H]"))   # FIX 10 (layout): keep appendix tables in order

# Appendix A3: sensitivity
rows = ["\\multicolumn{6}{l}{\\textit{(a) Standard deviation used in the monthly summary (annual, 10~m)}} \\\\",
        dist_row("\\quad SD of daily means, pooled (m/s)", "sd_pooled"), dist_row("\\quad SD of hourly values, pooled (m/s)", "sd_pooled_hourly"),
        dist_row("\\quad $k_s$ from daily-mean SD", "k_s"), dist_row("\\quad $k$ from hourly SD (moment method)", "k_sh"), dist_row("\\quad $k_h$ (maximum likelihood, hourly)", "k_h"),
        dist_row("\\quad $P$ from daily-mean SD, single fit (W/m$^2$)", "P_single", 1), dist_row("\\quad $P$ from hourly SD, single fit (W/m$^2$)", "P_sh", 1), dist_row("\\quad Empirical $P$ (W/m$^2$)", "P_emp", 1),
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{(b) Aggregation of monthly summaries to annual values}} \\\\",
        dist_row("\\quad Pooled SD of daily means (m/s)", "sd_pooled"), dist_row("\\quad Mean of the monthly SDs (m/s)", "sd_avg_old"),
        dist_row("\\quad Annual $k$, pooled", "k_s"), dist_row("\\quad Annual $k$, mean of monthly SDs", "k_old"), dist_row("\\quad $P$, single fit with mean of monthly SDs (W/m$^2$)", "P_old", 1),
        "\\quad Under-estimate relative to $P_{mix}$ (\\%) & " + " & ".join(pct(1 - ann_all.loc[st, "P_old"] / ann_all.loc[st, "P_mix"], 0) for st in DISTRICTS) + " \\\\",
        "\\addlinespace", "\\multicolumn{6}{l}{\\textit{(c) Capacity factor at 100~m (\\%)}} \\\\",
        dist_row("\\quad Hourly distribution, cubic power curve", "CF100_emp", src=cf, fmt=lambda v: pct(v)), dist_row("\\quad Hourly distribution, linear power curve", "CF100_emp_lin", src=cf, fmt=lambda v: pct(v)),
        dist_row("\\quad Hourly Weibull fit, cubic curve", "CF100_Wh", src=cf, fmt=lambda v: pct(v)), dist_row("\\quad Hourly Weibull fit, closed form of Powell (1981)", "CF100_powell", src=cf, fmt=lambda v: pct(v)),
        dist_row("\\quad Rayleigh ($k=2$) at the 100~m mean, cubic curve", "CF100_ray", src=cf, fmt=lambda v: pct(v)),
        dist_row("\\quad MERRA-2 hourly series at 100~m, cubic curve", "merra_CF100", src=rean, fmt=lambda v: pct(v))]
write_tex("table_A03_sensitivity.tex", tex_table(
    "Sensitivity of the annual results to (a) the standard deviation entering the monthly summary, (b) the aggregation scheme and (c) the capacity-factor model and data source.",
    "tab:sensitivity", DIST_COLSPEC, district_header(), rows, size="\\footnotesize", tabcolsep="3.5pt",
    notes="(a) The moment method recovers the hourly shape parameter when it is fed the standard deviation of the hourly values; the inflation of $k_s$ comes from using daily means. "
          "(b) Averaging the monthly standard deviations instead of pooling the variances (Eq.~\\ref{eq:pooled}). (c) Powell's closed form assumes a power curve rising as $v^{k}$."))

# Appendix A4: monthly 100 m
rows = []
for mo in range(1, 13):
    cells = [f"{f(r['v100'])} & {f(r['P_emp100'], 0)}" for r in (clim[(clim.site == st) & (clim.month == mo)].iloc[0] for st in DISTRICTS)]
    rows.append(f"{MONTH_FULL[mo - 1]} & " + " & ".join(cells) + " \\\\")
rows += ["\\midrule", "Annual & " + " & ".join(f"{f(ann_all.loc[st, 'v100'])} & {f(ann_all.loc[st, 'P_emp100'], 0)}" for st in DISTRICTS) + " \\\\"]
head = ["Month & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{st}}}" for st in DISTRICTS) + " \\\\", " ".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(5)),
        " & " + " & ".join("$v_{100}$ & $P_{100}$" for _ in DISTRICTS) + " \\\\"]
write_tex("table_A04_monthly_100m.tex", tex_table(
    "Whole-period monthly mean wind speed $v_{100}$ (m/s) and empirical power density $P_{100}$ (W/m$^2$) at 100~m from the hourly ERA5 series.", "tab:monthly100", "l" + "cc" * 5, head, rows, size="\\footnotesize", tabcolsep="4.5pt"))

# Appendix A5: BMD normals versus the reanalyses, month by month
BMD_SITES = [st for st in DISTRICTS if SITES[st]["bmd_station"]]
rows = []
for mo in range(1, 13):
    cells = []
    for st in BMD_SITES:
        b = bmd_same[st]
        cells.append(f"{f(b[f'bmd_{MONTHS[mo - 1]}'])} & {f(clim[(clim.site == st) & (clim.month == mo)].mean_h.iloc[0])} & {f(m2_month[(m2_month.site == st) & (m2_month.month == mo)].ws10.mean())}")
    rows.append(f"{MONTHS[mo - 1]} & " + " & ".join(cells) + " \\\\")
rows += ["\\midrule", "Annual & " + " & ".join(f"{f(bmd_same[st].bmd_annual)} & {f(bmd_same[st].era5_annual)} & {f(bmd_same[st].merra_annual)}" for st in BMD_SITES) + " \\\\",
         "$r$ with BMD & " + " & ".join(f"-- & {f(bmd_same[st].r_era5)} & {f(bmd_same[st].r_merra)}" for st in BMD_SITES) + " \\\\"]
head = ["Month & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{st} ({SITES[st]['bmd_station']})}}" for st in BMD_SITES) + " \\\\",
        " ".join(f"\\cmidrule(lr){{{2 + 3 * i}-{4 + 3 * i}}}" for i in range(len(BMD_SITES))), " & " + " & ".join("BMD & ERA5 & M-2" for _ in BMD_SITES) + " \\\\"]
write_tex("table_A05_bmd_normals.tex", tex_table(
    f"Published BMD climatological normal wind speed (m/s) of the station in the same district and the {YEARS[0]}--{YEARS[1]} monthly climatology of the two reanalyses (ERA5, M-2 = MERRA-2) at 10~m.",
    "tab:bmd", "l" + "ccc" * len(BMD_SITES), head, rows, size="\\scriptsize", tabcolsep="2.5pt",
    notes="BMD normals from the table published at \\url{https://live6.bmd.gov.bd/p/Normal-Wind-Speed} (reference period not stated by the source). "
          f"Nearest stations to Sirajganj (no station in the district): " + ", ".join(f"{r.station} {r.bmd_annual:.2f}~m/s" for _, r in bmdc[bmdc.site == 'Sirajganj'].iterrows()) +
          f" against ERA5 {bmdc[bmdc.site == 'Sirajganj'].era5_annual.iloc[0]:.2f} and MERRA-2 {bmdc[bmdc.site == 'Sirajganj'].merra_annual.iloc[0]:.2f}~m/s."))

# %% [markdown]
# ## Stage H. Figures (`Figures/`)

# %%
def savefig(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(DIR_FIG / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)
    print("wrote figure", name)


def panel_label(ax, txt):
    ax.text(0.01, 1.02, txt, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK, va="bottom")


x = np.arange(1, 13)

# Figure 1: monthly climatology
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.6), sharex=True, sharey=True); axes = axes.ravel()
for i, st in enumerate(DISTRICTS):
    ax, s = axes[i], d[d.site == st]
    for y in range(YEARS[0], YEARS[1] + 1):
        ax.plot(x, s[s.year == y].sort_values("month")["mean"], color=MUTED, lw=0.7, alpha=0.55)
    c = clim[clim.site == st].sort_values("month")
    ax.fill_between(x, c["mean_h"] - c["sd_pooled"], c["mean_h"] + c["sd_pooled"], color=COL[st], alpha=0.15, lw=0)
    ax.plot(x, c["mean_h"], color=COL[st], marker=MK[st], lw=1.8, ms=4); ax.plot(x, c["v100"], color=COL[st], lw=1.2, ls="--")
    ax.set_title(f"({'abcde'[i]}) {st}", color=INK, fontsize=8.5, loc="left")
ax = axes[5]
for st in DISTRICTS:
    c = clim[clim.site == st].sort_values("month"); ax.plot(x, c["mean_h"], color=COL[st], marker=MK[st], lw=1.6, ms=3.5, label=st)
ax.set_title("(f) All sites, 10 m", color=INK, fontsize=8.5, loc="left"); ax.legend(loc="upper left", ncol=1, handlelength=2.2, fontsize=7)
axes[0].legend(handles=[Line2D([0], [0], color=INK2, lw=1.8, marker="o", ms=4, label="10 m mean"), Line2D([0], [0], color=INK2, lw=1.2, ls="--", label="100 m mean"),
                        Line2D([0], [0], color=MUTED, lw=0.7, label="individual years, 10 m")], loc="upper left", fontsize=6.5)
for ax in axes:
    ax.set_xticks(x); ax.set_xticklabels([m[0] for m in MONTHS]); ax.set_ylim(0, 7)
for ax in axes[[0, 3]]:
    ax.set_ylabel("Mean wind speed (m/s)")
fig.text(0.5, 0.005, "Month", ha="center", color=INK2); fig.tight_layout(); savefig(fig, "figure_01_monthly_climatology")

# Figure 2: heat maps
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
for ax, col, ttl, unit, fmt in [(axes[0], "mean_h", "(a) Mean wind speed at 10 m", "m/s", "{:.1f}"), (axes[1], "P_emp", "(b) Empirical power density at 10 m", "W/m$^2$", "{:.0f}")]:
    M = np.array([[clim[(clim.site == st) & (clim.month == mo)][col].iloc[0] for mo in range(1, 13)] for st in DISTRICTS])
    im = ax.imshow(M, cmap=BLUES, aspect="auto")
    ax.set_xticks(range(12)); ax.set_xticklabels(MONTHS, fontsize=6); ax.tick_params(axis="x", pad=2); ax.set_yticks(range(5)); ax.set_yticklabels(DISTRICTS, fontsize=8); ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(ttl, color=INK, fontsize=8.5, loc="left")
    for r_ in range(5):
        for c_ in range(12):
            ax.text(c_, r_, fmt.format(M[r_, c_]), ha="center", va="center", fontsize=6.3, color="white" if M[r_, c_] > 0.55 * M.max() else INK)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label(unit, color=INK2); cb.outline.set_visible(False)
fig.tight_layout(); savefig(fig, "figure_02_heatmaps")

# Figure 3: monthly shape parameters
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9)); ax = axes[0]; w = 0.36
for j, st in enumerate(DISTRICTS):
    s = d[d.site == st]
    for kk, off, alpha_ in (("k_h", -w / 2, 0.9), ("k_s", w / 2, 0.45)):
        bp = ax.boxplot([s[kk].values], positions=[j + off], widths=w * 0.9, patch_artist=True, showfliers=True, flierprops=dict(marker="o", ms=2, mfc="none", mec=MUTED, mew=0.6),
                        medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=MUTED, lw=0.8), capprops=dict(color=MUTED, lw=0.8), boxprops=dict(lw=0))
        bp["boxes"][0].set_facecolor(COL[st]); bp["boxes"][0].set_alpha(alpha_)
ax.axhline(2.0, color=INK2, lw=1.0, ls="--"); ax.text(-0.45, 2.15, "$k=2$", fontsize=7, color=INK2)
ax.set_xticks(range(5)); ax.set_xticklabels(DISTRICTS, fontsize=7.5); ax.set_ylabel("Monthly Weibull shape parameter"); ax.set_ylim(0, 12)
ax.set_title("(a) Monthly $k$: hourly $k_h$ (dark), summary $k_s$ (light)", loc="left", color=INK, fontsize=8)
ax = axes[1]
for st in DISTRICTS:
    s = d[d.site == st]; ax.plot(s["k_h"], s["k_s"], ls="none", marker=MK[st], color=COL[st], ms=3.2, alpha=0.8, label=st)
# FIX 4: the old limits (x <= 4, y <= 9) hid 16 of the 600 months; limits now follow the data
_kx, _ky = max(4.0, 1.05 * d["k_h"].max()), max(9.0, 1.05 * d["k_s"].max())
ax.plot([0.8, _ky], [0.8, _ky], color=AXIS, lw=1, ls="--"); ax.set_xlim(0.8, _kx); ax.set_ylim(0.8, _ky)
ax.set_xlabel("$k_h$ (hourly, maximum likelihood)"); ax.set_ylabel("$k_s$ (monthly summary)"); ax.set_title("(b) Month by month", loc="left", color=INK, fontsize=8.5); ax.legend(loc="upper left", fontsize=6.5, handlelength=1.5)
fig.tight_layout(); savefig(fig, "figure_03_shape_parameters")

# Figure 4: annual distributions
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.4), sharex=True, sharey=True); axes = axes.ravel()
for i, st in enumerate(DISTRICTS):
    ax, a = axes[i], ann_all.loc[st]; dens, edges = emp_hist[st]
    ax.bar(0.5 * (edges[1:] + edges[:-1]), dens, width=0.48, color=COL[st], alpha=0.35, linewidth=0, label="Empirical (hourly ERA5)")
    ax.plot(V_GRID, wpdf(V_GRID, a.k_h, a.c_h), color=INK, lw=1.4, label="Weibull, hourly fit")
    ax.plot(V_GRID, mixture_pdf[st][0], color="#c0392b", lw=1.3, label="Monthly-summary mixture")
    # FIX 5a: caption says the Rayleigh curve is dashed; it was drawn dotted
    ax.plot(V_GRID, wpdf(V_GRID, 2.0, rayleigh_c(a.mean_h)), color=INK2, lw=1.0, ls="--", label="Rayleigh ($k=2$)")
    # FIX 5b: the fixed y-limit of 1.0 cut off the Sylhet mixture (peak 1.30 s/m); the limit now covers all curves
    ax.set_title(st, color=INK, fontsize=8.5); panel_label(ax, f"({'abcde'[i]})"); ax.set_xlim(0, 12)
    ax.set_ylim(0, max(1.0, 1.08 * max(float(np.max(mixture_pdf[s_][0])) for s_ in DISTRICTS), 1.08 * max(float(np.max(emp_hist[s_][0])) for s_ in DISTRICTS)))
axes[5].axis("off"); hnd, lab = axes[0].get_legend_handles_labels(); axes[5].legend(hnd, lab, loc="center", handlelength=2.4)
for ax in axes[[3, 4]]:
    ax.set_xlabel("Wind speed at 10 m (m/s)")
for ax in axes[[0, 3]]:
    ax.set_ylabel("Probability density (s/m)")
fig.tight_layout(); savefig(fig, "figure_04_annual_distributions")

# Figure 5: seasonal PDFs
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.4), sharex=True, sharey=True); axes = axes.ravel(); vg = np.linspace(0.01, 12, 400)
for i, st in enumerate(DISTRICTS):
    ax = axes[i]
    for sn in SEASONS:
        r = seas[(seas.site == st) & (seas.season == sn)].iloc[0]; ax.plot(vg, wpdf(vg, r.k_h, r.c_h), color=SEASON_COL[sn], lw=1.5, label=f"{sn} ({SEASON_TXT[sn].replace('--', chr(0x2013))})")
    a = ann_all.loc[st]; ax.plot(vg, wpdf(vg, a.k_h, a.c_h), color=INK, lw=1.2, ls="--", label="Annual")
    ax.set_title(st, color=INK, fontsize=8.5); panel_label(ax, f"({'abcde'[i]})"); ax.set_xlim(0, 12); ax.set_ylim(0, 0.8)
axes[5].axis("off"); hnd, lab = axes[0].get_legend_handles_labels(); axes[5].legend(hnd, lab, loc="center", handlelength=2.4)
for ax in axes[[3, 4]]:
    ax.set_xlabel("Wind speed at 10 m (m/s)")
for ax in axes[[0, 3]]:
    ax.set_ylabel("Probability density (s/m)")
fig.tight_layout(); savefig(fig, "figure_05_seasonal_pdfs")

# Figure 6: monthly power density
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.6), sharex=True, sharey=False); axes = axes.ravel(); ymax10 = 1.15 * clim.P_R.max()
for i, st in enumerate(DISTRICTS):
    ax, c = axes[i], clim[clim.site == st].sort_values("month")
    ax.bar(x, c["P_emp"], color=COL[st], width=0.62, linewidth=0)
    ax.plot(x, c["P_mix"], ls="none", marker="s", mfc="white", mec=INK, ms=3.5, mew=0.9); ax.plot(x, c["P_R"], ls="none", marker="o", mfc="white", mec=INK2, ms=3.5, mew=0.9)
    ax.set_title(st, color=INK, fontsize=8.5); panel_label(ax, f"({'abcde'[i]})"); ax.set_ylim(0, ymax10)
    if i not in (0, 3):
        ax.tick_params(labelleft=False)
ax = axes[5]
for st in DISTRICTS:
    c = clim[clim.site == st].sort_values("month"); ax.plot(x, c["P_emp100"], color=COL[st], marker=MK[st], lw=1.5, ms=3.5, label=st)
ax.set_title("100 m, empirical", color=INK, fontsize=8.5); panel_label(ax, "(f)"); ax.set_ylim(0, 1.1 * clim.P_emp100.max())
axes[0].legend(handles=[Patch(color=MUTED, label="Empirical, 10 m"), Line2D([0], [0], ls="none", marker="s", mfc="white", mec=INK, ms=3.5, label="Monthly-summary Weibull"),
                        Line2D([0], [0], ls="none", marker="o", mfc="white", mec=INK2, ms=3.5, label="Rayleigh ($k=2$)")], loc="upper left", fontsize=6.5)
ax.legend(loc="upper left", fontsize=6.5)
for ax in axes:
    ax.set_xticks(x); ax.set_xticklabels([m[0] for m in MONTHS])
for ax in axes[[0, 3]]:
    ax.set_ylabel("Power density (W/m$^2$)")
fig.text(0.5, 0.005, "Month", ha="center", color=INK2); fig.tight_layout(); savefig(fig, "figure_06_monthly_power_density")

# Figure 7: interannual variability
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
for st in DISTRICTS:
    s = ann_year[ann_year.site == st]; axes[0].plot(s.year, s["mean_h"], color=COL[st], marker=MK[st], lw=1.6, label=st); axes[1].plot(s.year, s["P_emp100"], color=COL[st], marker=MK[st], lw=1.6, label=st)
axes[0].set_ylabel("Annual mean wind speed at 10 m (m/s)"); axes[1].set_ylabel("Annual power density at 100 m (W/m$^2$)")
for ax, t in zip(axes, ["(a) Annual mean wind speed, 10 m", "(b) Annual empirical power density, 100 m"]):
    ax.set_xticks(range(YEARS[0], YEARS[1] + 1)); ax.tick_params(axis="x", labelsize=7); ax.set_xlabel("Year"); ax.set_title(t, loc="left", color=INK, fontsize=8.5)
axes[0].set_ylim(0, 4.5); axes[1].set_ylim(0, max(ann_year.P_emp100.max() * 1.15, 50)); axes[0].legend(loc="lower left", ncol=3, fontsize=6.5)
fig.tight_layout(); savefig(fig, "figure_07_interannual")

# Figure 8: hub height and capacity factor
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0)); ax = axes[0]; hgrid = np.linspace(10, 150, 60)
for st in DISTRICTS:
    v10 = ann_all.loc[st, "mean_h"]
    ax.plot(power_law(v10, hgrid, ALPHA_REF), hgrid, color=COL[st], lw=1.0, ls=":"); ax.plot(power_law(v10, hgrid, hub.loc[st, "alpha_era5"]), hgrid, color=COL[st], lw=1.6, label=st)
    ax.plot([v10, ann_all.loc[st, "v100"]], [10, 100], ls="none", marker=MK[st], mfc=COL[st], mec=COL[st], ms=5)
    r = rean.loc[st]; ax.plot([r["merra_mean"], r["merra_ws50"]], [10, 50], ls="none", marker=MK[st], mfc="white", mec=COL[st], ms=5, mew=1.0)
for h_ in HUB_HEIGHTS:
    ax.axhline(h_, color=INK2, lw=0.9, ls=(0, (5, 3)), zorder=1.5)   # FIX 6: was drawn in the grid colour, so the 80/100/120 m lines were invisible
    ax.text(6.95, h_ + 1.5, f"{h_} m", ha="right", va="bottom", fontsize=6.5, color=MUTED)
ax.set_xlabel("Ten-year mean wind speed (m/s)"); ax.set_ylabel("Height above ground (m)"); ax.set_ylim(0, 155); ax.set_xlim(0, 7)
ax.set_title("(a) Profiles: power law with $\\alpha_{E5}$ (solid), $\\alpha=1/7$ (dotted)", loc="left", color=INK, fontsize=8)
hh_ = [Line2D([0], [0], color=COL[st], marker=MK[st], lw=1.6, ms=5, label=st) for st in DISTRICTS]
hh_ += [Line2D([0], [0], ls="none", marker="o", mfc=INK2, mec=INK2, ms=5, label="ERA5 10 m / 100 m"), Line2D([0], [0], ls="none", marker="o", mfc="white", mec=INK2, ms=5, label="MERRA-2 10 m / 50 m")]
ax.legend(handles=hh_, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, fontsize=6.3, handlelength=1.8, columnspacing=1.0)   # FIX 6: legend moved below the axes so it covers no curve or reference line
ax = axes[1]; w = 0.15; xg = np.arange(len(HUB_HEIGHTS))
for j, st in enumerate(DISTRICTS):
    xs = xg + (j - 2) * w
    ax.bar(xs, [100 * cf.loc[st, f"CF{h}_emp"] for h in HUB_HEIGHTS], width=w * 0.9, color=COL[st], linewidth=0, label=st)
    ax.plot(xs, [100 * cf.loc[st, f"CF{h}_s_a17"] for h in HUB_HEIGHTS], ls="none", marker=MK[st], mfc="white", mec=INK2, ms=4, mew=0.9)
ax.set_xticks(xg); ax.set_xticklabels([f"{h} m" for h in HUB_HEIGHTS]); ax.set_xlabel("Hub height"); ax.set_ylabel("Indicative capacity factor (%)")
ax.set_title("(b) Hourly ERA5 (bars); monthly-summary route with $\\alpha=1/7$ (markers)", loc="left", color=INK, fontsize=7.5)
ax.set_ylim(0, max(30, 110 * cf[[f"CF{h}_emp" for h in HUB_HEIGHTS]].values.max())); ax.legend(loc="upper left", fontsize=6.5, ncol=3)
fig.tight_layout(); savefig(fig, "figure_08_hub_height_capacity_factor")

# Figure 9: ERA5 versus MERRA-2 monthly series
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.6)); axes = axes.ravel()
for i, st in enumerate(DISTRICTS):
    ax = axes[i]
    s5 = d[d.site == st].sort_values(["year", "month"]); s2 = m2_month[m2_month.site == st].sort_values(["year", "month"])
    t5 = s5.year + (s5.month - 0.5) / 12; t2 = s2.year + (s2.month - 0.5) / 12
    ax.plot(t5, s5["mean"], color=COL[st], lw=1.3, label="ERA5"); ax.plot(t2, s2["ws10"], color=INK2, lw=1.0, ls="--", label="MERRA-2")
    r = rean.loc[st]; ax.set_title(f"({'abcde'[i]}) {st}: r = {r['r_month']:.2f}, bias = {r['bias']:+.2f} m/s", color=INK, fontsize=7.6, loc="left")
    ax.set_ylim(0, 6); ax.set_xticks(np.arange(YEARS[0], YEARS[1] + 2, 2)); ax.tick_params(axis="x", labelsize=7)
axes[0].legend(loc="upper right", fontsize=7); ax = axes[5]
for st in DISTRICTS:
    s5 = d[d.site == st].sort_values(["year", "month"]); s2 = m2_month[m2_month.site == st].sort_values(["year", "month"])
    ax.plot(s5["mean"].values, s2["ws10"].values, ls="none", marker=MK[st], color=COL[st], ms=3.2, alpha=0.8, label=st)
ax.plot([0, 6], [0, 6], color=AXIS, lw=1, ls="--"); ax.set_xlim(0, 6); ax.set_ylim(0, 6); ax.set_xlabel("ERA5 monthly mean (m/s)"); ax.set_ylabel("MERRA-2 monthly mean (m/s)"); ax.set_aspect("equal")
ax.set_title(f"(f) All {len(d)} site-months", color=INK, fontsize=7.6, loc="left"); ax.legend(loc="lower right", fontsize=6.5, handlelength=1.5)
for ax in axes[[0, 3]]:
    ax.set_ylabel("Wind speed at 10 m (m/s)")
fig.tight_layout(); savefig(fig, "figure_09_reanalysis_monthly")

# Figure 10: hourly distributions of the two products and the BMD normals
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.4)); axes = axes.ravel(); mid = 0.5 * (HIST_EDGES[1:] + HIST_EDGES[:-1])
for i, st in enumerate(DISTRICTS):
    ax = axes[i]; dens, _ = emp_hist[st]
    ax.bar(mid, dens, width=0.48, color=COL[st], alpha=0.35, linewidth=0, label="ERA5 (hourly)")
    ax.step(HIST_EDGES[:-1], m2_hist[st], where="post", color=INK, lw=1.2, label="MERRA-2 (hourly)")
    r = rean.loc[st]; ax.set_title(f"({'abcde'[i]}) {st}: $k$ = {r['era5_k10']:.2f} / {r['merra_k10']:.2f}", color=INK, fontsize=8, loc="left")
    ax.set_xlim(0, 12); ax.set_ylim(0, 1.0)
    if i in (3, 4):
        ax.set_xlabel("Wind speed at 10 m (m/s)")
    if i in (0, 3):
        ax.set_ylabel("Probability density (s/m)")
axes[0].legend(loc="upper right", fontsize=6.5)
ax = axes[5]; w = 0.26; xb = np.arange(len(DISTRICTS))
vals_b = [bmd_same[st].bmd_annual if bmd_same[st] is not None else np.nan for st in DISTRICTS]
ax.bar(xb - w, vals_b, width=w, color=MUTED, label="BMD normal (station)")
ax.bar(xb, [rean.loc[st, "era5_mean"] for st in DISTRICTS], width=w, color=INK2, label="ERA5")
ax.bar(xb + w, [rean.loc[st, "merra_mean"] for st in DISTRICTS], width=w, color=AXIS, label="MERRA-2")
ax.set_xticks(xb); ax.set_xticklabels(DISTRICTS, rotation=30, ha="right", fontsize=6.5); ax.set_ylabel("Annual mean at 10 m (m/s)")
ax.set_title("(f) Annual means at 10 m", color=INK, fontsize=8, loc="left"); ax.legend(loc="upper left", fontsize=6); ax.set_ylim(0, 4.6)
fig.tight_layout(); savefig(fig, "figure_10_source_comparison")

# %% [markdown]
# ## Stage I. Export: key numbers and LaTeX macros for the manuscript text

# %%
macros = {}


def add_macro(name, value, n=2, scale=1.0, as_int=False):
    v = float(value) * scale
    macros[name] = minus(str(int(round(v))) if as_int else f"{v:.{n}f}")


def add_range(name, values, n=2, scale=1.0, as_int=False):
    lo, hi = min(values) * scale, max(values) * scale
    a, b = (str(int(round(lo))), str(int(round(hi)))) if as_int else (f"{lo:.{n}f}", f"{hi:.{n}f}")
    macros[name] = f"{minus(a)}--{minus(b)}"


key = {}
for st in DISTRICTS:
    a, h, cfs, rr, g = ann_all.loc[st], hub.loc[st], cf.loc[st], rean.loc[st], gof.loc[st]
    c_ = clim[clim.site == st]; cm, cp = c_.sort_values("mean_h", ascending=False), c_.sort_values("P_emp", ascending=False)
    key[st] = {k_: (round(float(v), 4) if isinstance(v, (float, np.floating, int, np.integer)) else v) for k_, v in a.items()}
    key[st].update(hub={k_: round(float(v), 4) for k_, v in h.items()}, cf={k_: round(float(v), 4) for k_, v in cfs.items()}, rean={k_: round(float(v), 4) for k_, v in rr.items()},
                   gof={k_: round(float(v), 4) for k_, v in g.items()}, site=site_meta[st],
                   windiest_month=MONTH_FULL[int(cm.iloc[0].month) - 1], windiest_month_mean=round(float(cm.iloc[0]["mean_h"]), 2),
                   calmest_month=MONTH_FULL[int(cm.iloc[-1].month) - 1], calmest_month_mean=round(float(cm.iloc[-1]["mean_h"]), 2),
                   max_month_P=round(float(cp.iloc[0].P_emp), 1), max_month_P_month=MONTH_FULL[int(cp.iloc[0].month) - 1], min_month_P=round(float(cp.iloc[-1].P_emp), 1),
                   seasons={sn: {k_: round(float(v), 4) for k_, v in r.items() if isinstance(v, (float, np.floating, int, np.integer))} for sn, r in seas[seas.site == st].set_index("season").iterrows()},
                   bmd=[{k_: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k_, v in r.items()} for _, r in bmdc[bmdc.site == st].iterrows()])
    add_macro("vm" + st, a.mean_h); add_macro("civm" + st, a.ci95_mean); add_macro("sdh" + st, a.sd_h)
    add_macro("kh" + st, a.k_h); add_macro("ch" + st, a.c_h); add_macro("ks" + st, a.k_s); add_macro("cs" + st, a.c_s)
    add_macro("khMed" + st, a.k_h_median, 1); add_macro("ksMed" + st, a.k_s_median, 1); add_macro("kRatio" + st, a.k_ratio_median, 1)
    add_macro("vmp" + st, a.v_mp_h); add_macro("vmaxe" + st, a.v_maxe_h); add_macro("epf" + st, a.EPF_h)
    add_macro("Pemp" + st, a.P_emp, 1); add_macro("PempInt" + st, a.P_emp, as_int=True); add_macro("ciP" + st, a.ci95_P_emp, 1)
    add_macro("Prho" + st, a.P_emp_rho, 1); add_macro("PWh" + st, a.P_Wh, 1); add_macro("PR" + st, a.P_R, 1); add_macro("PRInt" + st, a.P_R, as_int=True)
    add_macro("Pmix" + st, a.P_mix, 1); add_macro("Psingle" + st, a.P_single, 1); add_macro("POld" + st, a.P_old, 1)
    add_macro("PmixUnder" + st, 100 * (1 - a.P_mix / a.P_emp), as_int=True); add_macro("PRdev" + st, 100 * (a.P_R / a.P_emp - 1), as_int=True)
    add_macro("oldPunder" + st, 100 * (1 - a.P_old / a.P_mix), as_int=True); add_macro("sdPooled" + st, a.sd_pooled); add_macro("sdOld" + st, a.sd_avg_old)
    add_macro("kOld" + st, a.k_old); add_macro("ksh" + st, a.k_sh); add_macro("PWhUnder" + st, 100 * (1 - a.P_Wh / a.P_emp), 1)
    add_macro("shareMarSep" + st, 100 * a.share_mar_sep, as_int=True); add_macro("sharePreMon" + st, 100 * a.share_pre_mon, as_int=True)
    add_macro("vhundred" + st, a.v100); add_macro("civhundred" + st, a.ci95_v100); add_macro("Phundred" + st, a.P_emp100, as_int=True)
    add_macro("ciPhundred" + st, a.ci95_P100, as_int=True); add_macro("khundred" + st, a.k_h100); add_macro("chundred" + st, a.c_h100)
    add_macro("alphaE" + st, h.alpha_era5, 3); add_macro("alphaM" + st, h.alpha_merra, 3)
    add_macro("vhundredSeventh" + st, h.v100_a17); add_macro("vhundredErr" + st, h.v100_a17_error_pct, as_int=True)
    add_macro("PhundredSeventh" + st, h.P100_a17, as_int=True); add_macro("PhundredErr" + st, h.P100_a17_error_pct, as_int=True)
    add_macro("veighty" + st, h.v80_e5); add_macro("vonetwenty" + st, h.v120_e5); add_macro("vonefifty" + st, h.v150_e5); add_macro("vfifty" + st, h.v50_e5)
    add_macro("Peighty" + st, h.P80_e5, as_int=True); add_macro("Ponetwenty" + st, h.P120_e5, as_int=True); add_macro("Pfifty" + st, h.P50_e5, as_int=True)
    add_macro("wpcTen" + st, a.wpc10, as_int=True); add_macro("wpcFifty" + st, h.wpc50_e5, as_int=True)
    for hh in HUB_HEIGHTS:
        tag = {80: "Eighty", 100: "Hundred", 120: "Onetwenty"}[hh]
        add_macro(f"CF{tag}" + st, 100 * cfs[f"CF{hh}_emp"], 1); add_macro(f"CF{tag}W" + st, 100 * cfs[f"CF{hh}_Wh"], 1)
        add_macro(f"CF{tag}S" + st, 100 * cfs[f"CF{hh}_s_e5"], 1); add_macro(f"CF{tag}Sseventh" + st, 100 * cfs[f"CF{hh}_s_a17"], 1)
        add_macro(f"fci{tag}" + st, 100 * cfs[f"f_ci{hh}"], as_int=True); add_macro(f"fr{tag}" + st, 100 * cfs[f"f_r{hh}"], 1)
    add_macro("CFHundredLin" + st, 100 * cfs.CF100_emp_lin, 1); add_macro("CFHundredRay" + st, 100 * cfs.CF100_ray, 1)
    add_macro("rmonth" + st, rr.r_month); add_macro("ranom" + st, rr.r_anom); add_macro("rclim" + st, rr.r_clim); add_macro("rhourly" + st, rr.r_hourly)
    add_macro("bias" + st, rr.bias); add_macro("ratio" + st, rr.ratio); add_macro("ratioPct" + st, 100 * (rr.ratio - 1), as_int=True); add_macro("ratioAbsPct" + st, abs(100 * (rr.ratio - 1)), as_int=True)
    add_macro("rmse" + st, rr.rmse); add_macro("ratioFifty" + st, rr.ratio50); add_macro("ratioFiftyPct" + st, 100 * (rr.ratio50 - 1), as_int=True); add_macro("merraMean" + st, rr.merra_mean); add_macro("merraK" + st, rr.merra_k10); add_macro("merraKfifty" + st, rr.merra_k50)
    add_macro("merraP" + st, rr.merra_P10, 1); add_macro("ratioP" + st, rr.ratio_P10); add_macro("ratioPpct" + st, 100 * (rr.ratio_P10 - 1), as_int=True)
    add_macro("merraVhundred" + st, rr.merra_v100); add_macro("merraPhundred" + st, rr.merra_P100, as_int=True); add_macro("ratioPhundred" + st, rr.ratio_P100)
    add_macro("merraCFHundred" + st, 100 * rr.merra_CF100, 1); add_macro("merraPfifty" + st, rr.merra_P50, as_int=True); add_macro("eraPfifty" + st, rr.era5_P50, as_int=True)
    add_macro("rho" + st, rr.rho_era5, 3); add_macro("rhoM" + st, rr.rho_merra, 3)
    add_macro("cvAnn" + st, 100 * a.ann_cv, as_int=True); add_macro("annMin" + st, a.ann_mean_min); add_macro("annMax" + st, a.ann_mean_max)
    add_macro("PhundredMin" + st, a.P100_min, as_int=True); add_macro("PhundredMax" + st, a.P100_max, as_int=True)
    add_macro("RtwoH" + st, g.R2_hourly, 3); add_macro("DH" + st, g.D_hourly, 3); add_macro("RtwoS" + st, g.R2_summary, 2); add_macro("DS" + st, g.D_summary, 2)
    add_macro("RtwoMix" + st, g.R2_mix, 2); add_macro("DMix" + st, g.D_mix, 2); add_macro("RtwoR" + st, g.R2_rayleigh, 2); add_macro("DR" + st, g.D_rayleigh, 2); add_macro("RtwoHhundred" + st, g.R2_hourly100, 3)
    macros["windiest" + st] = key[st]["windiest_month"]; macros["calmest" + st] = key[st]["calmest_month"]
    add_macro("windiestMean" + st, key[st]["windiest_month_mean"]); add_macro("calmestMean" + st, key[st]["calmest_month_mean"])
    add_macro("maxMonthP" + st, key[st]["max_month_P"], as_int=True); macros["maxMonthPmonth" + st] = key[st]["max_month_P_month"]; add_macro("minMonthP" + st, key[st]["min_month_P"], 1)
    if bmd_same[st] is not None:
        b = bmd_same[st]
        add_macro("bmdNormal" + st, b.bmd_annual); add_macro("bmdRatioE" + st, b.ratio_era5); add_macro("bmdRatioM" + st, b.ratio_merra)
        add_macro("bmdCorrE" + st, b.r_era5); add_macro("bmdCorrM" + st, b.r_merra); add_macro("bmdDevE" + st, 100 * (b.ratio_era5 - 1), as_int=True); add_macro("bmdDevM" + st, 100 * (b.ratio_merra - 1), as_int=True)
        add_macro("bmdAbsDevE" + st, abs(100 * (b.ratio_era5 - 1)), as_int=True); add_macro("bmdAbsDevM" + st, abs(100 * (b.ratio_merra - 1)), as_int=True)
        macros["bmdStation" + st] = SITES[st]["bmd_station"]; macros["bmdMaxMonth" + st] = MONTH_FULL[MONTHS.index(b.bmd_max_month)]
    for sn, r in seas[seas.site == st].set_index("season").iterrows():
        tag = SEASON_TAG[sn]
        add_macro(f"vm{tag}{st}", r.mean_h); add_macro(f"kh{tag}{st}", r.k_h); add_macro(f"ch{tag}{st}", r.c_h); add_macro(f"ks{tag}{st}", r.k_s)
        add_macro(f"P{tag}{st}", r.P_emp, 1); add_macro(f"Phundred{tag}{st}", r.P_emp100, as_int=True); add_macro(f"share{tag}{st}", 100 * r.E_share, as_int=True); add_macro(f"vhundred{tag}{st}", r.v100)
for _, r in bmdc[bmdc.site == "Sirajganj"].iterrows():
    add_macro("bmdNormal" + r.station, r.bmd_annual)


def site_value(spec, s):
    src, key_, transform = spec
    v = src.loc[s, key_]
    return transform(v) if transform else v


RANGE_SPECS = {
    "vm": ((ann_all, "mean_h", None), 2), "civm": ((ann_all, "ci95_mean", None), 2), "Pemp": ((ann_all, "P_emp", None), 1),
    "kh": ((ann_all, "k_h", None), 1), "ks": ((ann_all, "k_s", None), 1), "kOld": ((ann_all, "k_old", None), 1), "ksh": ((ann_all, "k_sh", None), 1),
    "kRatio": ((ann_all, "k_ratio_median", None), 1), "khMed": ((ann_all, "k_h_median", None), 1), "ksMed": ((ann_all, "k_s_median", None), 1),
    "vhundred": ((ann_all, "v100", None), 1), "Phundred": ((ann_all, "P_emp100", None), "int"), "khundred": ((ann_all, "k_h100", None), 1),
    "alphaE": ((hub, "alpha_era5", None), 2), "alphaM": ((hub, "alpha_merra", None), 2), "veighty": ((hub, "v80_e5", None), 1), "vonefifty": ((hub, "v150_e5", None), 1),
    "Peighty": ((hub, "P80_e5", None), "int"), "Ponetwenty": ((hub, "P120_e5", None), "int"), "Pfifty": ((hub, "P50_e5", None), "int"),
    "vhundredErr": ((hub, "v100_a17_error_pct", lambda v: -v), "int"), "PhundredErr": ((hub, "P100_a17_error_pct", lambda v: -v), "int"),
    "CFHundred": ((cf, "CF100_emp", lambda v: 100 * v), 1), "CFEighty": ((cf, "CF80_emp", lambda v: 100 * v), 1), "CFOnetwenty": ((cf, "CF120_emp", lambda v: 100 * v), 1),
    "CFHundredW": ((cf, "CF100_Wh", lambda v: 100 * v), 1), "CFHundredS": ((cf, "CF100_s_e5", lambda v: 100 * v), 1), "CFHundredSseventh": ((cf, "CF100_s_a17", lambda v: 100 * v), 1),
    "CFHundredLin": ((cf, "CF100_emp_lin", lambda v: 100 * v), 1), "CFHundredRay": ((cf, "CF100_ray", lambda v: 100 * v), 1),
    "fciHundred": ((cf, "f_ci100", lambda v: 100 * v), "int"), "frHundred": ((cf, "f_r100", lambda v: 100 * v), 1),
    "rmonth": ((rean, "r_month", None), 2), "rclim": ((rean, "r_clim", None), 2), "ranom": ((rean, "r_anom", None), 2), "rhourly": ((rean, "r_hourly", None), 2),
    "ratio": ((rean, "ratio", None), 2), "ratioPct": ((rean, "ratio", lambda v: 100 * (v - 1)), "int"), "ratioFifty": ((rean, "ratio50", None), 2),
    "ratioFiftyPct": ((rean, "ratio50", lambda v: 100 * (v - 1)), "int"),
    "merraK": ((rean, "merra_k10", None), 1), "ratioP": ((rean, "ratio_P10", None), 2), "ratioPpct": ((rean, "ratio_P10", lambda v: 100 * (v - 1)), "int"),
    "merraCFHundred": ((rean, "merra_CF100", lambda v: 100 * v), 1), "ratioPhundred": ((rean, "ratio_P100", None), 2),
    "bias": ((rean, "bias", None), 2), "rho": ((rean, "rho_era5", None), 3), "cvAnn": ((ann_all, "ann_cv", lambda v: 100 * v), "int"),
    "PmixUnder": ((ann_all, "P_mix", None), "int"), "PsingleUnder": ((ann_all, "P_single", None), "int"), "PWhUnder": ((ann_all, "P_Wh", None), 1),
    "PRdev": ((ann_all, "P_R", None), "int"), "oldPunder": ((ann_all, "P_old", None), "int"), "oldSDunder": ((ann_all, "sd_avg_old", None), "int"),
    "PrhoRedPct": ((ann_all, "P_emp_rho", None), 1), "sharePreMon": ((ann_all, "share_pre_mon", lambda v: 100 * v), "int"), "shareMarSep": ((ann_all, "share_mar_sep", lambda v: 100 * v), "int"),
    "RtwoH": ((gof, "R2_hourly", None), 3), "DH": ((gof, "D_hourly", None), 3), "RtwoS": ((gof, "R2_summary", None), 2), "DS": ((gof, "D_summary", None), 2),
    "RtwoMix": ((gof, "R2_mix", None), 2), "DMix": ((gof, "D_mix", None), 2), "RtwoR": ((gof, "R2_rayleigh", None), 2), "DR": ((gof, "D_rayleigh", None), 2), "RtwoHhundred": ((gof, "R2_hourly100", None), 3),
}
RELATIVE = {"PmixUnder": lambda s: 100 * (1 - ann_all.loc[s, "P_mix"] / ann_all.loc[s, "P_emp"]), "PsingleUnder": lambda s: 100 * (1 - ann_all.loc[s, "P_single"] / ann_all.loc[s, "P_emp"]),
            "PWhUnder": lambda s: 100 * (1 - ann_all.loc[s, "P_Wh"] / ann_all.loc[s, "P_emp"]), "PRdev": lambda s: 100 * (ann_all.loc[s, "P_R"] / ann_all.loc[s, "P_emp"] - 1),
            "oldPunder": lambda s: 100 * (1 - ann_all.loc[s, "P_old"] / ann_all.loc[s, "P_mix"]), "oldSDunder": lambda s: 100 * (1 - ann_all.loc[s, "sd_avg_old"] / ann_all.loc[s, "sd_pooled"]),
            "PrhoRedPct": lambda s: 100 * (1 - ann_all.loc[s, "P_emp_rho"] / ann_all.loc[s, "P_emp"])}
for name, (spec, dec) in RANGE_SPECS.items():
    for suffix, grp in GROUPS.items():
        vals = [RELATIVE[name](s) if name in RELATIVE else site_value(spec, s) for s in grp]
        add_range(name + suffix, vals, n=(2 if dec == "int" else dec), as_int=(dec == "int"))
add_range("bmdDevEAll", [100 * (bmd_same[s].ratio_era5 - 1) for s in BMD_SITES], as_int=True)
add_range("bmdAbsDevEOpen", [abs(100 * (bmd_same[s].ratio_era5 - 1)) for s in BMD_SITES if s != "Sylhet"], as_int=True)
add_range("bmdCorrEOpen", [bmd_same[s].r_era5 for s in BMD_SITES if s != "Sylhet"], 2)
add_macro("PRabsMax", max(abs(RELATIVE["PRdev"](s)) for s in DISTRICTS), as_int=True)
add_macro("nHours", N_HOURS, as_int=True); macros["nHoursFmt"] = f"{N_HOURS:,}"; macros["nSiteHours"] = f"{N_HOURS * len(DISTRICTS):,}"
macros["nMonths"] = str(N_MONTHS); macros["yearStart"], macros["yearEnd"] = str(YEARS[0]), str(YEARS[1]); macros["nYears"] = str(YEARS[1] - YEARS[0] + 1)
macros["nBmdStations"] = str(len(bmd)); macros["nRawFiles"] = str(len(manifest["files"])); macros["retrievedDate"] = site_meta["Rajshahi"]["era5_retrieved"]
key["_global"] = dict(ranking_by_P100=list(ann_all.sort_values("P_emp100", ascending=False).index), ranking_by_P10=list(ann_all.sort_values("P_emp", ascending=False).index),
                      ranking_by_mean=list(ann_all.sort_values("mean_h", ascending=False).index), years=YEARS, n_hours_per_site=N_HOURS, turbine=TURBINE, alpha_ref=ALPHA_REF, rho_std=RHO_STD,
                      sources=SOURCES, software=dict(python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__, scipy=__import__("scipy").__version__, matplotlib=matplotlib.__version__))
with open(DIR_RES / "key_numbers.json", "w", encoding="utf-8") as fh:
    json.dump(key, fh, indent=2, default=str)
lines = ["% Auto-generated by public_data_wind_pipeline.py -- do not edit by hand.", f"% Generated {date.today()}.", ""]
for name, val in macros.items():
    assert name.isalpha(), name
    lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
(DIR_TAB / "numbers.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"{len(macros)} LaTeX macros written; ranking by 100 m power density: {key['_global']['ranking_by_P100']}")
print("Done.")
