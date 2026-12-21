"""Daily GNSS station positions from the Nevada Geodetic Laboratory (NGL).

NGL processes data from more than twenty thousand continuously operating GNSS
stations worldwide and publishes the daily positions openly:
http://geodesy.unr.edu  (Blewitt, Hammond and Kreemer, 2018, Eos, 99).

Three products are used:

DataHoldings.txt   every station with its coordinates and record length
*.tenv3            one station's daily east, north and up positions
midas.IGS14.txt    NGL's own velocity for every station, for comparison
"""

from __future__ import annotations

import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BASE = "https://geodesy.unr.edu"
HOLDINGS_URL = BASE + "/NGLStationPages/DataHoldings.txt"
SERIES_URL = BASE + "/gps_timeseries/IGS20/tenv3/IGS20/{station}.tenv3"
MIDAS_URL = BASE + "/velocities/midas.IGS14.txt"

# Houston-Galveston region, Texas: one of the best-documented subsidence areas in the U.S.
HOUSTON = {"lat_min": 28.9, "lat_max": 30.6, "lon_min": -96.3, "lon_max": -94.3}


def _get(url: str, retries: int = 4) -> requests.Response:
    last = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=180, headers={"User-Agent": "subsidence/0.1 (research)"})
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            last = exc
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"download failed: {url}: {last}")


def _cached(url: str, path: Path) -> str:
    if path.exists():
        return path.read_text(encoding="utf-8", errors="replace")
    text = _get(url).text
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return text


def parse_holdings(text: str) -> pd.DataFrame:
    """Station list: code, latitude, longitude (degrees east, -180 to 180), record span."""
    rows = []
    for line in text.splitlines()[1:]:
        parts = line.split()
        if len(parts) < 11:
            continue
        lon = float(parts[2])
        rows.append((parts[0], float(parts[1]), lon - 360.0 if lon > 180.0 else lon,
                     parts[7], parts[8], int(parts[10])))
    frame = pd.DataFrame(rows, columns=["station", "latitude", "longitude", "first", "last", "days"])
    frame["first"] = pd.to_datetime(frame["first"], errors="coerce")
    frame["last"] = pd.to_datetime(frame["last"], errors="coerce")
    frame["years"] = (frame["last"] - frame["first"]).dt.days / 365.25
    return frame.dropna(subset=["first", "last"]).reset_index(drop=True)


def select_stations(holdings: pd.DataFrame, box: dict = HOUSTON, min_years: float = 8.0,
                    min_days: int = 2000, limit: int | None = None) -> pd.DataFrame:
    """Stations inside a box with a long enough record, longest records first."""
    inside = holdings[holdings["latitude"].between(box["lat_min"], box["lat_max"])
                      & holdings["longitude"].between(box["lon_min"], box["lon_max"])
                      & (holdings["years"] >= min_years) & (holdings["days"] >= min_days)]
    inside = inside.sort_values("days", ascending=False)
    return (inside.head(limit) if limit else inside).reset_index(drop=True)


def parse_series(text: str) -> pd.DataFrame:
    """One station's tenv3 file -> decimal year and up position in metres."""
    frame = pd.read_csv(io.StringIO(text), sep=r"\s+", usecols=["yyyy.yyyy", "u0(m)", "____up(m)", "sig_u(m)"])
    return pd.DataFrame({
        "year": frame["yyyy.yyyy"].astype(float),
        "up_m": frame["u0(m)"].astype(float) + frame["____up(m)"].astype(float),
        "sigma_m": frame["sig_u(m)"].astype(float),
    }).sort_values("year").reset_index(drop=True)


def load_series(station: str, cache_dir: str | Path = "data") -> pd.DataFrame:
    """Vertical series for one station, cached as a small CSV."""
    path = Path(cache_dir) / "series" / f"{station}.csv"
    if path.exists():
        return pd.read_csv(path)
    series = parse_series(_get(SERIES_URL.format(station=station)).text)
    path.parent.mkdir(parents=True, exist_ok=True)
    series.to_csv(path, index=False, float_format="%.6f")
    return series


def load_holdings(cache_dir: str | Path = "data") -> pd.DataFrame:
    return parse_holdings(_cached(HOLDINGS_URL, Path(cache_dir) / "DataHoldings.txt"))


def parse_midas(text: str) -> pd.DataFrame:
    """NGL's published MIDAS velocities: vertical rate and uncertainty in mm/yr."""
    rows = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) < 14:
            continue
        rows.append((parts[0], float(parts[10]) * 1000.0, float(parts[13]) * 1000.0, float(parts[4])))
    return pd.DataFrame(rows, columns=["station", "ngl_up_mm_yr", "ngl_sigma_mm_yr", "ngl_years"])


def load_midas(cache_dir: str | Path = "data") -> pd.DataFrame:
    return parse_midas(_cached(MIDAS_URL, Path(cache_dir) / "midas.IGS14.txt"))


def synthetic_series(rate_mm_yr: float = -8.0, years: float = 12.0, seasonal_mm: float = 4.0,
                     noise_mm: float = 5.0, step_mm: float = 0.0, outlier_share: float = 0.0,
                     seed: int = 0) -> pd.DataFrame:
    """A daily vertical series with known rate, for tests (not real data)."""
    rng = np.random.default_rng(seed)
    t = 2010.0 + np.arange(int(years * 365.25)) / 365.25
    up = (rate_mm_yr * (t - t[0]) + seasonal_mm * np.sin(2 * np.pi * t)
          + rng.normal(0, noise_mm, len(t)))
    up[len(t) // 2:] += step_mm
    bad = rng.random(len(t)) < outlier_share
    up[bad] += rng.normal(0, 80.0, bad.sum())
    return pd.DataFrame({"year": t, "up_m": up / 1000.0, "sigma_m": noise_mm / 1000.0})
