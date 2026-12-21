"""Robust vertical rates from daily GNSS positions.

A station's height record has a slow trend (the quantity of interest), an
annual cycle (water loading, thermal effects), occasional steps (equipment
changes, earthquakes) and outliers. Fitting a straight line by least squares
lets all three of those bias the trend.

The estimator here follows the MIDAS approach (Blewitt, Kreemer, Hammond and
Gazeaux, 2016, *J. Geophys. Res. Solid Earth*, 121): take every pair of days
one year apart, compute the slope of each pair, and use the median.

- A one-year separation cancels the annual cycle exactly.
- A step contaminates only the pairs that straddle it, which are a minority
  the median ignores.
- Outliers are discarded by a second pass that drops slopes more than two
  robust standard deviations from the first median.

The uncertainty is the scatter of the retained slopes, scaled for the fact
that overlapping pairs are not independent, following the same paper.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

MAD_TO_SIGMA = 1.4826
PAIR_TOLERANCE_YEARS = 0.001          # about a third of a day


@dataclass
class Rate:
    rate_mm_yr: float
    sigma_mm_yr: float
    pairs: int
    span_years: float
    outlier_share: float

    @property
    def significant(self) -> bool:
        """Rate distinguishable from zero at roughly the 95 percent level."""
        return abs(self.rate_mm_yr) > 2.0 * self.sigma_mm_yr


def year_pairs(years: np.ndarray, separation: float = 1.0,
               tolerance: float = PAIR_TOLERANCE_YEARS) -> tuple[np.ndarray, np.ndarray]:
    """Indices (i, j) of samples about ``separation`` years apart; each day pairs forward once."""
    years = np.asarray(years, dtype=float)
    target = years + separation
    j = np.searchsorted(years, target - tolerance)
    valid = j < len(years)
    i = np.flatnonzero(valid)
    j = j[valid]
    close = np.abs(years[j] - target[i]) <= tolerance
    return i[close], j[close]


def midas_rate(years, values_m, separation: float = 1.0) -> Rate | None:
    """Median-of-yearly-pairs rate in mm/yr, or None if there are too few pairs."""
    years = np.asarray(years, dtype=float)
    values = np.asarray(values_m, dtype=float)
    keep = np.isfinite(years) & np.isfinite(values)
    years, values = years[keep], values[keep]
    order = np.argsort(years)
    years, values = years[order], values[order]
    i, j = year_pairs(years, separation)
    if len(i) < 30:
        return None
    slopes = (values[j] - values[i]) / (years[j] - years[i]) * 1000.0     # mm/yr
    median = np.median(slopes)
    sigma = MAD_TO_SIGMA * np.median(np.abs(slopes - median))
    inside = np.abs(slopes - median) <= 2.0 * sigma if sigma > 0 else np.ones(len(slopes), bool)
    kept = slopes[inside]
    rate = float(np.median(kept))
    sigma = MAD_TO_SIGMA * float(np.median(np.abs(kept - rate)))
    # Each day contributes to about four overlapping pairs' worth of information, and the
    # standard error of a median is 1.2533 times that of a mean; the factor of three is the
    # paper's empirical scaling to realistic uncertainties.
    effective = max(len(kept) / 4.0, 1.0)
    uncertainty = 3.0 * 1.2533 * sigma / np.sqrt(effective)
    return Rate(rate, float(uncertainty), int(len(kept)), float(years[-1] - years[0]),
                float(1.0 - inside.mean()))


def least_squares_rate(years, values_m) -> float:
    """Ordinary straight-line fit in mm/yr, for comparison with the robust rate."""
    years = np.asarray(years, dtype=float)
    values = np.asarray(values_m, dtype=float)
    keep = np.isfinite(years) & np.isfinite(values)
    return float(np.polyfit(years[keep], values[keep], 1)[0] * 1000.0)


def windowed_rates(series: pd.DataFrame, window_years: float = 5.0) -> dict | None:
    """Rate over the first and the last ``window_years`` of a record, and the change.

    Returns None unless the record is long enough for two windows that do not overlap.
    """
    t = series["year"].to_numpy()
    if t[-1] - t[0] < 2 * window_years:
        return None
    early = series[series["year"] <= t[0] + window_years]
    late = series[series["year"] >= t[-1] - window_years]
    a = midas_rate(early["year"], early["up_m"])
    b = midas_rate(late["year"], late["up_m"])
    if a is None or b is None:
        return None
    change = b.rate_mm_yr - a.rate_mm_yr
    sigma = float(np.hypot(a.sigma_mm_yr, b.sigma_mm_yr))
    return {"early_mm_yr": a.rate_mm_yr, "late_mm_yr": b.rate_mm_yr, "change_mm_yr": change,
            "change_sigma_mm_yr": sigma, "change_significant": abs(change) > 2.0 * sigma}


def classify(rate: Rate, threshold_mm_yr: float = 2.0) -> str:
    """'subsiding', 'rising' or 'stable': beyond the threshold and statistically significant."""
    if not rate.significant or abs(rate.rate_mm_yr) < threshold_mm_yr:
        return "stable"
    return "subsiding" if rate.rate_mm_yr < 0 else "rising"


def station_table(stations: pd.DataFrame, loader, window_years: float = 5.0) -> pd.DataFrame:
    """Rates for every station in ``stations``; ``loader(code)`` returns its series."""
    rows = []
    for record in stations.itertuples(index=False):
        series = loader(record.station)
        rate = midas_rate(series["year"], series["up_m"])
        if rate is None:
            continue
        row = {"station": record.station, "latitude": record.latitude, "longitude": record.longitude,
               "first_year": float(series["year"].iloc[0]), "last_year": float(series["year"].iloc[-1]),
               "days": int(len(series)), "rate_mm_yr": rate.rate_mm_yr,
               "sigma_mm_yr": rate.sigma_mm_yr, "outlier_share": rate.outlier_share,
               "least_squares_mm_yr": least_squares_rate(series["year"], series["up_m"]),
               "class": classify(rate),
               "total_change_mm": rate.rate_mm_yr * rate.span_years}
        windows = windowed_rates(series, window_years)
        if windows:
            row.update(windows)
        rows.append(row)
    return pd.DataFrame(rows)
