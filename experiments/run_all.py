"""Reproduce every number and figure in the README.

    python experiments/run_all.py

Downloads the daily records of the long-running GNSS stations around Houston
from the Nevada Geodetic Laboratory on first run (about 1.5 MB each), cached
under data/.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from subsidence import data, velocity

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data"


def main() -> dict:
    stations = data.select_stations(data.load_holdings(CACHE))
    table = velocity.station_table(stations, lambda code: data.load_series(code, CACHE))
    table = table.merge(data.load_midas(CACHE), on="station", how="left")

    both = table.dropna(subset=["ngl_up_mm_yr"])
    difference = both["rate_mm_yr"] - both["ngl_up_mm_yr"]
    changed = table.dropna(subset=["change_mm_yr"])
    slower = changed[changed["change_significant"] & (changed["change_mm_yr"] > 0)
                     & (changed["early_mm_yr"] < 0)]
    faster = changed[changed["change_significant"] & (changed["change_mm_yr"] < 0)]
    gap = (table["least_squares_mm_yr"] - table["rate_mm_yr"]).abs()

    result = {
        "region": data.HOUSTON, "stations": int(len(table)),
        "record_years": {"median": float((table["last_year"] - table["first_year"]).median()),
                         "longest": float((table["last_year"] - table["first_year"]).max())},
        "classes": table["class"].value_counts().to_dict(),
        "rate_mm_yr": {"median": float(table["rate_mm_yr"].median()),
                       "fastest_subsidence": float(table["rate_mm_yr"].min()),
                       "stations_faster_than_5": int((table["rate_mm_yr"] < -5).sum()),
                       "stations_faster_than_10": int((table["rate_mm_yr"] < -10).sum())},
        "median_uncertainty_mm_yr": float(table["sigma_mm_yr"].median()),
        "fastest": (table.nsmallest(8, "rate_mm_yr")
                    [["station", "latitude", "longitude", "rate_mm_yr", "sigma_mm_yr",
                      "total_change_mm", "first_year", "last_year"]].round(2).to_dict("records")),
        "comparison_with_ngl": {
            "stations": int(len(both)),
            "correlation": float(np.corrcoef(both["rate_mm_yr"], both["ngl_up_mm_yr"])[0, 1]),
            "median_absolute_difference_mm_yr": float(difference.abs().median()),
            "share_within_1_mm_yr": float((difference.abs() <= 1.0).mean()),
            "median_difference_mm_yr": float(difference.median()),
            "median_sigma_ratio": float((both["sigma_mm_yr"] / both["ngl_sigma_mm_yr"]).median()),
        },
        "change_over_time": {
            "stations_with_two_windows": int(len(changed)),
            "median_early_mm_yr": float(changed["early_mm_yr"].median()),
            "median_late_mm_yr": float(changed["late_mm_yr"].median()),
            "subsidence_slowed_significantly": int(len(slower)),
            "moved_downward_faster_significantly": int(len(faster)),
        },
        "least_squares_vs_robust": {
            "median_absolute_gap_mm_yr": float(gap.median()),
            "stations_differing_by_more_than_2": int((gap > 2).sum()),
        },
    }

    figures = ROOT / "docs" / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)

    ax = axes[0]
    limit = float(np.ceil(table["rate_mm_yr"].abs().quantile(0.98)))
    points = ax.scatter(table["longitude"], table["latitude"], c=table["rate_mm_yr"], cmap="RdBu",
                        vmin=-limit, vmax=limit, s=46, edgecolor="#333", linewidth=0.4)
    fig.colorbar(points, ax=ax, label="vertical rate (mm/yr)", shrink=0.85)
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title(f"Vertical land motion, {len(table)} stations")
    ax.set_aspect(1.15)

    ax = axes[1]
    ax.errorbar(both["ngl_up_mm_yr"], both["rate_mm_yr"], yerr=both["sigma_mm_yr"], fmt="o",
                markersize=4, color="#1565c0", ecolor="#b0bec5", elinewidth=0.8)
    lo = float(min(both["ngl_up_mm_yr"].min(), both["rate_mm_yr"].min())) - 1
    hi = float(max(both["ngl_up_mm_yr"].max(), both["rate_mm_yr"].max())) + 1
    ax.plot([lo, hi], [lo, hi], color="#9e9e9e", linewidth=1)
    ax.set_xlabel("NGL published rate (mm/yr)")
    ax.set_ylabel("this implementation (mm/yr)")
    ax.set_title("Check against the laboratory's own rates")

    ax = axes[2]
    worst = table.nsmallest(1, "rate_mm_yr").iloc[0]
    series = data.load_series(worst["station"], CACHE)
    height = (series["up_m"] - series["up_m"].iloc[:30].median()) * 1000.0
    ax.plot(series["year"], height, ".", markersize=1.5, color="#90a4ae")
    t = np.array([series["year"].iloc[0], series["year"].iloc[-1]])
    centre_t, centre_h = series["year"].median(), float(np.median(height))
    ax.plot(t, centre_h + worst["rate_mm_yr"] * (t - centre_t), color="#7a1f2b", linewidth=2,
            label=f"{worst['rate_mm_yr']:.1f} ± {worst['sigma_mm_yr']:.1f} mm/yr")
    ax.set_xlabel("Year")
    ax.set_ylabel("height change (mm)")
    ax.set_title(f"Station {worst['station']}: the fastest-sinking record")
    ax.legend(frameon=False)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(figures / "houston_subsidence.png", dpi=150)
    plt.close(fig)

    (ROOT / "results").mkdir(exist_ok=True)
    table.round(4).to_csv(ROOT / "results" / "station_rates.csv", index=False)
    (ROOT / "results" / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
