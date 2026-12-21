"""Quickstart: robust vertical rates from synthetic station height records.

    python examples/quickstart.py

Runs offline in a few seconds. Every record below is synthetic (not real
station data): it is generated with a known rate, so each printed estimate can
be compared with the value that went in.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from subsidence import data, velocity  # noqa: E402

TRUE_RATE = -6.0        # mm/yr, the answer the estimator should recover
STEP = 40.0             # mm, an equipment step half way through the record
OUTLIER_SHARE = 0.03    # share of days replaced by gross errors
SEED = 11


def main() -> None:
    # 1. One record: trend + annual cycle + noise + a step + outliers, fixed seed.
    series = data.synthetic_series(rate_mm_yr=TRUE_RATE, years=12.0, seasonal_mm=4.0,
                                   noise_mm=5.0, step_mm=STEP, outlier_share=OUTLIER_SHARE,
                                   seed=SEED)
    i, _ = velocity.year_pairs(series["year"].to_numpy())
    robust = velocity.midas_rate(series["year"], series["up_m"])
    plain = velocity.least_squares_rate(series["year"], series["up_m"])

    print("Single synthetic record")
    print(f"  days in record            {len(series)}")
    print(f"  pairs one year apart      {len(i)}")
    print(f"  true rate                 {TRUE_RATE:+.2f} mm/yr")
    print(f"  robust rate               {robust.rate_mm_yr:+.2f} +/- {robust.sigma_mm_yr:.2f} mm/yr")
    print(f"  least-squares rate        {plain:+.2f} mm/yr")
    print(f"  share of slopes dropped   {robust.outlier_share:.3f}")
    print(f"  span                      {robust.span_years:.1f} years")
    print(f"  significant               {robust.significant}")
    print(f"  class                     {velocity.classify(robust)}")

    # 2. A record whose rate changes: seven years at -15 mm/yr, then seven at -3 mm/yr.
    fast = data.synthetic_series(rate_mm_yr=-15.0, years=7.0, noise_mm=3.0, seed=SEED + 1)
    slow = data.synthetic_series(rate_mm_yr=-3.0, years=7.0, noise_mm=3.0, seed=SEED + 2)
    slow["year"] += 7.0
    slow["up_m"] += fast["up_m"].iloc[-1] - slow["up_m"].iloc[0]
    windows = velocity.windowed_rates(pd.concat([fast, slow], ignore_index=True), window_years=5.0)

    print("\nRecord with a change of rate (true: -15 then -3 mm/yr)")
    print(f"  first five years          {windows['early_mm_yr']:+.2f} mm/yr")
    print(f"  last five years           {windows['late_mm_yr']:+.2f} mm/yr")
    print(f"  change                    {windows['change_mm_yr']:+.2f} +/- "
          f"{windows['change_sigma_mm_yr']:.2f} mm/yr")
    print(f"  change significant        {windows['change_significant']}")

    # 3. A table for several stations; the loader here returns synthetic records.
    true_rates = {"SYN1": -10.0, "SYN2": -3.0, "SYN3": 0.2}
    stations = pd.DataFrame({"station": list(true_rates), "latitude": [29.7, 29.9, 30.1],
                             "longitude": [-95.3, -95.1, -94.9]})
    store = {code: data.synthetic_series(rate_mm_yr=rate, seed=SEED + 3 + n)
             for n, (code, rate) in enumerate(true_rates.items())}
    table = velocity.station_table(stations, store.__getitem__)
    table.insert(1, "true_mm_yr", [true_rates[code] for code in table["station"]])

    print("\nStation table (synthetic stations)")
    columns = ["station", "true_mm_yr", "rate_mm_yr", "sigma_mm_yr", "least_squares_mm_yr",
               "class", "total_change_mm"]
    print(table[columns].to_string(index=False, float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main()
