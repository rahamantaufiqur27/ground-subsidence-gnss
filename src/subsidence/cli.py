"""Command line interface.

    subsidence station TXLI
    subsidence region --lat 28.9 30.6 --lon -96.3 -94.3
"""

from __future__ import annotations

import argparse

from . import data, velocity


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="subsidence", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", default="data", help="folder for downloaded station records")
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("station", help="vertical rate of one station")
    one.add_argument("code", help="four-character station code, e.g. TXLI")
    region = sub.add_parser("region", help="rates for every long-record station in a box")
    region.add_argument("--lat", type=float, nargs=2, default=[data.HOUSTON["lat_min"], data.HOUSTON["lat_max"]])
    region.add_argument("--lon", type=float, nargs=2, default=[data.HOUSTON["lon_min"], data.HOUSTON["lon_max"]])
    region.add_argument("--min-years", type=float, default=8.0)

    args = parser.parse_args(argv)
    if args.command == "station":
        series = data.load_series(args.code.upper(), args.cache)
        rate = velocity.midas_rate(series["year"], series["up_m"])
        if rate is None:
            raise SystemExit("record too short for a rate")
        print(f"{args.code.upper()}: {rate.rate_mm_yr:+.2f} ± {rate.sigma_mm_yr:.2f} mm/yr over "
              f"{rate.span_years:.1f} years ({velocity.classify(rate)}); "
              f"total {rate.rate_mm_yr * rate.span_years:+.0f} mm")
        windows = velocity.windowed_rates(series)
        if windows:
            print(f"first five years {windows['early_mm_yr']:+.2f}, last five years "
                  f"{windows['late_mm_yr']:+.2f} mm/yr")
        return 0
    box = {"lat_min": min(args.lat), "lat_max": max(args.lat),
           "lon_min": min(args.lon), "lon_max": max(args.lon)}
    stations = data.select_stations(data.load_holdings(args.cache), box, args.min_years)
    table = velocity.station_table(stations, lambda code: data.load_series(code, args.cache))
    columns = ["station", "latitude", "longitude", "rate_mm_yr", "sigma_mm_yr", "class", "total_change_mm"]
    print(table.sort_values("rate_mm_yr")[columns]
          .to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
