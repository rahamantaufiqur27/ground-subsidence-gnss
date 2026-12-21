from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from subsidence import data, velocity

HOLDINGS = """Sta  Lat(deg)   Long(deg) Hgt(m)  X(m)  Y(m)  Z(m)  Dtbeg  Dtend  Dtmod  NumSol StaOrigName
AAAA 29.7000  264.7000  10.0 1.0 2.0 3.0 2005-01-01 2025-01-01 2025-02-01 7000
BBBB 29.8000  -95.2000  12.0 1.0 2.0 3.0 2020-01-01 2025-01-01 2025-02-01 1800
CCCC 45.0000  -93.0000  20.0 1.0 2.0 3.0 2000-01-01 2025-01-01 2025-02-01 9000
"""

TENV3 = """site YYMMMDD yyyy.yyyy __MJD week d reflon _e0(m) __east(m) ____n0(m) _north(m) u0(m) ____up(m) _ant(m) sig_e(m) sig_n(m) sig_u(m) __corr_en __corr_eu __corr_nu _latitude(deg) _longitude(deg) __height(m)
AAAA 05JUL30 2005.5770 53581 1333 6 -94.8 2793 0.621 3326000 0.812 -12 0.345600 0.0000 0.0007 0.0008 0.0031 0.01 0.02 0.03 30.05 -94.77 -11.65
AAAA 05JUL31 2005.5797 53582 1334 0 -94.8 2793 0.622 3326000 0.813 -12 0.344100 0.0000 0.0007 0.0008 0.0030 0.01 0.02 0.03 30.05 -94.77 -11.65
"""


def test_parse_holdings_and_select():
    holdings = data.parse_holdings(HOLDINGS)
    assert list(holdings["station"]) == ["AAAA", "BBBB", "CCCC"]
    assert holdings.loc[0, "longitude"] == pytest.approx(-95.3)      # 264.7 E -> -95.3
    assert holdings.loc[0, "years"] == pytest.approx(20.0, abs=0.01)
    chosen = data.select_stations(holdings)
    assert list(chosen["station"]) == ["AAAA"]                       # B too short, C outside the box


def test_parse_series_adds_integer_and_fractional_height():
    series = data.parse_series(TENV3)
    assert series["up_m"].tolist() == pytest.approx([-11.6544, -11.6559])
    assert series["year"].is_monotonic_increasing
    assert series["sigma_m"].iloc[0] == 0.0031


def test_parse_midas_units():
    line = ("AAAA MIDAS5 2008.2355 2018.7324 10.4969 3190 2968 5171 0.036213 0.058799 -0.001111 "
            "0.000233 0.000262 0.000919 4781.8 -1378706.2 104.8 0.072 0.116 0.072 0.0021 0.0023 "
            "0.0084 1 -12.46 -229.15 104.84")
    table = data.parse_midas(line)
    assert table.loc[0, "ngl_up_mm_yr"] == pytest.approx(-1.111)
    assert table.loc[0, "ngl_sigma_mm_yr"] == pytest.approx(0.919)


def test_year_pairs_are_one_year_apart():
    years = 2010 + np.arange(800) / 365.25
    i, j = velocity.year_pairs(years)
    assert len(i) > 400
    assert np.allclose(years[j] - years[i], 1.0, atol=0.0015)


@pytest.mark.parametrize("true_rate", [-12.0, -3.0, 0.0, 4.0])
def test_recovers_a_known_rate(true_rate):
    series = data.synthetic_series(rate_mm_yr=true_rate, seed=3)
    rate = velocity.midas_rate(series["year"], series["up_m"])
    assert rate.rate_mm_yr == pytest.approx(true_rate, abs=0.3)
    assert abs(rate.rate_mm_yr - true_rate) < 3 * rate.sigma_mm_yr + 0.05


def test_robust_to_a_step_and_to_outliers_where_least_squares_is_not():
    series = data.synthetic_series(rate_mm_yr=-5.0, step_mm=40.0, outlier_share=0.03, seed=5)
    robust = velocity.midas_rate(series["year"], series["up_m"])
    plain = velocity.least_squares_rate(series["year"], series["up_m"])
    assert robust.rate_mm_yr == pytest.approx(-5.0, abs=0.5)
    assert abs(plain - (-5.0)) > 3.0                 # the step drags the straight-line fit
    assert robust.outlier_share > 0.02


def test_seasonal_cycle_does_not_bias_a_short_record():
    series = data.synthetic_series(rate_mm_yr=-2.0, years=3.5, seasonal_mm=15.0, noise_mm=2.0, seed=7)
    rate = velocity.midas_rate(series["year"], series["up_m"])
    assert rate.rate_mm_yr == pytest.approx(-2.0, abs=0.4)


def test_too_little_data_returns_none():
    series = data.synthetic_series(years=1.02)
    assert velocity.midas_rate(series["year"], series["up_m"]) is None


def test_classification_needs_size_and_significance():
    assert velocity.classify(velocity.Rate(-6.0, 0.5, 900, 10, 0.05)) == "subsiding"
    assert velocity.classify(velocity.Rate(3.0, 0.5, 900, 10, 0.05)) == "rising"
    assert velocity.classify(velocity.Rate(-1.0, 0.2, 900, 10, 0.05)) == "stable"     # too small
    assert velocity.classify(velocity.Rate(-6.0, 4.0, 40, 2, 0.05)) == "stable"       # too uncertain


def test_windowed_rates_detect_a_slowdown():
    fast = data.synthetic_series(rate_mm_yr=-20.0, years=7, noise_mm=3.0, seed=1)
    slow = data.synthetic_series(rate_mm_yr=-2.0, years=7, noise_mm=3.0, seed=2)
    slow["year"] += 7.0
    slow["up_m"] += fast["up_m"].iloc[-1] - slow["up_m"].iloc[0]
    series = pd.concat([fast, slow], ignore_index=True)
    windows = velocity.windowed_rates(series, window_years=5.0)
    assert windows["early_mm_yr"] == pytest.approx(-20.0, abs=1.0)
    assert windows["late_mm_yr"] == pytest.approx(-2.0, abs=1.0)
    assert windows["change_mm_yr"] > 15 and windows["change_significant"]
    assert velocity.windowed_rates(fast, window_years=5.0) is None      # record too short


def test_station_table():
    stations = pd.DataFrame({"station": ["S1", "S2"], "latitude": [29.7, 29.9], "longitude": [-95.3, -95.1]})
    store = {"S1": data.synthetic_series(-10.0, seed=1), "S2": data.synthetic_series(0.2, seed=2)}
    table = velocity.station_table(stations, store.__getitem__).set_index("station")
    assert table.loc["S1", "class"] == "subsiding" and table.loc["S2", "class"] == "stable"
    assert table.loc["S1", "total_change_mm"] == pytest.approx(-120, abs=6)
    assert "change_mm_yr" in table.columns
