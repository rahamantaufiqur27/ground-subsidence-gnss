# Methods note

What the code computes, step by step, with the constants it uses and where they
live. It covers `src/subsidence/velocity.py`, `src/subsidence/data.py` and the
summary definitions in `experiments/run_all.py`. Results are in the README.

## 1. Input

`data.parse_series` reads one station's `tenv3` file and returns `year`
(decimal year), `up_m` (height in metres, the sum of the integer part `u0(m)`
and the fractional part `____up(m)`) and `sigma_m` (column `sig_u(m)`), sorted
by `year`. Only the vertical component is read. No estimator uses `sigma_m`:
every day has equal weight.

## 2. Robust rate: `velocity.midas_rate`

Notation: `t_i` is the decimal year of sample `i`, `h_i` its height in metres,
`s` the pair separation in years (default 1.0), `tau` the pairing tolerance.

1. **Clean and sort.** Samples with a non-finite `t` or `h` are dropped and the
   rest are sorted by `t`.
2. **Pair** (`velocity.year_pairs`). For each sample `i`, `j` is the first
   sample with `t_j >= t_i + s - tau`. The pair is kept if
   `|t_j - (t_i + s)| <= tau`. Each sample is paired forward at most once.
   `tau = PAIR_TOLERANCE_YEARS = 0.001` (module constant, about a third of a
   day). `year_pairs` assumes its input is already sorted.
3. **Minimum data.** With fewer than 30 pairs the function returns `None`
   (literal in `midas_rate`).
4. **Slopes**, in mm/yr: `v = (h_j - h_i) / (t_j - t_i) * 1000`.
5. **First pass.** `m1 = median(v)` and `s1 = MAD_TO_SIGMA * median(|v - m1|)`,
   with `MAD_TO_SIGMA = 1.4826` (module constant; it scales a median absolute
   deviation to a robust standard deviation).
6. **Trim.** Slopes with `|v - m1| <= 2.0 * s1` are kept. If `s1` is zero, all
   slopes are kept.
7. **Second pass.** `rate = median(kept)` and
   `s2 = MAD_TO_SIGMA * median(|kept - rate|)`.
8. **Uncertainty.** With `N` the number of kept slopes and
   `N_eff = max(N / 4, 1)`: `sigma = 3.0 * 1.2533 * s2 / sqrt(N_eff)`.
   As the comment in `midas_rate` states: the division by four accounts for
   overlapping pairs not being independent, 1.2533 is the ratio of the standard
   error of a median to that of a mean, and 3.0 is the empirical scaling from
   Blewitt et al. (2016), the method reference given in the README.

The result is a `Rate` with `rate_mm_yr`, `sigma_mm_yr`, `pairs` (the number of
kept slopes, `N`), `span_years` (last minus first `t` after cleaning) and
`outlier_share` (the share of slopes removed in step 6, not the share of days).
`Rate.significant` is true when `|rate_mm_yr| > 2.0 * sigma_mm_yr`, described
in the code as roughly the 95 percent level.

Why pairs one year apart: a signal that repeats with a period of exactly one
year has the same value at both ends of a pair and drops out of `h_j - h_i`. A
step changes only the pairs whose two days lie on opposite sides of it.

## 3. Comparison rate: `velocity.least_squares_rate`

A degree-one `numpy.polyfit` of height against time over the finite samples,
slope converted to mm/yr. It has no terms for the annual cycle, steps or
outliers; it shows how far a plain fit departs from the robust rate.

## 4. Change over time: `velocity.windowed_rates`

With `W = window_years` (default 5.0), `t_0` the first and `t_end` the last
`year` in the series:

- If `t_end - t_0 < 2 * W` the function returns `None`, so the two windows
  never overlap.
- Early window: `year <= t_0 + W`. Late window: `year >= t_end - W`.
- `midas_rate` runs on each window; if either returns `None`, so does this
  function.
- `change = late - early`, `change_sigma = sqrt(sigma_early^2 + sigma_late^2)`,
  and `change_significant` is true when `|change| > 2.0 * change_sigma`.

The first and last rows are read as the start and end of the record, so the
series must already be sorted by `year` (as `parse_series` returns it).

## 5. Classification and station table

`velocity.classify`, with `threshold_mm_yr = 2.0` (default argument): a rate is
`stable` if it is not significant or if `|rate| < 2.0` mm/yr; otherwise
`subsiding` when negative and `rising` when positive. A fast rate with a large
uncertainty is therefore labelled `stable`.

`velocity.station_table` gives one row per station for which `midas_rate`
returns a value; other stations are skipped. `total_change_mm` is
`rate_mm_yr * span_years`: the fitted rate extended over the record, not a
measured difference between the first and last heights. The windowed columns
are filled only where `windowed_rates` returns a result.

## 6. Station selection and download: `data.py`

- Sources (module constants `HOLDINGS_URL`, `SERIES_URL`, `MIDAS_URL`): the
  station list, daily positions in the IGS20 frame, and the laboratory's
  published rates in `midas.IGS14.txt` (IGS14 frame).
- `parse_holdings` skips the header line and lines with fewer than 11 fields,
  converts longitudes above 180 to the range -180 to 180, and sets `years` to
  the days between first and last date divided by 365.25.
- `select_stations` keeps stations inside a box (bounds inclusive) with
  `years >= min_years` (default 8.0) and `days >= min_days` (default 2000),
  longest records first. The default box is `HOUSTON`: latitude 28.9 to 30.6,
  longitude -96.3 to -94.3. The command line exposes `--min-years` only.
- `parse_midas` skips lines with fewer than 14 fields and converts the vertical
  rate and its uncertainty from m/yr to mm/yr.
- `_get` tries a download up to 4 times with a 180 second timeout, waiting 5,
  10, 15 and 20 seconds after successive failures, then raises `RuntimeError`.
- The `load_*` functions cache under `cache_dir` (default `data`). A cached
  file is used whenever it exists and is never refreshed, so results reflect
  the date of the first download.
- `synthetic_series` builds a daily record with a known trend, a one-year
  sine, normal noise, an optional mid-record step and optional outliers
  (standard deviation 80 mm). It is for tests and examples, not real data.

## 7. Summary definitions: `experiments/run_all.py`

- Comparison with the published rates, over stations present in both tables:
  correlation, median of `|this - NGL|`, share with `|this - NGL| <= 1.0`
  mm/yr, median of `this - NGL`, and the median ratio of uncertainties.
- "Slowed significantly": `change_significant`, `change_mm_yr > 0` and
  `early_mm_yr < 0`. "Moving downward significantly faster":
  `change_significant` and `change_mm_yr < 0`, whatever the early rate's sign.
- Least squares against robust: the median of
  `|least_squares_mm_yr - rate_mm_yr|` and the count above 2 mm/yr.

## 8. Assumptions and known failure modes

- **Steady motion.** One rate per record assumes a constant rate.
  `windowed_rates` flags a difference between the two ends of a record but
  does not model it, and says nothing about the years between the windows.
- **Annual signal.** The cancellation holds for a signal that repeats exactly
  from one year to the next. Anything else stays in the pair differences.
- **Steps.** The median ignores the pairs that straddle a step while they are
  a minority. In a record of `T` years the pairs start over about `T - 1`
  years, so one step touches a share of about `1 / (T - 1)` of them: more in
  short records and in the five-year windows, and several steps add up.
- **Gaps.** A day forms a pair only if a sample exists one year later within
  `tau`. Gaps reduce the number of pairs; below 30 there is no rate.
- **Uncertainty.** The value is approximate. The factors 4 and 3.0 in step 8
  are fixed, not estimated from each record. If the second-pass scatter is
  zero the uncertainty is zero and any non-zero rate counts as significant.
- **Change significance.** `change_sigma` combines the two window
  uncertainties as if they were independent.
- **Reference frames.** The daily positions are in IGS20 and the published
  comparison rates in IGS14, computed over different record lengths, so exact
  agreement is not expected.
