# Changelog

All notable changes to this project are recorded in this file. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `examples/quickstart.py`: an offline example that estimates rates from
  synthetic station records with known answers.
- `tests/test_examples.py`: a test that runs the example and checks that it
  prints output.
- `docs/METHODS.md`: a methods note covering each computation step, its
  constants, assumptions and known failure modes.
- `CHANGELOG.md`: this file.
- A "More" section in the README linking to the three files above.

## [0.1.0] - 2026-12-20

Initial release.

### Added

- `subsidence.velocity`: median-of-yearly-pairs vertical rate with its
  uncertainty (`midas_rate`), a least-squares rate for comparison, rates over
  the first and last five years of a record (`windowed_rates`), classification
  into subsiding, stable or rising, and a per-station table.
- `subsidence.data`: download, caching and parsing of the Nevada Geodetic
  Laboratory station list, daily `tenv3` position series and published MIDAS
  rates; station selection by latitude and longitude box and record length;
  a synthetic series generator for tests.
- `subsidence` command line interface with `station` and `region` subcommands.
- `experiments/run_all.py`, which reproduces the Houston-Galveston results,
  with its outputs in `results/` and `docs/figures/`.
- Offline test suite and a GitHub Actions workflow that runs it on Python 3.10
  and 3.12.
