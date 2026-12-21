# Ground subsidence from GNSS

[![tests](../../actions/workflows/tests.yml/badge.svg)](../../actions/workflows/tests.yml)

Vertical land motion measured from public GNSS station records: a robust rate
for every station, its uncertainty, and whether the rate has changed over
time. The estimator is checked against the rates published by the laboratory
that produces the data.

Satellite radar (InSAR) maps subsidence over whole regions, but every InSAR
map is relative and has to be tied to points whose motion is known
independently. Continuous GNSS stations are those points. This project
produces the station rates an InSAR subsidence study needs for calibration
and validation.

## Method

A station's height record has a trend, an annual cycle, occasional steps from
equipment changes, and outliers. A straight-line fit is biased by all three of
the last. The estimator follows the MIDAS approach (Blewitt et al., 2016):
compute the slope between every pair of days one year apart, take the median,
drop slopes more than two robust standard deviations away, and take the median
again.

- Pairs one year apart cancel the annual cycle.
- A step spoils only the pairs that straddle it, a minority the median ignores.
- The scatter of the retained slopes gives the uncertainty.

Details are in [`velocity.py`](src/subsidence/velocity.py).

## Results: Houston-Galveston, Texas

All 94 stations in the region with at least eight years and 2,000 days of daily positions,
from the Nevada Geodetic Laboratory archive (records to late 2026).
Reproduce with `python experiments/run_all.py`.

![Houston subsidence](docs/figures/houston_subsidence.png)

| | |
|---|---|
| Stations | 94 |
| Median record length | 12.4 years |
| Subsiding (faster than 2 mm/yr and statistically significant) | 74 |
| Stable | 20 |
| Rising | 0 |
| Median rate | −3.9 mm/yr |
| Sinking faster than 5 mm/yr | 41 |
| Sinking faster than 10 mm/yr | 15 |
| Fastest | −19.8 ± 0.9 mm/yr (station MRHK, west of Houston) |
| Median uncertainty | 1.0 mm/yr |

The fastest station has dropped about 25 cm since 2014 at its fitted rate. The sinking is
concentrated to the west and north of the city; stations toward the coast and
to the east are close to stable (left panel).

### Check against the laboratory's own rates

The Nevada Geodetic Laboratory publishes its own MIDAS rate for every station.
For the same 94 stations:

| | |
|---|---|
| Correlation | 0.987 |
| Median absolute difference | 0.56 mm/yr |
| Within 1 mm/yr | 84% of stations |
| Median difference (this code minus NGL) | +0.27 mm/yr |
| Median ratio of uncertainties (this code / NGL) | 1.19 |

The agreement is close but not exact, and two differences are expected. The
daily positions used here are in the IGS20 reference frame while the published
rates available are in IGS14, and the two were computed over different record
lengths. The remaining gap is within the stated uncertainty for most stations.

### Has it changed?

For the 78 stations with records long enough to compare their first and last
five years:

| | |
|---|---|
| Median rate, first five years | −4.6 mm/yr |
| Median rate, last five years | −4.6 mm/yr |
| Stations where sinking slowed significantly | 3 |
| Stations moving downward significantly faster | 10 |

Taken together the region is sinking as fast as it was. More stations have
sped up than slowed down.

### Why not a straight-line fit?

The ordinary least-squares rate differs from the robust rate by a median of
0.4 mm/yr, and by more than 2 mm/yr at 8 of the 94 stations. At those stations
a step or a run of outliers would have been read as ground motion.

## Use

```bash
pip install -e ".[dev]"
pytest                                   # 15 tests, offline
python experiments/run_all.py            # downloads the station records, reproduces the above

subsidence station TXLI
subsidence region --lat 28.9 30.6 --lon -96.3 -94.3 --min-years 8
```

`subsidence region` works for any latitude and longitude box in the world;
the archive holds more than 23,000 stations.

## Limitations

- **Points, not a surface.** A station describes the ground it stands on.
  Turning 94 points into a map is the job of InSAR or of interpolation with
  its own error model; neither is done here.
- **A monument can move for local reasons.** Some stations are on buildings.
  Thermal expansion and settlement of the structure appear as ground motion.
- **One rate per record** assumes steady motion. The first-and-last comparison
  flags stations where that fails, but does not model the change.
- **Uncertainties are approximate.** They follow the published scaling and run
  about 19 percent larger than the laboratory's.
- **No attribution.** The analysis measures how fast the ground is moving, and
  says nothing about why.

## Data source and method reference

- Blewitt, G., Hammond, W. C., & Kreemer, C. (2018). Harnessing the GPS data
  explosion for interdisciplinary science. *Eos*, 99.
  Data: Nevada Geodetic Laboratory, <http://geodesy.unr.edu>
- Blewitt, G., Kreemer, C., Hammond, W. C., & Gazeaux, J. (2016). MIDAS robust
  trend estimator for accurate GPS station velocities without step detection.
  *Journal of Geophysical Research: Solid Earth*, 121, 2054–2068.

This project is not affiliated with or endorsed by the Nevada Geodetic
Laboratory.

## Background

The station rates support the InSAR-based subsidence work in:

> Rahaman, T., & Anokye, A. (2022). DinSAR and Remote Sensing Based Predictive
> Modeling of Ground Subsidence Induced by Mineral Extraction. *American
> Journal of Interdisciplinary Studies*, 3(04), 691–729.

> Rahaman, T. (2026). Satellite-Integrated Multi-Hazard Environmental Risk
> Assessment Framework for Mining-Adjacent U.S. Communities Using InSAR and
> GIS. *Journal of Sustainable Development and Policy*, 5(01), 110–135.

## More

- [Methods note](docs/METHODS.md)
- [Runnable example](examples/quickstart.py)
- [Changelog](CHANGELOG.md)

## License

MIT. See [LICENSE](LICENSE).
