# Code and sources: Yellowstone, run or stay

This is the simulation behind Hypothetica's Episode 2 and the [run or stay page](../).

**What it does.** It follows volcanic ash grains of seven sizes through real winds, from an eruption at 7 AM Denver summer time (13:00 UTC) on each of 1,056 days. It then drives a car 530 km from Denver to a farm near Hays, Kansas, and checks whether ash reaches the road first.

**Caught** means at least 1 mm of ash on the road before the car reaches the farm.

| Leaves at | Hours after the eruption | Caught |
|---|---|---|
| 9 AM | 2 | 2% |
| 11 AM | 4 | 13% |
| 1 PM | 6 | 28% |
| 3 PM | 8 | 41% |
| 5 PM | 10 | 54% |
| 7 PM | 12 | 59% |

Denver ends up with 10 cm of ash or more on 67% of the days.

## Main assumptions

- Eruption: 330 km³ of dense rock over three days, following one of the cases in Mastin and others (2014).
- Car: 100 km/h on a clear road, 55 km/h from 0.1 mm of ash, 30 km/h from 1 mm.
- Ash depth assumes loose ash at 1,000 kg per cubic metre.

## Limits

- No rain, no turbulence, no up or down winds, and a simplified umbrella cloud. Its constants were not re-checked against the full paper.
- West of the Rockies our depths don't match the USGS study (Portland is too low), so we don't show them.
- No traffic jams and no breakdowns.
- This is not a forecast. Yellowstone isn't about to do this.

## Sources

- Winds: ERA5 reanalysis (ECMWF, Copernicus), 6-hourly, December 2018 to November 2021, from Google's public copy.
- Eruption cases: [Mastin and others, 2014](https://pubs.usgs.gov/publication/70193627)
- Roads: [USGS, more than 1 mm of ash may cover road markings](https://volcanoes.usgs.gov/volcanic_ash/roads_highways.html)
- Roofs: [USGS, weak, long, low roofs may fail at around 100 mm or less](https://volcanoes.usgs.gov/volcanic_ash/roof_loading.html)
- What ash is: [USGS Fact Sheet 027-00](https://pubs.usgs.gov/fs/fs027-00/)

To run it: `download_winds.py`, then `sim.py 3 0 4 6000 d0` (and parts 1 to 3), then `analyse.py`.
