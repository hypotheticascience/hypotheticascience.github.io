# The Sun vanished: simulation code

This is the code behind Hypothetica's episode about the Sun vanishing, and behind the [simulator](https://hypotheticascience.github.io/sun-vanished/).

**It is a simplified model, not a forecast.** It has not been peer reviewed or compared with a full climate model.

## Files

- `cooling.py`: how fast land, air and sea cool over 100 days
- `cooling_deepsoil.py`: the same model with warmer deep soil, used for the simulator's underground option
- `path.py`: where Earth and the other planets go without the Sun's gravity
- `path_xy.py`: planet positions for drawing the orbits
- `NUMBERS.md`: the results in plain tables
- `data/`: the output of our own runs

## Run it

```
pip install numpy astropy rebound
python cooling.py cooling.json
python cooling.py cooling_tau0.5.json 0.5
python cooling.py cooling_tau2.json 2
python path.py path.json
```

The second number for `cooling.py` changes how fast heat moves between regions. We ran 0.5, 1 and 2 to get the ranges.

## What it leaves out

Clouds, snowfall, storms, day-to-day weather and ocean currents. Each region is a single column of air over ground or water. Values such as the heat exchange between regions are our own estimates, which is why we show ranges.

## What we used and checked

- Starting temperatures: [NOAA](https://www.ncei.noaa.gov/access/monitoring/global/) 20th-century averages. City starting values are rounded December estimates.
- Earth's speed: [NASA's Earth fact sheet](https://nssdc.gsfc.nasa.gov/planetary/factsheet/earthfact.html) gives a maximum of 30.29 km/s. Our run gives 30.3 km/s.
- Planet starting positions: astropy's built-in ephemeris. We did not check them against JPL Horizons.
- Time to freeze: [David Stevenson at Caltech](https://experts.caltech.edu/news/caltech-question-month-if-sun-ceased-exist-right-now-how-long-would-mankind-survive-would) describes days to a week. In our run the land average freezes on Day 2, but the ocean keeps the whole-surface average above freezing until about Day 56.
- Sea ice: our 1.24 m by Day 100 is inside the 0.3 to 2 m that [NSIDC](https://nsidc.org/learn/cryosphere-glossary/first-year-ice) gives for first-year ice.
- Soil heat capacity: [Oklahoma State University](https://open.library.okstate.edu/rainorshine/chapter/13-2-soil-thermal-properties/). Ocean mixed layer: [de Boyer Montégut et al. 2004](https://data-ww3.ifremer.fr/BIB/deBoyerMontegut_etalJGR2004.pdf).

The code was written with AI assistance.
