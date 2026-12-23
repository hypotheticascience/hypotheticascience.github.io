# Results: the Sun vanishes, the next 100 days

Start: 22 December 2026, 16:00 UTC. The Sun's light and gravity both disappear. Every number here is **modelled** unless it says measured.

## Temperatures

Central run. Brackets show the range when heat moves between regions half as fast or twice as fast.

| Average | Day 1 | Day 7 | Day 30 | Day 100 |
|---|---|---|---|---|
| Whole surface | 11.8 °C | 8.2 °C | 2.2 °C (0 to 4) | −1.9 °C (−5 to +1) |
| Land surface | 1.4 °C | −9.8 °C | −24 °C (−31 to −17) | −30 °C (−42 to −22) |
| Air over land | 6.4 °C | −3.8 °C | −16 °C | −20 °C (−31 to −11) |
| Sea surface | 16.1 °C | 15.5 °C | 13.0 °C | 9.7 °C |

Starting averages: 13.9 °C overall, 8.5 °C land, 16.1 °C sea (measured, NOAA 20th-century means).

| City air | Day 7 | Day 30 | Day 100 |
|---|---|---|---|
| Reykjavik | −0.5 °C | −2.8 °C | −4.6 °C (−8 to −2) |
| Singapore | 10 °C | 5 °C | 1 °C (−1 to 1) |
| Chicago | −9 °C | −24 °C | −29 °C (−44 to −17) |
| Antarctic plateau | −35 °C | −46 °C | −56 °C (−74 to −37) |

- The land average drops below freezing on Day 2. The whole-surface average does so around Day 56, anywhere from Day 31 to after Day 100 across the range.
- Polar sea ice: 8 cm by Day 7, 47 cm by Day 30, 1.24 m by Day 100.
- The open ocean has no ice by Day 100. Cooled water sinks and warmer water rises, so the mixed layer deepens from 60 m to 214 m. The tropical sea is still 17 °C.

## Earth's path

- Earth leaves in a nearly straight line at 30.3 km/s and covers 261 million km in 100 days.
- It heads for the Virgo and Leo border, about 3 degrees from the star Zavijava.
- On Day 67 it is farther from where the Sun was than Mars's orbit.
- Mars passes closest, 59 million km away, around Day 99.
- The Moon stays with Earth.

## Robustness check

`cooling.py` starts the soil at one temperature from top to bottom. `cooling_deepsoil.py` starts it at the local yearly average deeper down. City air changes by less than 0.3 °C.
