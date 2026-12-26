# Data

The originals were downloaded on 24 December 2026 and need no login. The ground
motion at the 54 stations was computed from the recordings. The records of air
pressure and of 16 January 2025 are cut to the hours used, and no value in them
was changed. The tables are extracts from the named sources or were computed
from them. Times are UT.

| File | Content | Source |
|---|---|---|
| `flights.csv` | Lift-off, orbital inclination, stop of the engines in seconds after lift-off, and start of the two records of each flight | [GCAT](https://planet4589.org/space/gcat/), SpaceX and Wikipedia, as described below |
| `stations.csv` | The 54 stations | [EarthScope](https://service.earthscope.org/), networks CU, G, II, IU, IW, N4 and US |
| `ground_motion.npz` | Vertical ground motion at the 54 stations around the 16 flights | computed from channel LHZ and the instrument responses of the same archive |
| `comparison_times.csv` | Score, place and minute of the best source for the 6653 comparison times | computed from the ground motion |
| `source_table.csv` | Table 1 of the paper. The row of Flight 1 is noise, that of Flight 7 the event near the Bahamas. | same |
| `cuba_earthquakes.csv`, `cuba_earthquakes.npz` | Two earthquakes of June 2026 off western Cuba, and the ground motion at the 54 stations | [USGS](https://earthquake.usgs.gov/), and computed like the ground motion of the flights |
| `earthquakes_regional.csv` | 190 earthquakes of magnitude 4.3 and above in the weeks of the flights, 5 to 35 N, 60 to 110 W | USGS |
| `earthquakes_strong.csv` | Earthquakes of magnitude 5.5 and above worldwide, from two hours before the start of a launch record to its end | USGS |
| `lamont_gulf_events.csv` | The two events of the Lamont-Doherty list | [the list](https://www.ldeo.columbia.edu/~ekstrom/Research/SWD/current/RADB_SWD_grd.html), which covers two weeks, and its [copy of 2 October 2026](https://web.archive.org/web/20261002225216/https://www.ldeo.columbia.edu/~ekstrom/Research/SWD/current/RADB_SWD_grd.html) |
| `lamont_copies.csv` | First event, last event and number of events in 104 archived copies of this list and on the page of 24 December 2026, with the number of events not on an earlier page and of those that the list names GULF OF MEXICO | [Internet Archive](https://web.archive.org/) |
| `usgs_detections_after_liftoff.csv` | Detections anywhere within an hour after the lift-off of Flights 3 to 11. The only one that matches no earthquake lies near the Bahamas, 32 minutes after the lift-off of Flight 8. It has magnitude 3.2 and failed the quality check of the list. | [list of the USGS detector for 2024 and 2025](https://code.usgs.gov/ghsc/neic/algorithms/neic-phase-compaction) |
| `usgs_detector_share.csv` | Number of earthquakes of 2024 and 2025 in the region given above, by magnitude, and how many of them that list contains | computed from the list and the USGS catalogue |
| `barometer_search.csv` | Largest pressure signal while the sound of the climb was expected, and `p`, about the share of comparison windows with a signal as large | computed from channel LDO of the EarthScope archive |
| `teig_pressure.npz` | Air pressure at TEIG, Yucatan, around Flights 12 to 16 | EarthScope, network IU |
| `shock_arrival.csv` | Time when the shock wave of the climb reaches the sea, for 105 distances from the launch site | computed from readings of the Flight 3 webcast published at [github.com/meithan/Starship_IFT3](https://github.com/meithan/Starship_IFT3) |
| `standard_atmosphere.csv` | Temperature and molar mass of the air by height | [U.S. Standard Atmosphere, 1976](https://ntrs.nasa.gov/citations/19770009539) |
| `gcmt_C202501162254A.txt` | Catalogue entry of the event of 16 January 2025 | [Global CMT](https://www.globalcmt.org/), [file of January 2025](https://www.ldeo.columbia.edu/~gcmt/projects/CMT/catalog/NEW_MONTHLY/2025/jan25.ndk) |
| `gcmt_months.csv` | Number of entries for each month from January 2023 to August 2026 | counted in the monthly files of the same catalogue |
| `bahamas_2025-01-16.npz`, `bahamas_stations.csv` | Vertical ground motion at six stations from 22:34 to 23:14 on 16 January 2025, and their distances from the event | EarthScope, networks AY, CU and IU |
| `caribbean_earthquake_readings.csv` | Motion at 2 to 8 Hz after 28 earthquakes from October 2024 to March 2025, as a ratio to the noise | computed from the EarthScope archive, networks AY, CU and CW; earthquakes from USGS |
| `coastline.npz` | Coastlines for the map | [Natural Earth](https://www.naturalearthdata.com/), public domain |

The stations were chosen on four days without a launch, 10 August 2023, 14
August 2024, 10 July 2025 and 22 April 2026. They had complete data on at least
three of them and noise of 5 to 200 nm. Up to three with the least noise were
taken in each sector of 30 degrees and band of distance, seen from the middle of
the Gulf.

In `flights.csv` lift-off and inclination are from GCAT, which marks the seconds
of Flights 2, 8, 9 and 10 as uncertain and gives none for Flight 7. Its 22:37:00
is from Wikipedia. The stop of the engines is from the flight pages of SpaceX,
such as
[Flight 10](https://content.spacex.com/api/spacex-website/missions/starship-flight-10),
and from Wikipedia, for Flights 3 to 9 from
[Wikipedia](https://en.wikipedia.org/wiki/Starship_flight_test_3) alone. For
Flights 7 and 8 it is the time when they began to fail. Flights 1 and 2, which
were lost before the stop, have no entry, nor has Flight 14, for which only the
planned time was published. The inclination is given to 0.1 degrees, which moves
the course near the Bahamas by 23 km.

The arrays in the `.npz` files:

- `ground_motion.npz` has two arrays for each flight. `flight01_launch` holds
  just under six hours around the lift-off, `flight01_comparison` the second day
  after it with an hour on either side. Each row is one station in the order of
  `stations.csv`, with a value every 10 s in micrometres at periods above 22 s.
  The records start at the times in `flights.csv`. Missing values are NaN. 498
  values too large for the number format are infinite, and the program treats
  them as missing.
- `cuba_earthquakes.npz` has one such array for each earthquake, named by its
  date.
- `teig_pressure.npz` has a value every second, in counts of 0.007362 Pa.
  `flight12` has one row for each day from three days before to three days after
  the launch, as far as recorded, and `flight12_day` the number of the day. Each
  row starts 10,799.029 s before the time of day of the lift-off.
- `bahamas_2025-01-16.npz` has the counts of one station in each array. Rate and
  start, in seconds after 22:54:13.1, are in `bahamas_stations.csv`. The record
  of GTBY jumps 794 and 13 s before the event. That of MSNH rests three times at
  the lower end of its range, once from 97 to 128 s after the event.
- `coastline.npz` has longitude and latitude in `xy` and the number of points of
  each outline in `n`.

In `barometer_search.csv` the window runs from the arrival of sound of 0.36 km/s
to that of sound of 0.27 km/s and three minutes more. The comparison windows lie
within two hours of the same time of day on the three days before and after. One
barometer was read for each flight, that of 061Z in Florida for Flights 1 to 11
and that of TEIG for Flights 12 to 16. TEIG has had one since 2014, but its
records of the earlier flights were not examined. Flight 1, lost early, is not
counted in the paper. For Flights 12 and 13 the distance and the window are
those of the more southerly course of Flights 14 to 16, 304 km from TEIG. The
course for their inclination in `flights.csv` passes 516 km from it. The sources
of both flights lie within 25 km of the southerly course, and the criteria come
out the same with either. In `caribbean_earthquake_readings.csv` the ratio is
the largest motion from 10 s before a wave of 8 km/s to the arrival of a wave of
3 km/s, divided by the median from 600 to 60 s before the earthquake. Six
readings come from a dead channel and have no ratio. Of the 148 readings 82 are
from seven stations in Cuba (network CW), for which the archive has no record of
16 January 2025. The 33 readings at MTDJ and SDDR are of earthquakes 175 to 796
km away. Of the 26 from 400 km or more, 23 reach 10, and their median is 39. In
`gcmt_months.csv` the region is 15 to 32 N, 70 to 98 W, and the entries counted
as from surface waves alone are those marked `SWEQ`, which the surface-wave
detector located.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Stations of each flight (Section 2).** Not every station has a record of every
flight. Flights 1 to 16 have 53, 52, 53, 53, 52, 50, 50, 53, 54, 50, 50, 52, 50,
50, 48 and 49. MIAR sends a constant value in Flights 15 and 16 and is not
counted there.

**Comparison times (Section 2).** They lie every 20 minutes from 00:30 on the
third day before a flight to 21:10 on the third day after it, for Flight 16 only
to 08:10 on 24 December 2026, the day of the download. Within these ranges 76
are missing, all close to a regional earthquake whose waves are left out, so
that too few pairs of station and period remain.

**Search (Section 3).** Waves of a listed earthquake are left out from 2 minutes
before a wave of 4.6 km/s arrives to 4 minutes after one of 3.0 km/s. A
comparison time counts if at every start of the search a source has 100 of the
216 pairs of station and period with data. All settings were fixed before the
test, and some were varied afterwards. On all seven days of each flight, a
factor of 6, 8, 20 or 30 instead of 12 in the weight of the bands gives six,
eight, eight or seven flights, with 8 Flight 3 instead of Flight 10, and seven
flights are left without the minimum of 100 pairs. On the second day alone,
limits of 5 or 30 instead of 10 for the ratio leave six or seven flights, and a
median over 15 instead of 30 minutes on either side leaves seven.

**Amplitudes (Section 4).** The noise is the median from 3000 to 600 s before
the expected arrival. The scaling to 1500 km takes the spreading over the sphere
and a loss by a quality factor of 180.

**Likeness of the waves (Section 4).** The records run from 130 s before to 130
s after the expected wave and may be shifted by up to 60 s, all stations
together. Flight 7 is compared at stations which its wave and that of the listed
event pass more than 100 s apart, up to 70 s before the wave of the event or
from 90 s after it.

**Other events of a flight (Section 5).** The stage separation and the return of
the first stage are searched at the minutes when their sound reaches the sea,
within 75 km of the place.

**Small events (Section 5).** For each of Flights 1 to 14 the bulletin of the
International Seismological Centre also has an entry without a magnitude within
330 km of the launch site, between 12.8 minutes before and 9.6 minutes after
lift-off, and for Flight 7 a second one, 6.9 minutes after it at 21.35 N,
70.83 W. All of them rest on readings of infrasound alone. They lie outside the
minutes that were searched.

**Air pressure at TEIG (Section 5).** The pulses are the largest from minute 19
to 22 at periods of 15 to 90 s, compared with the root mean square from 20
minutes before to 15 minutes after the lift-off.

**Body waves (Section 6).** The envelope at 2 to 8 Hz is averaged over 1 s
before its maximum is taken, for the event and for the 28 earthquakes. Without
this mean the ratios at MTDJ and SDDR are 3.1 and 4.1.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **EarthScope.** "Data were accessed from the NSF NGF data archive operated by
  EarthScope Consortium (NSF award 2435260)."
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). `ground_motion.npz`
  and `cuba_earthquakes.npz` were changed: converted to ground displacement,
  filtered and thinned to one value every 10 s.
- **Networks.** Albuquerque Seismological Laboratory/USGS: Global Seismograph
  Network (GSN - IRIS/USGS), [IU](https://doi.org/10.7914/SN/IU); Central and
  Eastern US Network, [N4](https://doi.org/10.7914/SN/N4); United States
  National Seismic Network, [US](https://doi.org/10.7914/SN/US); Caribbean
  Network, [CU](https://doi.org/10.7914/SN/CU); Intermountain West Seismic
  Network, [IW](https://doi.org/10.7914/SN/IW). EarthScope Consortium: Global
  Seismograph Network - II, [II](https://doi.org/10.7914/SN/II). Institut de
  physique du globe de Paris (IPGP) and École et Observatoire des sciences de la
  Terre de Strasbourg (EOST): GEOSCOPE, French Global Network of broad band
  seismic stations, [G](https://doi.org/10.18715/GEOSCOPE.G), CC BY 4.0.
  National Centre for Seismological Research (CENAIS Cuba): Servicio Sismologico
  Nacional de Cuba, [CW](https://doi.org/10.7914/SN/CW). Bureau of Mines and
  Energy, Haiti: Haitian Seismic Network,
  [AY](https://www.fdsn.org/networks/detail/AY/).
- **GCAT.** "data from GCAT (J. McDowell, planet4589.org/space/gcat)",
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **U.S. Geological Survey.** Public domain. The list of the detector: W. L.
  Yeck, J. M. Patton, H. Cole and A. Ringler (2026), neic-phase-compactor, U.S.
  Geological Survey software release,
  [doi:10.5066/P1V5N7YY](https://doi.org/10.5066/P1V5N7YY).
- **Global CMT.** One entry is quoted here. A. M. Dziewoński et al. (1981),
  [doi:10.1029/JB086iB04p02825](https://doi.org/10.1029/JB086iB04p02825), and
  G. Ekström et al. (2012),
  [doi:10.1016/j.pepi.2012.04.002](https://doi.org/10.1016/j.pepi.2012.04.002).
- **Lamont-Doherty list.** Two entries are quoted here. G. Ekström (2006),
  Global Detection and Location of Seismic Sources by Using Surface Waves,
  [doi:10.1785/0120050175](https://doi.org/10.1785/0120050175).
- **U.S. Standard Atmosphere, 1976.** NOAA, NASA and U.S. Air Force,
  NOAA-S/T-76-1562.
- **Natural Earth.** Public domain.
