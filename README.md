# Long-period surface waves from Starship ascents

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](starship-surface-waves.pdf) | [LaTeX source](starship-surface-waves.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

Most ascents of the Starship rocket from Texas excite seismic surface waves with
periods of 40 to 75 s. Such waves run along the surface of the Earth, as after
an earthquake. Those of Starship start near its course over the Gulf of Mexico
12 to 16 minutes after lift-off and are recorded as far as Barbados. The paper
searches the seismograms of 48 to 54 stations for each of the 16 flights from
April 2023 to December 2026. Of the twelve flights kept for a test, eight meet
criteria that were fixed before their seismograms were opened. These require a
source within 300 km of a possible course, and at most 1 in 100 comparison times
on the days before and after the flight may show as strong a signal there.

| Flights | Minutes after lift-off | Ahead (nm) | Behind (nm) | Criteria |
|---|---:|---:|---:|---|
| 4, 5, 6, 9, 10, 11, 13, 15 | 13.2 to 16.0 | 146 to 248 | 16 to 43 | met |
| 3, 8, 12 | 12.5 to 16.3 | 94 to 270 | 15 to 36 | missed by 24 to 59 km |
| 7 | 17.0 | 107 | 72 | not met |
| 2, 14, 16 (not test flights) | 12.3 to 14.9 | 177 to 198 | 25 to 34 | met |

Ahead and behind are median amplitudes of the ground motion in nanometres (nm),
at a period of 50 s and scaled to a distance of 1500 km. Flights 14 and 16
served to set up the method, Flights 1 and 2 as a contrast. Flight 1 was lost
early and shows no source. Flight 2 was lost shortly before its engines were to
stop. For Flight 7 the search finds the event near the Bahamas described below.
All sources are in [data/source_table.csv](data/source_table.csv).

The count of eight is not sharp. With distances on the ellipsoid of the Earth
instead of a sphere the source of Flight 4 falls outside the limits and seven
remain. Flight 13 lies in the waves of a distant earthquake. The places are
uncertain by 50 to 590 km. Ten flights had been expected to meet the criteria.

The Lamont-Doherty Earth Observatory searches seismograms automatically for
surface waves. Two events of magnitude 5.0 in its list belong to Flights 14
and 16. The event of 16 January 2025 near the Bahamas in the Global Centroid
Moment Tensor (CMT) catalogue of earthquakes is very probably the shock wave of
the falling upper stage of Flight 7.

The cause of the ascent waves is open. A pressure wave moving over the sea,
proposed in 1972 for shorter waves recorded after Apollo launches, would explain
why the ascent waves are larger ahead of the rocket, but by the estimates of the
paper it comes late and is too weak. Signals expected in a list of the U.S.
Geological Survey and in barometer records were not found.

## Files

| File | Contents |
|---|---|
| [starship-surface-waves.pdf](starship-surface-waves.pdf), [starship-surface-waves.tex](starship-surface-waves.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Ground motion around the 16 flights and at the comparison times, air pressure, earthquakes and extracts from catalogues, with sources and terms |
| [figures/](figures) | The two figures of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** The flights, the stations and the comparison times.
2. **Section 3.** The search for a source, the criteria and the table of all
   flights.
3. **Section 4.** The waves, which are larger ahead of the rocket and nearly the
   same in seven flights, and the two Lamont-Doherty events.
4. **Section 5.** Earthquakes and other parts of the flight as sources, the
   shock wave of the climb, and the barometer records.
5. **Sections 6 and 7.** The event near the Bahamas, and what could show the
   cause of the waves.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 59 statements of the paper against the files in `data/` and
takes about half a minute. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figures. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic starship-surface-waves.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 8 of the paper lists what the verifier leaves out.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the waves, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
