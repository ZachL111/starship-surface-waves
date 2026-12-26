#!/usr/bin/env python3
"""Recompute the numbers in "Long-period surface waves from Starship ascents".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figures
"""

import argparse
import csv
import math
import random
import sys
import textwrap
from datetime import datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.signal import butter, hilbert, sosfiltfilt

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

RADIUS = 6371.0  # km
SITE = (25.9964, -97.1536)  # launch site in Texas
SPEED = {40: 3.58, 50: 3.72, 60: 3.80, 75: 3.82}  # group speed in km/s for each period in s
GRID = np.array([(a, b) for a in np.arange(18, 31.1, 0.5) for b in np.arange(-98, -77.9, 0.5)])
SEVEN = (3, 4, 5, 6, 9, 10, 11)  # flights with nearly the same wave
CENTRE = (25.0, -88.5)  # common origin when the waves of different flights are compared

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def column(name, *keys):
    table = rows(name)
    return [np.array([float(r[k]) for r in table]) for k in keys]


def seconds(time, start):
    return (datetime.fromisoformat(time) - start).total_seconds()


def span(values, digits=2):
    """Smallest and largest value, rounded as in the paper."""
    return [round(float(v), digits) for v in (min(values), max(values))]


LAT, LON = column("stations.csv", "latitude", "longitude")
NAMES = [r["station"] for r in rows("stations.csv")]

# ------------------------------------------------------------------ Geometry


def arc(lat1, lon1, lat2, lon2):
    """Great-circle distance in km and bearing in degrees from the first to the second point."""
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2
    east = np.sin(d - b) * np.cos(c)
    north = np.cos(a) * np.sin(c) - np.sin(a) * np.cos(c) * np.cos(d - b)
    return 2 * RADIUS * np.arcsin(np.sqrt(h)), np.degrees(np.arctan2(east, north)) % 360


def ellipsoid(lat1, lon1, lat2, lon2):
    """Distance in km on the ellipsoid of the Earth, after Andoyer and Lambert."""
    flat = 1 / 298.257
    a, c = (np.arctan((1 - flat) * np.tan(np.radians(x))) for x in (lat1, lat2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    s, p, q = 2 * np.arcsin(np.sqrt(h)), np.sin((a + c) / 2) ** 2, np.sin((c - a) / 2) ** 2
    change = (s - np.sin(s)) * p * (1 - q) / (1 - h) + (s + np.sin(s)) * (1 - p) * q / h
    return 6378.137 * (s - flat / 2 * change)


def turn(a, b):
    """Angle between two bearings, 0 to 180 degrees."""
    return np.abs((np.asarray(a) - b + 180) % 360 - 180)


def courses(inclination):
    """The two bearings at the launch site for this inclination, at 7.6 km/s and on the turning Earth."""
    a = math.asin(math.cos(math.radians(inclination)) / math.cos(math.radians(SITE[0])))
    ground = 0.4651 * math.cos(math.radians(SITE[0]))
    return [math.degrees(math.atan2(7.6 * math.sin(b) - ground, 7.6 * math.cos(b))) for b in (a, math.pi - a)]


def on_course(course, km):
    """Points on the great circle that leaves the launch site on this course."""
    a, p, d = np.radians(course), np.radians(SITE[0]), np.asarray(km) / RADIUS
    lat = np.arcsin(np.sin(p) * np.cos(d) + np.cos(p) * np.sin(d) * np.cos(a))
    lon = np.arctan2(np.sin(a) * np.sin(d) * np.cos(p), np.cos(d) - np.sin(p) * np.sin(lat))
    return np.degrees(lat), SITE[1] + np.degrees(lon)


def along_across(lat, lon, course):
    """Distance in km along that great circle, and to its side."""
    d, b = arc(*SITE, lat, lon)
    d, b = d / RADIUS, np.radians(b - course)
    return RADIUS * np.arctan2(np.sin(d) * np.cos(b), np.cos(d)), RADIUS * np.arcsin(np.sin(d) * np.sin(b))


def nearest_course(lat, lon, inclination):
    return min(courses(inclination), key=lambda c: abs(along_across(lat, lon, c)[1]))


def outside(lat, lon, inclination):
    """Distance in km to the limits, negative inside: 300 km from a course, 300 to 1300 km from the site."""
    aside = np.min([abs(along_across(lat, lon, c)[1]) for c in courses(inclination)], axis=0)
    distance = arc(*SITE, lat, lon)[0]
    return np.max([aside - 300, 300 - distance, distance - 1300], axis=0)


# ------------------------------------------------------------------ Section 3


def delays(distance):
    """Travel time in steps of 5 s from each grid point, for each period and station."""
    return np.array([[np.rint(distance(a, b) / u / 5) for u in SPEED.values()] for a, b in GRID]).astype(int)


DELAY = delays(lambda a, b: arc(a, b, LAT, LON)[0])


def envelope(motion, period):
    """Envelope in a narrow band about the period, every 5 s, for ground motion given every 10 s."""
    missing, n = ~np.isfinite(motion), motion.shape[1]
    size = 2 ** math.ceil(math.log2(n + 200))
    f = np.fft.rfftfreq(size, 10)[: size // 2]
    spectrum = np.fft.rfft(np.where(missing, 0, motion), size)[:, : size // 2]
    spectrum *= np.exp(-12 * (f * period - 1) ** 2) * (f > 0)
    e = 4 * np.abs(np.fft.ifft(spectrum, 2 * size))[:, : 2 * n]
    e[np.repeat(missing, 2, axis=1)] = np.nan
    return e.astype(np.float32)


def usual_level(e):
    """Median of the one-minute means within 30 minutes on either side, where a third of them has data."""
    minutes = np.pad(e.reshape(len(e), -1, 12).mean(2), ((0, 0), (30, 30)), constant_values=np.nan)
    window = np.sort(sliding_window_view(minutes, 61, axis=1), axis=2)  # missing values go to the end
    count = np.isfinite(window).sum(2)
    middle = np.stack([(count - 1) // 2, count // 2], axis=2).clip(0)
    level = np.take_along_axis(window, middle, axis=2).mean(2)
    level[count < 61 / 3] = np.nan
    return np.repeat(level, 12, axis=1)


def contrast(motion, start, quakes=()):
    """log10 of envelope over usual level, limited to 1 to 10, for each period, station and step of 5 s."""
    step = np.arange(2 * motion.shape[1])
    masked = np.zeros((len(LAT), len(step)), bool)
    for q in quakes:  # leave out the minutes in which the waves of a listed regional earthquake pass
        t = seconds(q["time_ut"], start)
        d = arc(float(q["latitude"]), float(q["longitude"]), LAT, LON)[0][:, None]
        masked |= (step >= (t + d / 4.6 - 120) // 5) & (step <= (t + d / 3.0 + 240) // 5)
    out = []
    for period in SPEED:
        e = envelope(motion, period)
        e[masked] = np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            out.append(np.log10(np.clip(e / usual_level(e), 1, 10)))
    return np.array(out, np.float32)


def mean_contrast(total, used):
    return np.where(used >= 100, total / np.maximum(used, 1), -1)  # at least 100 of 216 station-period pairs


def search(level, liftoffs, points=slice(None), first=600, last=1020, table=DELAY):
    """Best source 10 to 17 minutes after each lift-off: score, latitude, longitude, minutes after it."""
    delay, grid, liftoffs = table[points], GRID[points], np.array(liftoffs, float)[:, None]
    origin = np.ceil((liftoffs + first) / 10) + np.arange((last - first) // 10 + 1)  # steps of 10 s
    step = 2 * origin.astype(int).ravel()
    total, used = np.zeros((2, len(delay), step.size), np.float32)
    for p, s in np.ndindex(level.shape[:2]):
        wanted, back = np.unique(delay[:, p, s], return_inverse=True)
        arrivals = level[p, s][wanted[:, None] + step]
        have = np.isfinite(arrivals)
        total += np.where(have, arrivals, 0)[back]
        used += have[back]
    mean = mean_contrast(total, used).reshape(len(delay), *origin.shape)
    mean[:, 10 * origin > liftoffs + last] = -1
    out = []
    for i, t in enumerate(liftoffs[:, 0]):
        g, k = np.unravel_index(mean[:, i].argmax(), mean[:, i].shape)
        out.append((float(mean[g, i, k]), *map(float, grid[g]), float(10 * origin[i, k] - t) / 60))
    return out


def uncertainty(level, liftoff, lat, lon, sets=200, held=136):
    """Radius in km about the best source that holds 136 of 200 places found with stations drawn at random.
    It changes with the random numbers: 170 to 300 km for Flight 11, 530 to 590 for 4, 120 to 190 for 5."""
    origin = np.arange(math.ceil((liftoff + 600) / 10), int((liftoff + 1020) // 10) + 1)
    total, used = np.zeros((2, len(GRID), len(origin), len(LAT)), np.float32)
    for p, s in np.ndindex(level.shape[:2]):
        arrivals = level[p, s][DELAY[:, p, s][:, None] + 2 * origin]
        have = np.isfinite(arrivals)
        total[:, :, s] += np.where(have, arrivals, 0)
        used[:, :, s] += have
    draw, weight = random.Random(1), np.zeros((len(LAT), sets), np.float32)
    for k in range(sets):
        for _ in LAT:
            weight[int(draw.random() * len(LAT)), k] += 1
    score = mean_contrast(np.dot(total, weight), np.dot(used, weight)).reshape(-1, sets)
    best = score.argmax(0) // len(origin)
    return float(np.sort(arc(lat, lon, *GRID[best].T)[0])[held - 1])


def p_value(f, score, lat, lon, margin=0):
    """Share of comparison times that do as well with a source inside the limits; 1 for a source outside."""
    better = (f.scores[f.misses <= margin] >= score).sum()
    return (1 + better) / (1 + len(f.scores)) if outside(lat, lon, f.inclination) <= margin else 1.0


def spreading(d, reference):
    """Factor that brings a 50 s amplitude from distance d to the reference distance, both in km: spreading
    over the sphere, and a loss by a quality factor of 180. Table 1 gives amplitudes at 1500 km."""
    decay = np.exp(np.pi * (d - reference) / (180 * SPEED[50] * 50))  # quality factor 180
    return decay * np.sqrt(np.sin(d / RADIUS) / np.sin(reference / RADIUS))


def amplitudes(motion, lat, lon, origin, e=None):
    """50 s amplitude at each station in nm at 1500 km, at least the noise, and the ratio of wave to noise."""
    e, d = envelope(motion, 50) if e is None else e, arc(lat, lon, LAT, LON)[0]
    t, size, clear = 5.0 * np.arange(e.shape[1]), *np.full((2, len(LAT)), np.nan)
    for i, arrival in enumerate(origin + d / SPEED[50]):
        wave = e[i, np.abs(t - arrival) < 100]
        before = e[i, (t > arrival - 3000) & (t < arrival - 600)]
        if len(wave) and np.isfinite(wave).all() and np.isfinite(before).mean() >= 0.5:
            noise = np.nanmedian(before)
            if noise > 0:  # a dead channel has none
                clear[i] = wave.max() / noise
                size[i] = 1000 * noise * max(math.sqrt(max(clear[i] ** 2 - 1, 0)), 1)
    return size * spreading(d, 1500), clear


def ahead_behind(values, place, direction, middle=np.nanmedian):
    """Median over the stations within 60 degrees of a direction, and beyond 120 degrees from it."""
    angle = turn(arc(*place, LAT, LON)[1], direction)
    return float(middle(values[angle <= 60])), float(middle(values[angle >= 120]))


def load_flights():
    motion, flights = np.load(DATA / "ground_motion.npz"), {}
    quakes, table = rows("earthquakes_regional.csv"), rows("comparison_times.csv")
    for r in rows("flights.csv"):
        n = int(r["flight"])
        f = flights[n] = SimpleNamespace(role=r["role"], inclination=float(r["inclination_deg"]))
        f.liftoff = datetime.fromisoformat(r["liftoff_ut"])
        f.start = datetime.fromisoformat(r["launch_record_start_ut"])
        f.day = datetime.fromisoformat(r["comparison_record_start_ut"])
        f.t0 = (f.liftoff - f.start).total_seconds()
        f.stop = r["engine_stop_s"]
        f.motion = motion[f"flight{n:02d}_launch"].astype(np.float32)
        f.other = motion[f"flight{n:02d}_comparison"].astype(np.float32)
        records = [x[np.isfinite(x)] for x in f.motion]
        f.living = sum(len(x) > 0 and np.ptp(x) > 0 for x in records)  # stations with a record that varies
        f.quakes = [q for q in quakes if int(q["flight"]) == n]
        mine = [q for q in table if int(q["flight"]) == n]
        f.times = np.array([seconds(q["liftoff_ut"], f.day) for q in mine])
        keys = ("score", "latitude", "longitude", "minutes_after")
        f.scores, *place, f.after = np.array([[float(q[k]) for k in keys] for q in mine]).T
        f.misses, f.distance = outside(*place, f.inclination), arc(*SITE, *place)[0]
        f.table = np.c_[f.scores, np.transpose(place), f.after]
    return flights


def load_quakes():
    """Two earthquakes off western Cuba, next to the courses."""
    motion, quakes = np.load(DATA / "cuba_earthquakes.npz"), []
    for r in rows("cuba_earthquakes.csv"):
        q = SimpleNamespace(
            magnitude=float(r["magnitude"]), start=datetime.fromisoformat(r["record_start_ut"])
        )
        q.place, q.t0 = (float(r["latitude"]), float(r["longitude"])), seconds(r["time_ut"], q.start)
        q.motion = motion[r["name"]].astype(np.float32)
        q.size = amplitudes(q.motion, *q.place, q.t0)[0]
        quakes.append(q)
    return quakes


# Other events of a flight: km along the course; first and last second after lift-off. For the stage
# separation and the return this is when their sound reaches the sea. Sources within 75 km are searched.
ELSEWHERE = {
    "launch site": (0, 0, 150),
    "stage separation": (100, 360, 480),
    "returning booster": (25, 360, 480),
}


def run_searches(flights):
    """Search the records at each lift-off, at other minutes of the same day and at comparison times."""
    minutes = [*range(-140, -10, 10), *range(20, 140, 10)]
    flattened = delays(lambda a, b: ellipsoid(a, b, LAT, LON))
    for f in flights.values():
        level, day = contrast(f.motion, f.start, f.quakes), contrast(f.other, f.day, f.quakes)
        found = search(level, [f.t0] + [f.t0 + 60 * m for m in minutes])
        f.score, *f.place, f.minutes = found[0]
        f.flattened = search(level, [f.t0], table=flattened)[0][:3]
        f.origin = f.liftoff + timedelta(minutes=f.minutes)
        f.radius = uncertainty(level, f.t0, *f.place)
        f.p = p_value(f, f.score, *f.place)
        f.chance = [
            f.liftoff + timedelta(minutes=m + v[3])
            for m, v in zip(minutes, found[1:])
            if p_value(f, *v[:3]) <= 0.01
        ]
        course = nearest_course(*f.place, f.inclination)
        km = along_across(*f.place, course)[0]
        f.heading = arc(*on_course(course, km), *on_course(course, km + 50))[1]
        f.size, f.clear = amplitudes(f.motion, *f.place, f.t0 + 60 * f.minutes)
        f.ahead, f.behind = ahead_behind(f.size, f.place, f.heading)

        covered = (f.times >= 3000) & (f.times <= 84900)
        f.again = np.abs(search(day, f.times[covered]) - f.table[covered])
        f.elsewhere = {}
        for name, (km, a, b) in ELSEWHERE.items():
            near = [arc(*on_course(c, km), *GRID.T)[0] <= 75 for c in courses(f.inclination)]
            at = np.flatnonzero(near[0] | near[1])
            other = [v[0] for v in search(day, f.times[covered], at, a, b)]
            f.elsewhere[name] = search(level, [f.t0], at, a, b)[0][0], other


def table_row(f):
    """The entries of Table 1."""
    return {
        "liftoff_ut": f.liftoff.isoformat(),
        "origin_ut": f.origin.isoformat(timespec="seconds"),
        "minutes_after": f"{f.minutes:.1f}",
        "latitude": f"{f.place[0]:.1f}",
        "longitude": f"{f.place[1]:.1f}",
        "uncertainty_km": f"{round(f.radius, -1):.0f}",
        "score": f"{f.score:.2f}",
        "p": f"{f.p:.4f}",
        "outside_limits_by_km": f"{max(0, outside(*f.place, f.inclination)):.0f}",
        "ahead_nm": f"{f.ahead:.0f}",
        "behind_nm": f"{f.behind:.0f}",
    }


def check_sources(flights, passed):
    test = [n for n, f in flights.items() if f.role == "test"]
    tries = [len(f.scores) for f in flights.values()]
    living = [f.living for f in flights.values()]
    check(
        f"{len(flights)} flights, {len(test)} of them test flights; {len(LAT)} stations, {min(living)} to"
        f" {max(living)} of them with a record of a flight; {sum(tries)} comparison times, {min(tries)} to"
        f" {max(tries)} per flight",
        [len(flights), len(test), len(LAT), *span(living, 0)] == [16, 12, 54, 48, 54]
        and [sum(tries), *span(tries, 0)] == [6653, 377, 422],
    )
    table, same = {int(r["flight"]): r for r in rows("source_table.csv")}, 0
    print(
        "    flight; lift-off (UT); source (UT); minutes after lift-off; latitude; longitude; uncertainty"
        " (km);"
    )
    print("    score; p; distance outside the limits (km); amplitude ahead (nm); amplitude behind (nm)")
    for n, f in flights.items():
        same += all(table[n][k] == v for k, v in table_row(f).items())
        print(f"    {n:2d}  " + "  ".join(table_row(f).values()))
    check(f"{same} of {len(flights)} rows of Table 1 follow from the seismograms", same == 16)
    check(
        f"{len(passed)} of {len(test)} test flights meet the criteria: {', '.join(map(str, passed))}",
        passed == [4, 5, 6, 9, 10, 11, 13, 15],
    )
    others = [n for n, f in flights.items() if n not in test and f.p <= 0.01]
    f, better = flights[1], int((flights[1].scores >= flights[1].score).sum())
    check(
        f"so do Flights {', '.join(map(str, others))}, but not Flight 1, whose score of {f.score:.2f} is"
        f" reached at {better} of {len(f.scores)} comparison times",
        others == [2, 14, 16] and (round(f.score, 2), better) == (0.13, 286),
    )
    miss = {n: round(float(outside(*f.place, f.inclination))) for n, f in flights.items()}
    check(
        f"Flights 3, 8 and 12 miss the limits by {miss[3]}, {miss[8]} and {miss[12]} km, Flight 4 keeps them"
        f" by {-miss[4]} km",
        [miss[n] for n in (3, 8, 12, 4)] == [24, 24, 59, -8],
    )
    wide = [n for n in test if p_value(flights[n], flights[n].score, *flights[n].place, margin=100) <= 0.01]
    check(
        f"with limits wider by 100 km {len(wide)} of {len(test)} test flights would meet the criteria, all"
        " but Flight 7",
        wide == [n for n in test if n != 7],
    )
    kept, wider = (
        [n for n in test if p_value(flights[n], *flights[n].flattened, margin=m) <= 0.01] for m in (0, 100)
    )
    moved = [round(float(outside(*flights[n].flattened[1:], flights[n].inclination))) for n in (4, 3, 8, 12)]
    check(
        f"with distances on the ellipsoid of the Earth instead of a sphere {len(kept)} of {len(test)}, with"
        f" the wider limits {len(wider)}; the sources of Flights 4, 3, 8 and 12 then lie {moved[0]},"
        f" {moved[1]}, {moved[2]} and {moved[3]} km outside the limits",
        (kept, moved) == ([5, 6, 9, 10, 11, 13, 15], [47, 210, 24, 81])
        and wider == [n for n in test if n not in (3, 7)],
    )
    reached = {n: int((flights[n].scores >= flights[n].score).sum()) for n in passed}
    most = max(reached, key=reached.get)
    check(
        f"without regard to the place {min(reached.values())} to {max(reached.values())} comparison times"
        f" reach the scores of these flights, {reached[most]} of {len(flights[most].scores)} that of Flight"
        f" {most}",
        (min(reached.values()), reached[most], most, len(flights[13].scores)) == (1, 25, 13, 410),
    )
    better = sum(((f.scores >= f.score) & (f.misses <= 0)).sum() for f in (flights[n] for n in passed))
    among = sum(len(flights[n].scores) for n in passed)
    check(
        f"{better} of {among} comparison times reach the score of the passing flight of their week inside the"
        " limits",
        (better, among) == (6, 3342),
    )
    gap = np.concatenate([f.again for f in flights.values()])
    same = int((gap[:, 1:] < 0.02).all(axis=1).sum())
    check(
        f"{len(gap)} comparison times searched again: scores differ by {gap[:, 0].max():.3f} at most, place"
        f" and minute are the same at {same}",
        (len(gap), round(float(gap[:, 0].max()), 3), same) == (1089, 0.018, 1034),
    )
    chance = {n: f.chance for n, f in flights.items() if f.chance}
    strong = [datetime.fromisoformat(r["time_ut"]) for r in rows("earthquakes_strong.csv")]
    after = [min(t - q for q in strong if q < t).total_seconds() / 60 for v in chance.values() for t in v]
    check(
        f"{len(after)} of {25 * len(flights)} other minutes of the launch days would meet them, "
        + " and ".join(f"{len(v)} on the day of Flight {n}" for n, v in chance.items())
        + f", all within {max(after):.0f} minutes after distant earthquakes",
        {n: len(v) for n, v in chance.items()} == {9: 2, 13: 2} and round(max(after)) == 43,
    )


def check_known_earthquakes(quakes):
    for q, printed in zip(quakes, ((165, -17), (29, 2))):
        _, lat, lon, late = search(contrast(q.motion, q.start), [q.t0], first=-300, last=300)[0]
        found = round(float(arc(*q.place, lat, lon)[0])), round(60 * late)
        check(
            f"earthquake of magnitude {q.magnitude} off Cuba: found {found[0]} km from its place,"
            f" {found[1]:+d} s from its time",
            found == printed,
        )


# ------------------------------------------------------------------ Section 4

FAR, TOWARDS = arc(*CENTRE, LAT, LON)  # from the common origin to the stations
AHEAD = np.flatnonzero(turn(TOWARDS, 100) <= 50)


def from_course(bearing):
    """Angle from the mean course of 100 degrees, -180 to 180 degrees."""
    return (bearing - 100 + 180) % 360 - 180


def bandpass(motion):
    """Ground motion with periods of 40 to 75 s, every 2.5 s."""
    missing, n = ~np.isfinite(motion), motion.shape[1]
    size = 2 ** math.ceil(math.log2(n + 400))
    f = np.fft.rfftfreq(size, 10)

    def rise(corner):
        u = np.clip((f / corner - 0.85) / 0.3, 0, 1)
        return u * u * (3 - 2 * u)

    spectrum = np.fft.rfft(np.where(missing, 0, motion), size) * rise(1 / 75) * (1 - rise(1 / 40))
    wave = 4 * np.fft.irfft(spectrum, 4 * size)[:, : 4 * n]
    wave[np.repeat(missing, 4, axis=1)] = np.nan
    return wave


def segment(wave, liftoff, half=76):
    """Record of each station within 190 s of the time when a wave from the common origin passes it."""
    centre = np.rint((liftoff + 860 + FAR / 3.75) / 2.5).astype(int)
    index = centre[:, None] + np.arange(-half, half + 1)
    inside = (index >= 0) & (index < wave.shape[1])
    return np.where(inside, np.take_along_axis(wave, index.clip(0, wave.shape[1] - 1), axis=1), np.nan)


def likeness(a, b):
    """Highest mean correlation at the stations ahead for one common shift of up to 60 s, and that shift. The
    records run from 130 s before to 130 s after the expected wave."""
    x, y = a[AHEAD, 24:-24], sliding_window_view(b[AHEAD], a.shape[1] - 48, axis=1)
    x, y = x - x.mean(1, keepdims=True), y - y.mean(2, keepdims=True)
    c = (x[:, None] * y).sum(2) / np.sqrt((x**2).sum(1)[:, None] * (y**2).sum(2))
    have = np.isfinite(c)
    mean = np.where(have.sum(0) >= 6, np.where(have, c, 0).sum(0) / np.maximum(have.sum(0), 1), -1)
    return float(mean.max()), 2.5 * (int(mean.argmax()) - 24)


def ratios(size, place, directions=range(0, 360, 10)):
    """Amplitude ahead over amplitude behind in all directions with five stations or more on both sides."""
    have = [d for d in directions if min(ahead_behind(np.isfinite(size), place, d, np.sum)) >= 5]
    return [a / b for a, b in (ahead_behind(size, place, d) for d in have)]


def clear_earthquakes(flights):
    """Amplitudes and place of the regional earthquakes whose waves stand out at 30 stations or more."""
    for f in flights.values():
        for motion, start in ((f.motion, f.start), (f.other, f.day)):
            for q in f.quakes:
                t, place = seconds(q["time_ut"], start), (float(q["latitude"]), float(q["longitude"]))
                if 3000 < t < 10 * motion.shape[1] - 1500:
                    size, clear = amplitudes(motion, *place, t)
                    if (np.nan_to_num(clear) >= 3).sum() >= 30:
                        yield size, place


def check_direction(flights, quakes, passed):
    ratio = {n: flights[n].ahead / flights[n].behind for n in passed}
    seven = [r for n, r in ratio.items() if n != 13]
    check(
        f"the eight flights: {min(seven):.1f} to {max(seven):.1f} times larger ahead than behind in seven,"
        f" {ratio[13]:.1f} times in Flight 13, 3 or more in {sum(r >= 3 for r in ratio.values())}",
        span(seven, 1) == [5.5, 15.7] and round(ratio[13], 1) == 3.4,
    )
    quiet, largest = [], 0
    for n in passed:  # the same measurement where there is only noise
        f, e = flights[n], envelope(flights[n].other, 50)
        sizes = [amplitudes(f.other, *f.place, t, e)[0] for t in range(4500, 84000, 1200)]
        noise = [a / b for a, b in (ahead_behind(s, f.place, f.heading) for s in sizes)]
        largest = max(largest, max(noise) / ratio[n])
        quiet += noise
    check(
        f"the same at {len(quiet)} comparison times of these flights: median {np.median(quiet):.1f}, 3 or"
        f" more at {sum(r >= 3 for r in quiet)}, at most {largest:.1f} times the ratio of the flight",
        (len(quiet), round(np.median(quiet), 1), sum(r >= 3 for r in quiet), round(largest, 1))
        == (536, 0.8, 1, 0.5),
    )
    seen = {}  # stations ahead with a clear wave, with data; the same behind
    for n in passed:
        f = flights[n]
        clear, data = np.nan_to_num(f.clear) >= 3, np.isfinite(f.clear)
        counts = zip(*(ahead_behind(x, f.place, f.heading, np.sum) for x in (clear, data)))
        seen[n] = [int(v) for pair in counts for v in pair]
    del seen[13]
    seven = [sum(v) for v in zip(*seen.values())]
    check(
        f"waves above three times the noise in seven of these flights: in {seven[0]} of {seven[1]} records"
        f" ahead and {seven[2]} of {seven[3]} behind",
        seven == [57, 61, 23, 130],
    )
    course = span([v for q in quakes for v in ratios(q.size, q.place, (90, 100, 110))], 1)
    north = [round(ratios(q.size, q.place, (80,))[0], 1) for q in quakes]
    check(
        f"the two earthquakes off Cuba: {course[0]} to {course[1]} times towards 90 to 110 degrees,"
        f" {north[0]} and {north[1]} times towards 80 degrees",
        (course, north) == ([1.0, 1.6], [1.6, 4.6]),
    )
    others = [ratios(size, place) for size, place in clear_earthquakes(flights)]
    around = [v for r in [ratios(q.size, q.place) for q in quakes] + others for v in r]
    high = sum(v >= 3 for v in around)
    check(
        f"these and {len(others)} other regional earthquakes: 3 or more in {high} of {len(around)}"
        f" directions, at most {max(around):.1f}",
        (len(others), high, len(around), round(max(around), 1)) == (15, 3, 190, 4.6),
    )
    divided = {}
    for n in passed:
        f = flights[n]
        pairs = [ahead_behind(f.size / q.size, f.place, f.heading) for q in quakes]
        divided[n] = [a / b for a, b in pairs]
    seven, last = span([v for n in passed if n != 13 for v in divided[n]], 1), span(divided[13], 1)
    check(
        f"divided station by station by the earthquakes: {seven[0]} to {seven[1]} times in seven flights,"
        f" {last[0]} to {last[1]} in Flight 13",
        seven == [3.6, 11.4] and last == [1.5, 1.8],
    )
    scale = [q.magnitude - math.log10(np.nanmedian(q.size)) for q in quakes]
    sizes = zip(*((f.ahead, np.nanmedian(f.size)) for f in (flights[n] for n in passed)))
    ahead, every = (span([math.log10(v) + sum(scale) / 2 for v in s], 1) for s in sizes)
    apart = round(abs(scale[1] - scale[0]), 1)
    check(
        f"like earthquakes of magnitude {ahead[0]} to {ahead[1]} ahead and {every[0]} to {every[1]} over all"
        f" stations; the two scales differ by {apart}",
        (ahead, every, apart) == ([4.7, 4.9], [3.8, 4.4], 0.4),
    )


def check_likeness(flights):
    """Compare the waves of the flights; returns those of the seven for the figure and their amplitudes."""
    like, shift = {}, {}
    for n, f in flights.items():
        f.wave, f.calm = bandpass(f.motion), bandpass(f.other)
        f.cut = segment(f.wave, f.t0)
        shift[n, n] = 0
    for a in flights:
        for b in flights:
            if a < b:
                like[a, b], shift[a, b] = likeness(flights[a].cut, flights[b].cut)
                like[b, a], shift[b, a] = like[a, b], -shift[a, b]
    pairs = [like[a, b] for a in SEVEN for b in SEVEN if a < b]
    check(
        f"Flights 3 to 6 and 9 to 11: correlation {min(pairs):.2f} to {max(pairs):.2f} in {len(pairs)} pairs"
        f" at {len(AHEAD)} stations, {FAR[AHEAD].min():.0f} to {FAR[AHEAD].max():.0f} km away",
        span(pairs) == [0.94, 0.98] and (len(pairs), len(AHEAD), *span(FAR[AHEAD], 0)) == (21, 9, 768, 3305),
    )
    other = [
        max(likeness(flights[g].cut, segment(f.calm, t))[0] for g in (6, 10, 16))
        for f in flights.values()
        for t in np.arange(1800, 2.5 * f.calm.shape[1] - 6000, 2400)
    ]
    check(
        f"Flights 6, 10 and 16 with {len(other)} comparison times: at most {max(other):.2f}",
        (len(other), round(max(other), 2)) == (576, 0.57),
    )
    eight = span([like[8, g] for g in SEVEN])
    alone = [round(max(like[n, g] for g in flights if g != n), 2) for n in (12, 13)]
    check(
        f"Flight 8 with the seven {eight[0]} to {eight[1]}, Flights 15 and 16 {like[15, 16]:.2f}; Flights 12"
        f" and 13 with any other at most {max(alone)}",
        eight == [0.82, 0.87] and round(like[15, 16], 2) == 0.95 and alone == [0.36, 0.44],
    )
    speeds = []
    for n in SEVEN:
        e = envelope(flights[n].motion, 50)[AHEAD]
        t = 5.0 * np.arange(e.shape[1]) - flights[n].t0 - 860
        near = [np.abs(t - d / 3.75) < 150 for d in FAR[AHEAD]]
        speeds.append(1 / np.polyfit(FAR[AHEAD], [t[w][x[w].argmax()] for x, w in zip(e, near)], 1)[0])
    check(
        f"50 s waves cross these stations at {min(speeds):.2f} to {max(speeds):.2f} km/s",
        span(speeds) == [3.76, 3.81],
    )
    k, early = NAMES.index("KVTX"), []
    for g in SEVEN:
        e = envelope(flights[g].motion, 50)[k]
        t = 5.0 * np.arange(len(e)) - flights[g].t0
        due = 860 + shift[6, g] + FAR[k] / SPEED[50]
        early.append(due - t[np.nanargmax(np.where((t >= 900) & (t <= 1320), e, 0))])
    most, near = max(shift[6, g] for g in SEVEN), arc(*SITE, LAT[k], LON[k])[0]
    angle = float(from_course(TOWARDS[k]))
    check(
        f"the seven are shifted by up to {most} s to match; KVTX, at {angle:.0f} degrees and {near:.0f} km"
        f" from the launch site, moves {min(early):.0f} to {max(early):.0f} s before the wave is due",
        (most, round(angle), round(near), span(early, 0)) == (32.5, -171, 187, [38, 128]),
    )
    for n, f in flights.items():
        f.late = shift[10, n]  # s after the wave of Flight 10
    cuts = [segment(flights[g].wave, flights[g].t0 + shift[6, g]) for g in SEVEN]
    average = np.ma.masked_invalid([c[:, 24:-24] for c in cuts]).mean(0)
    return cuts, 1000 * np.ma.abs(average).max(1).filled(np.nan) * spreading(FAR, 1000)


def match(a, b, parts):
    """Highest mean correlation over the given parts of the records for one common shift of up to 60 s, and
    that shift. The records in b begin 60 s earlier than those in a and end 60 s later."""
    mean = 0
    for i, part in parts.items():
        x = a[i, part] - a[i, part].mean()
        y = sliding_window_view(b[i, part[0] : part[-1] + 49], len(part))
        y = y - y.mean(1, keepdims=True)
        mean = mean + (y * x).sum(1) / np.sqrt((x**2).sum() * (y**2).sum(1)) / len(parts)
    return float(mean.max()), 2.5 * (int(mean.argmax()) - 24)


def check_climb_of_flight_7(flights):
    """The wave of the climb of Flight 7, where that of the listed event does not cover it: at stations which
    the two waves pass more than 100 s apart, up to 70 s before the wave of the event or 90 s after it on."""
    f, event, t = flights[7], listed_event(), 2.5 * np.arange(-76, 77)
    due = (event.time - f.liftoff).total_seconds() + arc(*event.place, LAT, LON)[0] / 3.75
    gap, parts = due - 860 - FAR / 3.75, {}  # s by which the wave of the event comes after that of the climb
    for i in AHEAD:
        if np.isfinite(f.cut[i]).all() and abs(gap[i]) > 100:
            free = t < gap[i] - 70 if gap[i] > 0 else t > gap[i] + 90
            parts[i] = np.flatnonzero(free & (np.abs(t) <= 130))
    first, later = [sum(gap[i] * s > 0 for i in parts) for s in (1, -1)]
    here = segment(f.wave, f.t0, 100)
    like = {n: match(flights[n].cut, here, parts) for n in (*SEVEN, 8)}
    other = []
    for g in flights.values():
        for s in np.arange(1800, 2.5 * g.calm.shape[1] - 6000, 1200):
            there = segment(g.calm, s, 100)
            if np.isfinite(there[list(parts)]).all():
                other.append(max(match(flights[n].cut, there, parts)[0] for n in (6, 10)))
    seven = span([like[n][0] for n in SEVEN])
    check(
        f"the climb of Flight 7 at {first} stations before the wave of the listed event and at {later} behind"
        f" it: correlation {seven[0]} to {seven[1]} with the seven, {len(other)} comparison times at most"
        f" {max(other):.2f} with Flights 6 and 10",
        (first, later, seven, len(other), round(max(other), 2)) == (3, 3, [0.83, 0.87], 719, 0.67),
    )
    f.late = like[10][1]


def check_lists(flights):
    for r, n, printed in zip(rows("lamont_gulf_events.csv"), (14, 16), ((12.8, 81), (14.2, 230))):
        after = seconds(r["time_ut"], flights[n].liftoff) / 60
        d = float(arc(*flights[n].place, float(r["latitude"]), float(r["longitude"]))[0])
        check(
            f"Lamont-Doherty entry {r['time_ut']}, magnitude {r['magnitude']}: {after:.1f} minutes after"
            f" Flight {n}, {d:.0f} km from the place in Table 1",
            (round(after, 1), round(d)) == printed and r["magnitude"] == "5.0",
        )
    copies = rows("lamont_copies.csv")
    spans = [(r["first_event_ut"], r["last_event_ut"]) for r in copies]
    seen = [n for n, f in flights.items() if any(a <= f.liftoff.isoformat() <= b for a, b in spans)]
    check(
        f"{len(copies) - 1} archived copies of the list and the page of 24 December 2026 cover only"
        f" Flights {' and '.join(map(str, seen))}",
        (len(copies), seen) == (105, [14, 16]),
    )
    different, gulf = (
        sum(int(r[k]) for r in copies) for k in ("not_on_an_earlier_page", "in_gulf_of_mexico")
    )
    check(
        f"they hold {different} different events, {gulf} of them in the Gulf of Mexico",
        (different, gulf) == (5660, 2)
        and all(int(r["events"]) >= int(r["not_on_an_earlier_page"]) for r in copies),
    )
    listed = rows("usgs_detections_after_liftoff.csv")
    near = [r for r in listed if 10 <= float(r["minutes_after"]) <= 20]
    share = [(int(r["detected"]), int(r["earthquakes"])) for r in rows("usgs_detector_share.csv")]
    small, large = share[0], share[4]
    check(
        f"USGS list of 2024 and 2025: {len(near)} entries 10 to 20 minutes after Flights 3 to 11; it holds"
        f" {small[0]} of {small[1]} earthquakes of magnitude 4.0 to 4.2 and {large[0]} of {large[1]} of 4.8"
        " to 5.0",
        (len(near), small, large) == (0, (6, 282), (65, 112)),
    )
    keys = ("flight", "minutes_after", "latitude", "longitude", "magnitude", "passed_quality_check")
    alone = [tuple(r[k] for k in keys) for r in listed if not r["matching_earthquake"]]
    check(
        f"{len(alone)} of its {len(listed)} entries within an hour after these lift-offs matches no"
        " earthquake and failed its quality check: "
        + ", ".join(
            f"magnitude {m} at {a} N {b[1:]} W, {t} minutes after Flight {n}" for n, t, a, b, m, _ in alone
        ),
        alone == [("8", "32.1", "23.02", "-78.70", "3.21", "False")],
    )


# ------------------------------------------------------------------ Section 5


def shock_minutes(km):
    """Minutes after lift-off when the shock wave of the climb reaches the sea at this distance."""
    return np.interp(km, *column("shock_arrival.csv", "distance_km", "seconds_after_liftoff")) / 60


def check_other_sources(flights):
    gaps = [seconds(q["time_ut"], f.liftoff) / 60 for f in flights.values() for q in f.quakes]
    before, after = -max(g for g in gaps if g < 0), min(g for g in gaps if g > 0)
    weakest = min(float(q["magnitude"]) for f in flights.values() for q in f.quakes)
    check(
        f"{len(gaps)} regional earthquakes of magnitude {weakest} or more: none from {before:.0f} minutes"
        f" before to {after:.0f} minutes after a lift-off",
        (len(gaps), weakest, round(before), round(after)) == (190, 4.3, 43, 87),
    )
    lead, clear = {}, []
    for r in rows("earthquakes_strong.csv"):
        n, distance = int(r["flight"]), arc(float(r["latitude"]), float(r["longitude"]), LAT, LON)[0]
        before = -seconds(r["time_ut"], flights[n].liftoff) / 60
        if before > 0:
            lead[n] = r["magnitude"], round(before)
            clear.append(round(before - float(distance.max()) / SPEED[50] / 60))
    check(
        "distant earthquakes before a lift-off: "
        + ", ".join(f"magnitude {m} by {t} minutes (Flight {n})" for n, (m, t) in lead.items()),
        lead == {4: ("5.9", 102), 9: ("5.8", 97), 13: ("6.0", 73), 16: ("5.5", 27)},
    )
    check(
        f"the waves of the first two had passed all stations {clear[0]} and {clear[1]} minutes before"
        " lift-off",
        clear[:2] == [46, 73],
    )
    found = []
    for name in ELSEWHERE:
        here = max(f.elsewhere[name][0] for f in flights.values())
        there = np.concatenate([f.elsewhere[name][1] for f in flights.values()])
        found.append((round(here, 2), int((there >= here).sum())))
    text = ", ".join(f"{name} {a} ({b})" for name, (a, b) in zip(ELSEWHERE, found))
    check(
        f"highest scores elsewhere and how many of {len(there)} comparison times reach them: {text}",
        found == [(0.17, 56), (0.14, 99), (0.14, 101)] and len(there) == 1089,
    )
    early, long = (3, 4, 5, 6), (9, 10, 11)
    stop = {n: int(flights[n].stop) for n in (*early, 7, 8, *long)}
    longer = span([stop[m] - stop[n] for m in long for n in early], 0)
    later = span([flights[m].late - flights[n].late for m in long for n in early], 1)
    check(
        f"the engines ran {longer[0]:.0f} to {longer[1]:.0f} s longer in Flights 9 to 11 than in Flights 3 to"
        f" 6, and the waves came {later[0]} to {later[1]} s later",
        [stop[n] for n in (*early, *long)] == [515, 517, 507, 507, 540, 537, 538]
        and (longer, later) == ([20, 33], [22.5, 32.5]),
    )
    sooner = span([stop[m] - stop[n] for m in long for n in (7, 8)], 0)
    apart = max(abs(flights[m].late - flights[n].late) for m in long for n in (7, 8))
    check(
        f"the engines began to fail {sooner[0]:.0f} to {sooner[1]:.0f} s earlier in Flights 7 and 8 than they"
        f" stopped in Flights 9 to 11, and the waves, compared in steps of 2.5 s, came {apart:.1f} s from"
        " theirs",
        (stop[7], stop[8], sooner, apart) == (459, 484, [53, 81], 0),
    )


def equal_pushes(speed, period=50):
    """Size of the waves ahead over that behind for equal pushes on the sea along the course, each at the
    calculated arrival of the shock wave. The speed is the phase velocity in km/s."""
    km, s = column("shock_arrival.csv", "distance_km", "seconds_after_liftoff")
    angle = np.radians(np.arange(181))[:, None]
    size = np.abs(np.exp(2j * np.pi / period * (s - km * np.cos(angle) / speed)).sum(1))
    return np.median(size[:61]) / np.median(size[120:])


def check_shock_wave(flights, passed):
    speed = [100 / 60 / float(shock_minutes(km + 50) - shock_minutes(km - 50)) for km in (400, 1000)]
    check(
        f"the shock wave of the climb moves over the sea at {speed[0]:.1f} km/s 400 km from the site and at"
        f" {speed[1]:.1f} km/s at 1000 km",
        [round(v, 1) for v in speed] == [2.1, 5.3],
    )
    push = span([equal_pushes(c) for c in (3.85, 3.95, 4.05)], 0)
    check(
        f"equal pushes along the course at these times give 50 s waves {push[0]:.0f} times larger ahead than"
        " behind, for phase velocities of 3.85 to 4.05 km/s",
        push == [20, 20],
    )
    lead = [flights[n].minutes - shock_minutes(arc(*SITE, *flights[n].place)[0]) for n in passed]
    other = np.concatenate([(f.after - shock_minutes(f.distance))[f.misses <= 0] for f in flights.values()])
    also, early = int(((other >= -2) & (other <= 1)).sum()), sum(v < -0.5 for v in lead)
    check(
        f"origins of the eight flights: {-min(lead):.1f} minutes before to {max(lead):.1f} minutes after its"
        f" arrival; from 2 before to 1 after also {also} of {len(other)} comparison times",
        span(lead, 1) == [-1.4, 0.1] and (also, len(other)) == (414, 1326),
    )
    check(f"{early} of these origins are more than half a minute before it", early == 5)


def check_barometers():
    windows = [r for r in rows("barometer_search.csv") if int(r["flight"]) > 1]
    felt = [(r["flight"], r["p"]) for r in windows if float(r["p"]) <= 0.05]
    first = {r["window_start_min"] for r in windows if r["station"] == "IU.TEIG"}
    check(
        f"barometers: p of 0.05 or less in {len(felt)} of {len(windows)} flights"
        + "".join(f", Flight {n} with {p}" for n, p in felt)
        + f"; the window at TEIG opens at minute {', '.join(sorted(first))}",
        (len(windows), felt, first) == (15, [("11", "0.0151")], {"23.5"}),
    )
    pressure, pulse, found, noise = np.load(DATA / "teig_pressure.npz"), {}, {}, {}
    t, f = np.arange(23400) - 10799.029, np.fft.rfftfreq(23400)
    band = np.exp(-((14 * f) ** 8)) * (1 - np.exp(-((90 * f) ** 8)))  # periods of about 15 to 90 s

    def largest(y, liftoff):
        """Largest pulse from minute 19 to 22: size over the noise before it, size in Pa, minute."""
        window = (t >= liftoff + 1140) & (t < liftoff + 1320)
        noise = np.sqrt((y[(t >= liftoff - 1200) & (t < liftoff + 900)] ** 2).mean())
        k = np.where(window, np.abs(y), 0).argmax()
        return abs(y[k]) / noise, abs(y[k]), (t[k] - liftoff) / 60

    for n in (12, 13, 14, 15, 16):
        x, day = 0.007362 * pressure[f"flight{n}"], pressure[f"flight{n}_day"]  # Pa per count
        y = np.fft.irfft(np.fft.rfft((x - x.mean(1, keepdims=True)) * np.hanning(23400) ** 0.1) * band, 23400)
        launch = y[list(day).index(0)]
        clear, size, minute = largest(launch, 0)
        noise[n] = round(size / clear, 2)
        starts = np.arange(t[0] + 1500, t[-1] - 1600, 300)
        other = [largest(a, s)[0] for d, a in zip(day, y) for s in starts if d or not -5400 < s < 7200]
        found[n] = round(size, 1), round(minute, 1), sum(v >= clear for v in other), len(other)
        pulse[n] = launch[(t > 1080) & (t < 1380)]
    pulses = [
        f"Flight {n} {a} Pa at {b} (as clear at {c} of {d} comparison times)"
        for n, (a, b, c, d) in found.items()
    ]
    print("\n".join("    " + p for p in pulses))
    check(
        "these are the largest pulses at TEIG, at minute 19 to 22",
        found
        == {
            12: (4.3, 21.7, 150, 366),
            13: (1.0, 19.8, 0, 434),
            14: (1.0, 20.4, 0, 434),
            15: (1.1, 20.2, 6, 434),
            16: (1.4, 20.8, 7, 366),
        },
    )
    calm = sorted(noise, key=noise.get)[:3]
    check(
        "noise before these pulses: "
        + ", ".join(f"{v} Pa (Flight {n})" for n, v in noise.items())
        + "; lowest in Flights {}, {} and {}".format(*sorted(calm)),
        sorted(calm) == [13, 14, 15] and max(noise[n] for n in calm) < 0.1 < 0.2 < min(noise[12], noise[16]),
    )
    early = span([float(min(first)) - found[n][1] for n in (13, 14, 15)], 1)
    same = [
        max(np.corrcoef(pulse[14][60:240], np.roll(pulse[n], s)[60:240])[0, 1] for s in range(-60, 61))
        for n in (13, 15)
    ]
    check(
        f"those of Flights 13, 14 and 15 came {early[0]} to {early[1]} minutes before the window opened and"
        f" agree in shape, with correlations of {same[0]:.2f} and {same[1]:.2f}",
        early == [3.1, 3.7] and [round(s, 2) for s in same] == [0.90, 0.95],
    )


# ------------------------------------------------------------------ Section 6

AIR = column("standard_atmosphere.csv", "height_km", "temperature_k", "molar_mass_g_mol")
LAST = RADIUS + 146  # km from the centre of the Earth to the ship at its last signal
GROUND = 0.4651 * math.cos(math.radians(24.5))  # km/s, speed of the turning Earth there


def listed_event():
    """The entry of the Global CMT catalogue."""
    lines = (DATA / "gcmt_C202501162254A.txt").read_text().splitlines()
    head, used, centroid = lines[0].split(), lines[1].replace(":", " ").split(), lines[2].split()
    time = datetime.strptime(f"{head[1]} {head[2]}", "%Y/%m/%d %H:%M:%S.%f")
    moment = float(lines[4].split()[10]) * 10.0 ** int(lines[3].split()[0])  # dyne cm
    rr, tt, pp, rt, rp, tp = map(float, lines[3].split()[1::2])  # in units of 10^23 dyne cm
    axes = lines[4].split()  # three times value, dip and direction, after a first word
    return SimpleNamespace(
        name=used[0],
        time=time + timedelta(seconds=float(centroid[1])),
        place=(float(centroid[3]), float(centroid[5])),
        magnitude=2 / 3 * (math.log10(moment) - 16.1),
        surface=int(used[6]),  # number of stations with surface waves
        body=int(used[2]),  # and with body waves
        tensor=np.array([[rr, rt, rp], [rt, tt, tp], [rp, tp, pp]]),  # r up, t south, p east
        axes=sorted((float(axes[k]), float(axes[k + 1])) for k in (1, 4, 7)),  # value, dip in degrees
    )


def shock_at_sea(t, km, height, speed):
    """When and at what distance the shock wave of a body at this height and level speed reaches the sea."""
    z = np.arange(0.125, height, 0.25)
    c = np.sqrt(1.4 * 8.314 * np.interp(z, *AIR[:2]) / np.interp(z, AIR[0], AIR[2]) / 1000)  # km/s
    s = c / speed
    down = np.sqrt(1 - s**2)
    return t + (0.25 / (c * down)).sum(), km + (0.25 * s / down).sum()


def fall(speed, climb, km):
    """Free fall of the ship from its last signal: second, distance, height and speed over ground."""
    t, r, path = 506.0, LAST, []
    turning = (speed * r / RADIUS + GROUND) * r
    while r > RADIUS + 60:
        u = turning / r
        over = u * RADIUS / r - GROUND
        path.append((t, km, r - RADIUS, over))
        climb += (u * u / r - 398600.4 / r**2) * 0.5
        r, km, t = r + climb * 0.5, km + over * 0.5, t + 0.5
    return np.array(path[::4])


def arrival(speed, climb, start, km):
    """Minute when the shock wave of such a fall reaches the sea at this distance, minute and height when it
    left the ship."""
    path = fall(speed, climb, start)
    sea = np.array([shock_at_sea(*p) for p in path])
    k = sea[:, 1].argsort()
    return [float(np.interp(km, sea[k, 1], x[k])) for x in (sea[:, 0] / 60, path[:, 0] / 60, path[:, 2])]


def check_fall(f):
    """The listed event, and when the shock wave of the falling ship reaches the sea at its place."""
    event, flown = listed_event(), (1050, 1125, 1200)  # km to the last signal
    minute = (event.time - f.liftoff).total_seconds() / 60
    km, aside = along_across(*event.place, nearest_course(*event.place, f.inclination))
    check(
        f"Global CMT entry {event.name}: magnitude {event.magnitude:.2f}, surface waves of {event.surface}"
        f" stations, body waves of {event.body}",
        (round(event.magnitude, 2), event.surface, event.body) == (4.75, 81, 2),
    )
    check(
        f"centroid {event.time:%H:%M:%S}, {event.place[0]} N {-event.place[1]} W: {minute:.1f} minutes after"
        f" the lift-off, {km:.0f} km from the site, {aside:.0f} km beside the course",
        (round(minute, 1), round(km), round(aside)) == (17.2, 2125, 1),
    )
    tilted = [along_across(*event.place, courses(f.inclination + k)[1])[1] for k in (-0.1, 0.1)]
    move = round(float(np.ptp(tilted)) / 2)
    check(
        f"0.1 degrees of the inclination of {f.inclination} degrees move the course there by {move} km",
        (f.inclination, move) == (26.4, 23),
    )
    value, axis = np.linalg.eigh(event.tensor)
    dip = math.degrees(math.asin(abs(axis[0, 0])))
    check(
        f"its moment tensor has the principal values {value[0]:.2f}, {dip:.0f} degrees from the horizontal,"
        f" and {value[1]:.2f} and {value[2]:.2f} across it, as listed",
        ([round(float(v), 2) for v in value], round(dip)) == ([-2.16, 0.96, 1.2], 82)
        and np.allclose(value, [v for v, _ in event.axes], atol=0.002)
        and event.axes[0][1] == 82,
    )
    falls = [
        arrival(speed, climb, start, km)
        for speed in (5.7, 5.9, 6.1)
        for climb in (0, 0.05, 0.1, 0.15, 0.2)
        for start in flown
    ]
    reach = span([a[0] for a in falls], 1)
    check(
        f"the shock wave of {len(falls)} calculated falls reaches the sea there at minute {reach[0]} to"
        f" {reach[1]}",
        (len(falls), reach) == (45, [16.3, 18.7]),
    )
    _, left, height = zip(*(a for a in falls if abs(a[0] - minute) < 0.3))
    check(
        f"within 0.3 minutes of minute {minute:.1f} if it left the ship {min(height):.0f} to"
        f" {max(height):.0f} km up, {min(left):.1f} to {max(left):.1f} minutes after lift-off",
        span(height, 0) == [103, 118] and span(left, 1) == [10.9, 11.6],
    )
    speed = math.sqrt(398600.4 * (2 / LAST - 2 / (RADIUS - 3170 + LAST)))  # orbit from -3170 to 146 km
    speed = (speed - GROUND) * RADIUS / LAST
    early = [minute - arrival(speed, 0, start, km)[0] for start in flown]
    rates = np.arange(0, 0.101, 0.01)
    needed = [np.interp(minute, [arrival(speed, c, start, km)[0] for c in rates], rates) for start in flown]
    check(
        f"in the published orbit the ship has {speed:.1f} km/s over ground; in level flight the shock wave"
        f" comes {min(early):.1f} to {max(early):.1f} minutes too early, at climb rates of"
        f" {min(needed):.2f} to {max(needed):.2f} km/s in time",
        (round(speed, 1), span(early, 1), span(needed)) == (5.8, [0.3, 0.7], [0.03, 0.06]),
    )


def check_body_waves():
    """Motion at 2 to 8 Hz after the listed event and after real earthquakes."""
    records, ratio, jump, first = np.load(DATA / "bahamas_2025-01-16.npz"), {}, {}, {}
    for r in rows("bahamas_stations.csv"):
        x, rate = records[r["station"]].astype(float), int(r["samples_per_second"])
        d, t = int(r["distance_km"]), np.arange(len(x)) / rate + float(r["start_s"])
        y = sosfiltfilt(butter(4, [2, 8], "bandpass", fs=rate, output="sos"), x - x.mean())
        y = np.convolve(np.abs(hilbert(y)), np.ones(rate) / rate, "same")
        noise = np.median(y[(t >= -600) & (t <= -60)])
        loud = t[(t > -300) & (y > 20 * noise)]
        if r["station"] == "MSNH":  # the nearest of the five
            low, due = t[(x < 0.995 * x.min()) & (t > 0) & (t < 300)], (d / 4.5, d / 4.0)
        if len(loud):
            jump[r["station"]] = round(d / 8 - loud[0])
            for s in t[y > 1000 * noise][:1]:
                first[r["station"]] = round(-s / 60)
        else:
            ratio[r["station"]] = d, round(float(y[(t >= d / 8 - 10) & (t <= d / 3)].max() / noise), 1)
    check(
        "2 to 8 Hz, wave over noise: "
        + ", ".join(f"{s} {v} at {d} km" for s, (d, v) in ratio.items())
        + "; "
        + ", ".join(
            f"the record of {s} jumps {v} s before the first wave could arrive" for s, v in jump.items()
        ),
        ratio
        == {
            "MTDJ": (526, 1.7),
            "SDDR": (685, 2.3),
            "DWPF": (772, 2.6),
            "MSNH": (462, 2.6),
            "CAPH": (562, 2.4),
        }
        and jump == {"GTBY": 58},
    )
    low = span(low, 0) if len(low) else [0, 0]
    check(
        f"the record of GTBY has its first jump {first.get('GTBY')} minutes before the event; that of MSNH is"
        f" at the end of its range from {low[0]:.0f} to {low[1]:.0f} s after it, when waves of 4.5 to 4.0"
        f" km/s are due ({due[0]:.0f} to {due[1]:.0f} s)",
        first == {"GTBY": 13} and low == [97, 128] and span(due, 0) == [103, 116],
    )
    readings = rows("caribbean_earthquake_readings.csv")
    real = np.array([float(r["ratio"]) for r in readings if r["dead_channel"] == "no"])
    size, events = span([float(r["magnitude"]) for r in readings], 1), len({r["time_ut"] for r in readings})
    quiet, haiti = (
        np.array([float(r["ratio"]) for r in readings if r["station"] in s])
        for s in (("MTDJ", "SDDR"), ("MSNH", "CAPH"))
    )
    place = dict(zip(NAMES, zip(LAT, LON)))
    away = np.array(
        [
            arc(float(r["latitude"]), float(r["longitude"]), *place[r["station"]])[0]
            for r in readings
            if r["station"] in ("MTDJ", "SDDR")
        ]
    )
    far = quiet[away >= 400]
    check(
        f"earthquakes {away.min():.0f} to {away.max():.0f} km from MTDJ and SDDR: 10 or more in"
        f" {(quiet >= 10).sum()} of {len(quiet)} readings, median {np.median(quiet):.0f}; from 400 km on"
        f" {(far >= 10).sum()} of {len(far)}, median {np.median(far):.0f}; at MSNH and CAPH"
        f" {(haiti >= 10).sum()} of {len(haiti)}",
        ((quiet >= 10).sum(), len(quiet), round(np.median(quiet))) == (30, 33, 56)
        and span(away, 0) == [175, 796]
        and ((far >= 10).sum(), len(far), round(np.median(far))) == (23, 26, 39)
        and ((haiti >= 10).sum(), len(haiti)) == (2, 10),
    )
    counts = [(int((real >= 10).sum()), n) for n in (len(readings), len(real))]
    reached, short = [f"{a} of {n}" for a, n in counts], math.ceil(0.8 * counts[0][1]) - counts[0][0]
    without = [s for s in ratio if s not in {r["station"] for r in readings}]
    check(
        f"{events} earthquakes of magnitude {size[0]} to {size[1]}: 10 or more in {reached[0]} readings,"
        f" {short} too few for four in five, {reached[1]} without a dead channel; no readings for"
        f" {', '.join(without)}",
        (events, size, without) == (28, [4.3, 4.9], ["DWPF"])
        and (reached, short) == (["117 of 148", "117 of 142"], 2),
    )


def check_catalogue(flights):
    """Entries of the Global CMT catalogue in the region, and how many of them follow a flight."""
    months = rows("gcmt_months.csv")
    first, last, events = months[0]["month"], months[-1]["month"], [r["event"] for r in months if r["event"]]
    every, alone, region, both, after = (sum(int(r[k]) for r in months) for k in list(months[0])[1:-1])
    check(
        f"Global CMT, {first} to {last}: {every} entries, {alone} located by the surface-wave detector; in"
        f" the region {region} and {both}",
        (first, last, every, alone, region, both) == ("2023-01", "2026-08", 9415, 364, 82, 1),
    )
    flown = sum(first <= f.liftoff.isoformat()[:7] <= last for f in flights.values())
    odds = len(months) * 30.44 * 1440 / (40 * flown)
    check(
        f"{after} entry of the region within 40 minutes after one of {flown} lift-offs, {', '.join(events)};"
        f" the chance for one event at a random time is 1 in {odds:.0f}, for any of the {region} 1 in"
        f" {odds / region:.0f}",
        (after, flown, events) == (1, 13, [listed_event().name])
        and (round(odds, -2), round(odds / region)) == (3700, 45),
    )


# ------------------------------------------------------------------ Figures

INK, WARM, GREY, PALE = "#173757", "#c8501e", "#6b6b6b", "#e6e6e6"


def prepare():
    import logging
    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "cmr10",
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "font.size": 9.5,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
        }
    )
    return plt


def save(fig, name):
    (HERE / "figures").mkdir(exist_ok=True)
    nothing = {"CreationDate": None, "Creator": None, "Producer": None}
    fig.savefig(HERE / "figures" / name, bbox_inches="tight", pad_inches=0.03, metadata=nothing)
    print(f"figures/{name} written")


def figure_sources(plt, flights):
    """Map of the sources, and the score of each flight among those of its comparison times."""
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(5.84, 1.41), gridspec_kw={"width_ratios": [1.236, 1], "wspace": 0.23}
    )
    fig.subplots_adjust(0, 0, 1, 1)
    coast = np.load(DATA / "coastline.npz")
    edges = np.r_[0, np.cumsum(coast["n"])]
    for i, j in zip(edges, edges[1:]):
        a.fill(*coast["xy"][i:j].T, color=PALE, lw=0)
    for inclination in (26.5, 30.5):
        lat, lon = on_course(courses(inclination)[1], np.linspace(0, 2500, 100))
        a.plot(lon, lat, color=GREY, lw=0.8, zorder=1)
    a.plot(SITE[1], SITE[0], "^", ms=5, color=INK)
    a.text(SITE[1] + 0.1, SITE[0] + 0.6, "launch site", color=INK, fontsize=8.5)
    draw = random.Random(2)
    for n, f in flights.items():
        style = {"ms": 5, "mfc": WARM if f.p <= 0.01 else "white", "mec": WARM, "mew": 1}
        if n > 1:
            a.plot(f.place[1], f.place[0], "o", zorder=4, **style)
        near = f.scores[f.misses <= 0]
        b.plot([n + 0.5 * draw.random() - 0.25 for _ in near], near, ".", ms=2, mew=0, color=GREY)
        b.plot(n, f.score, "o", **style)
    for n, dx, dy in ((3, -0.8, 0.0), (7, 0.0, 0.9), (8, 0.8, 0.0), (12, 0.0, -0.9)):
        lat, lon = flights[n].place
        a.text(lon + dx, lat + dy, n, color=WARM, ha="center", va="center", fontsize=8.5)
    for r in rows("lamont_gulf_events.csv"):
        a.plot(float(r["longitude"]), float(r["latitude"]), "x", ms=5.5, mew=1.2, color=INK, zorder=5)
    a.plot(*listed_event().place[::-1], "+", ms=7, mew=1.2, color=INK, zorder=5)
    a.set(xlim=(-99, -74.6), ylim=(19.7, 30.51), aspect=1 / math.cos(math.radians(24.5)))
    a.set_xticks([-95, -90, -85, -80, -75], [rf"{k}$\degree$W" for k in (95, 90, 85, 80, 75)])
    a.set_yticks([20, 25, 30], [rf"{k}$\degree$N" for k in (20, 25, 30)])
    b.set(xlim=(0.3, 16.7), ylim=(0, 0.7), xticks=range(2, 17, 2), xlabel="flight", ylabel="score")
    a.set_title("(a) Sources", loc="left", fontsize=9.5)
    b.set_title("(b) Scores", loc="left", fontsize=9.5)
    b.spines[["top", "right"]].set_visible(False)
    save(fig, "sources.pdf")


def figure_waves(plt, flights, quake, cuts, peak):
    """Ground motion of the seven flights, the same hours two days later, and amplitude against direction."""
    fig, axes = plt.subplots(
        1, 3, figsize=(4.85, 1.62), gridspec_kw={"width_ratios": [1, 1, 1.55], "wspace": 0.1}
    )
    fig.subplots_adjust(0, 0, 1, 1)
    calm = []
    for f in (flights[n] for n in SEVEN):
        calm.append(segment(f.calm, (f.liftoff + timedelta(days=2) - f.day).total_seconds()))
    shown = {
        "061Z": "Florida",
        "MTDJ": "Jamaica",
        "SDDR": "Dominican Rep.",
        "SJG": "Puerto Rico",
        "BBGH": "Barbados",
    }
    for x, group, colour in ((axes[0], cuts, WARM), (axes[1], calm, INK)):
        for k, name in enumerate(shown):
            i = NAMES.index(name)
            for c in group:
                x.plot(2.5 * np.arange(-76, 77), c[i] * spreading(FAR[i], 1000) - k, color=colour, lw=0.6)
        x.set(xlim=(-190, 190), ylim=(-4.6, 0.6), yticks=[], xticks=[-120, 0, 120], xlabel="time (s)")
        x.spines[["top", "left", "right"]].set_visible(False)
    for k, (name, place) in enumerate(shown.items()):
        d = FAR[NAMES.index(name)]
        axes[0].text(-205, -k, f"{place}\n{d:.0f} km", ha="right", va="center", fontsize=8.5, linespacing=1.1)
    axes[1].plot([160, 160], [-0.75, -0.25], color=INK, lw=1.2)
    axes[1].text(145, -0.5, "0.5 $\\mu$m", ha="right", va="center", fontsize=8.5)
    c, (_, angle) = axes[2], arc(*quake.place, LAT, LON)
    c.plot(
        from_course(angle), quake.size * spreading(1500, 1000), "o", ms=3.5, mfc="white", mec=GREY, mew=0.8
    )
    c.plot(from_course(TOWARDS), peak, "o", ms=4, color=WARM, mew=0)
    c.set(yscale="log", xlim=(-190, 190), ylim=(6, 1200), xticks=[-180, -90, 0, 90, 180])
    c.set(xlabel="angle from the course (degrees)", ylabel="amplitude (nm)")
    c.spines[["top", "left"]].set_visible(False)
    c.plot(-174, 850, "o", ms=4, color=WARM, mew=0)
    c.plot(-174, 600, "o", ms=3.5, mfc="white", mec=GREY, mew=0.8)
    c.text(-162, 850, "seven flights", color=WARM, va="center", fontsize=8.5)
    c.text(-162, 600, "earthquake", color="#6b6b6b", va="center", fontsize=8.5)
    c.yaxis.tick_right()
    c.yaxis.set_label_position("right")
    for x, title in zip(axes, ("(a) Seven flights", "(b) Two days later", "(c) Amplitude at 1000 km")):
        x.set_title(title, loc="left", fontsize=9.5)
    save(fig, "waves.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figures")
    arguments = parser.parse_args()
    flights, quakes = load_flights(), load_quakes()
    run_searches(flights)
    passed = [n for n, f in flights.items() if f.role == "test" and f.p <= 0.01]
    print("Section 3. Search for a source")
    check_sources(flights, passed)
    check_known_earthquakes(quakes)
    print("\nSection 4. The waves")
    check_direction(flights, quakes, passed)
    cuts, peak = check_likeness(flights)
    check_climb_of_flight_7(flights)
    check_lists(flights)
    print("\nSection 5. Other explanations and the cause")
    check_other_sources(flights)
    check_shock_wave(flights, passed)
    check_barometers()
    print("\nSection 6. The event of 16 January 2025 near the Bahamas")
    check_fall(flights[7])
    check_body_waves()
    check_catalogue(flights)
    if arguments.figures:
        print()
        plt = prepare()
        figure_sources(plt, flights)
        figure_waves(plt, flights, quakes[1], cuts, peak)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
