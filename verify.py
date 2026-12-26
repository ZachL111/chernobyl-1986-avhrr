#!/usr/bin/env python3
"""Verifier for "Heat at the Chernobyl Reactor in a Weather Satellite Image of
26 April 1986".

Recomputes the following numbers of the paper from the files in data/:

  Section 2  two original lines unpacked, the words with known content, the
             calibration, the place of the reactor and the shores
  Section 4  the noon of 25 and 26 April at the reactor, from the raw counts
  Section 5  the comparison places, measured again from their raw counts, the
             random places and the hot spots of the whole images, from tables
  Section 6  the strength of the source, its power, the limits of its
             temperature, and the decay heat of the core
  Section 7  mirrored sunlight, and the search for a plume
  Section 8  the night pass, the recorder of the satellite and later passes

Usage:
    python3 -I -B verify.py

Python 3.9 or later with NumPy. Takes a few seconds.
"""
import csv
import math
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"

SITE = (51.3896, 30.0990)               # reactor 4, degrees north and east
EXPLOSION = 21 * 3600 + 23 * 60 + 45    # UTC seconds of 25 April
HOTTEST = {25: (1191, 697), 26: (1083, 909)}    # element nearest to the source on each day, line and sample
SYNC = [644, 367, 860, 413, 527, 149]   # first six words of every line

# Calibration of the AVHRR on NOAA-9, as in pygac 1.4
C1, C2 = 1.1910427e-5, 1.4387752
CHANNEL = {3: dict(nu=2690.0451, a=1.8778246, s=0.99711057, space=0.0, b=(0.0, 0.0, 0.0)),
           4: dict(nu=930.5023, a=0.51084029, s=0.99864484, space=-5.53, b=(5.24, -0.1136, 0.0006033)),
           5: dict(nu=845.75, a=0.3877803, s=0.99888026, space=-3.06, b=(2.42, -0.0469, 0.0002198))}
THERMOMETERS = (277.018, 276.75, 276.862, 276.546)      # K at a reading of 0, then 0.05128 K per count
VISIBLE = {1: (0.107, 4.694, 0.51, 38.0), 2: (0.121, 1.147, 0.428, 40.0)}
YEARS = 1986 + 116 / 365 - (1984 + 347.97 / 366)        # since the launch
UNIT = CHANNEL[3]["nu"] ** 2 * 1e-7     # mW/(m2 sr cm-1) to W/(m2 sr um) in channel 3
STEFAN = 5.670374e-8

FRAMES = (dict(), dict(inner=3, outer=15), dict(inner=8, outer=40), dict(drop=3.0), dict(drop=10.0))
AIR = (0.80, 0.95)                      # part of the light of channel 3 that reaches the satellite

passed, failed = [], []


def check(label, value, expected, tolerance=None):
    """Compares a recomputed value, or a tuple of values, with the paper. A tuple may have a tolerance for each value."""
    if tolerance is None:
        good, shown = value == expected, value
    else:
        values, printed = np.atleast_1d(value).astype(float), np.atleast_1d(expected).astype(float)
        good = len(values) == len(printed) and all(abs(a - b) <= t for a, b, t in zip(values, printed, np.broadcast_to(tolerance, values.shape)))
        shown = " ".join(f"{a:.4g}" if abs(a) >= 1000 else f"{a:.3f}" for a in values)
    (passed if good else failed).append(label)
    note = "" if good else f", the paper has {expected}"
    print(f"  [{'PASS' if good else 'FAIL'}] {label}: {shown}{note}")


def table(name):
    with open(DATA / name, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def scatter(values):
    """1.48 times the median distance from the median."""
    return 1.4826 * float(np.median(abs(values - np.median(values))))


def kilometres(place, latitude, longitude):
    """East and north offset from a place."""
    middle = np.radians((place[0] + latitude) / 2)
    return (longitude - place[1]) * 111.32 * np.cos(middle), (latitude - place[0]) * 111.19


# ---------------------------------------------------------------------------
# From counts to temperatures
# ---------------------------------------------------------------------------

def radiance(temperature, channel):
    k = CHANNEL[channel]
    return C1 * k["nu"] ** 3 / (np.exp(C2 * k["nu"] / (k["a"] + k["s"] * temperature)) - 1)


def temperature(light, channel):
    k = CHANNEL[channel]
    with np.errstate(invalid="ignore", divide="ignore"):        # very cold cloud gives no light in channel 3
        return (C2 * k["nu"] / np.log(1 + C1 * k["nu"] ** 3 / light) - k["a"]) / k["s"]


def running_mean(values, width=51):
    ones, good = np.ones(width), np.isfinite(values)
    return np.convolve(np.where(good, values, 0), ones, "same") / np.convolve(good.astype(float), ones, "same")


def reflectance(counts, channel):
    """In units of a white surface with the Sun overhead."""
    s0, s1, s2, dark = VISIBLE[channel]
    return s0 * (100 + s1 * YEARS + s2 * YEARS ** 2) / 1e4 * (np.asarray(counts, float) - dark)


def physical(counts, slope, offset):
    """Radiance of channel 3 in W/(m2 sr um), temperatures of channels 3 to 5, reflectance of 1 and 2."""
    out = {f"R{c}": reflectance(counts[:, :, c - 1], c) for c in (1, 2)}
    for c in (3, 4, 5):
        light = slope[c][:, None] * counts[:, :, c - 1] + offset[c][:, None]
        b = CHANNEL[c]["b"]
        light = light + b[0] + b[1] * light + b[2] * light ** 2
        out[f"T{c}"] = temperature(light, c)
        if c == 3:
            out["L3"] = light * UNIT
    return out


class Noon:
    """The surroundings of the reactor in one noon image: 121 by 121 elements of raw counts, calibrated here."""

    def __init__(self, day):
        z = np.load(DATA / f"noon_{day}_april.npz")
        self.day, self.first, self.counts = day, (int(z["first_line"]), int(z["first_sample"])), z["counts"].astype(int)
        self.latitude, self.longitude = z["latitude"].astype(float), z["longitude"].astype(float)
        self.water, self.seconds = z["water"].astype(float), z["seconds"]
        self.reactor = float(z["reactor_line"]), float(z["reactor_sample"])
        self.satellite = tuple(float(z[k]) for k in ("satellite_zenith", "satellite_azimuth", "satellite_distance_km"))
        readings = z["thermometers"].astype(float).mean(1)
        self.target = np.full(len(readings), np.nan)            # four thermometers in turn, every fifth line is empty
        for empty in np.flatnonzero(readings < 50):
            for k in range(1, 5):
                if empty + k < len(readings) and 200 < readings[empty + k] < 500:
                    self.target[empty + k] = THERMOMETERS[k - 1] + 0.05128 * readings[empty + k]
        self.target = running_mean(self.target)
        lines = slice(self.first[0] - int(z["telemetry_first_line"]), None)
        lines = slice(lines.start, lines.start + len(self.counts))
        self.slope, self.offset = {}, {}
        for c in (3, 4, 5):
            warm = running_mean(np.median(z["target"][:, :, c - 3].astype(float), 1))
            cold = running_mean(np.median(z["space"][:, :, c - 3].astype(float), 1))
            slope = (radiance(self.target, c) - CHANNEL[c]["space"]) / (warm - cold)
            self.slope[c], self.offset[c] = slope[lines], (CHANNEL[c]["space"] - slope * cold)[lines]
        self.target = self.target[lines]
        self.data = physical(self.counts, self.slope, self.offset)

    def at(self, place):
        """Row and column in the cut-out of a line and sample of the file."""
        return place[0] - self.first[0], place[1] - self.first[1]

    def find(self, latitude, longitude):
        """Line and sample at which a place is seen, from the positions of the elements."""
        i, j = np.unravel_index(np.hypot(*kilometres((latitude, longitude), self.latitude, self.longitude)).argmin(), self.water.shape)
        here = np.array([i, j], float)
        for _ in range(5):
            i, j = int(here[0]), int(here[1])
            corner, down, right = ((self.latitude[p], self.longitude[p]) for p in ((i, j), (i + 1, j), (i, j + 1)))
            steps = np.array([kilometres(corner, *down), kilometres(corner, *right)]).T
            here = np.array([i, j]) + np.linalg.solve(steps, kilometres(corner, latitude, longitude))
        return self.first[0] + here[0], self.first[1] + here[1]

    def ground(self, line, sample):
        """Latitude and longitude of a line and sample, which may be broken numbers."""
        y, x = line - self.first[0], sample - self.first[1]
        i, j = int(y), int(x)
        u, v = y - i, x - j
        return tuple((1 - u) * (1 - v) * g[i, j] + u * (1 - v) * g[i + 1, j] + (1 - u) * v * g[i, j + 1] + u * v * g[i + 1, j + 1]
                     for g in (self.latitude, self.longitude))

    def spacing(self):
        """Distance on the ground between two lines and between two samples at the reactor, km."""
        a, b = (int(v) for v in self.at(self.reactor))
        corner = self.latitude[a, b], self.longitude[a, b]
        return (float(np.hypot(*kilometres(corner, self.latitude[a + 1, b], self.longitude[a + 1, b]))),
                float(np.hypot(*kilometres(corner, self.latitude[a, b + 1], self.longitude[a, b + 1]))))


# ---------------------------------------------------------------------------
# The measure of Section 3
# ---------------------------------------------------------------------------

def measure(data, water, row, col, good=None, inner=5, outer=25, drop=6.0, wet=0.05, visible=True):
    """Excess of channel 3 over the value expected from the other channels, fitted on the clear dry land of a frame."""
    a, b = int(round(row)), int(round(col))
    y, x = np.mgrid[a - outer:a + outer + 1, b - outer:b + outer + 1]
    distance = np.maximum(abs(y - a), abs(x - b))
    light, t4, t5 = data["L3"][y, x], data["T4"][y, x], data["T5"][y, x]
    fine = np.isfinite(light) & np.isfinite(t4) & np.isfinite(t5)
    if good is not None:
        fine &= good[y]
    dry, frame = water[y, x] < wet, distance > inner
    top = np.percentile(t4[fine & frame & dry], 80)
    land = fine & dry & frame & (t4 > top - drop)
    parts = [np.ones(t4.shape), t4 - top, t4 - t5]
    if visible:
        parts += [data["R1"][y, x] * 100, data["R2"][y, x] * 100]
    parts, keep = np.stack(parts, -1), land.copy()
    for _ in range(6):
        fit = np.linalg.lstsq(parts[keep], light[keep], rcond=None)[0]
        rest = light - parts @ fit
        noise = scatter(rest[keep])
        keep = land & (abs(rest) < 3.5 * noise)
    box = np.where((distance <= 1) & fine, rest, -np.inf)
    k = np.unravel_index(box.argmax(), box.shape)
    return dict(excess=float(box[k]), noise=noise, ratio=float(box[k]) / noise, row=int(y[k]), col=int(x[k]),
                top=float(top), rest=rest, y=y, x=x, land=land, box=float(rest[distance <= 1].sum()))


def against_neighbours(values, water, i, j):
    """An element minus the mean of its dry neighbours."""
    near = [values[i + u, j + v] for u in (-1, 0, 1) for v in (-1, 0, 1) if (u or v) and water[i + u, j + v] < 0.1]
    return float(values[i, j] - np.mean(near))


def on_clear_land(noon, m, values):
    """The same difference at all clear dry places of the frame."""
    out = []
    for i, j in zip(m["y"][m["land"]], m["x"][m["land"]]):
        square = np.s_[i - 1:i + 2, j - 1:j + 2]
        if noon.water[square].max() < 0.1 and noon.data["T4"][square].min() > 292:
            out.append(against_neighbours(values, noon.water, i, j))
    return np.array(out)


# ---------------------------------------------------------------------------
# A point source seen through the field of view
# ---------------------------------------------------------------------------

def planck(kelvin, channel):
    """Radiance of a black surface at the middle of a channel, W/(m2 sr um)."""
    um = 1e4 / CHANNEL[channel]["nu"]
    return 1.191043e8 / (um ** 5 * (np.exp(14387.75 / (um * kelvin)) - 1))


def seen_through(offset, width, blur):
    """Response of elements at a distance from the source, for a field of view of this width with soft edges."""
    erf = np.vectorize(math.erf)
    return 0.5 * (erf((offset + width / 2) / (blur * 2 ** 0.5)) - erf((offset - width / 2) / (blur * 2 ** 0.5)))


def point_source(noon, m, centre, view, blur, fixed=None):
    """Fits place, strength and level of a point source to 5 by 5 elements. Returns strength, line, sample, chi square,
    error of the strength, and strength times the area of the field of view in km2."""
    zenith, _, distance = noon.satellite
    line, sample = noon.spacing()
    tilt = math.cos(math.radians(zenith))
    wide = view * distance / line, view * distance / tilt / sample
    c = noon.at(centre)
    use = (abs(m["y"] - c[0]) <= 2) & (abs(m["x"] - c[1]) <= 2)
    rest = m["rest"][use].reshape(5, 5)
    rows, cols = c[0] + np.arange(-2, 3), c[1] + np.arange(-2, 3)

    def solve(lines, samples):
        a = seen_through(rows[None, :] - lines[:, None], wide[0], blur)
        b = seen_through(cols[None, :] - samples[:, None], wide[1], blur)
        p = a[:, None, :, None] * b[None, :, None, :]
        mean, squares = p.mean((2, 3)), (p ** 2).sum((2, 3))
        spread = squares - 25 * mean ** 2
        strength = ((p * rest).sum((2, 3)) - 25 * mean * rest.mean()) / spread
        misfit = ((rest - rest.mean()) ** 2).sum() - strength ** 2 * spread
        return strength, misfit / m["noise"] ** 2, m["noise"] / np.sqrt(spread)

    if fixed is not None:
        here = noon.at(fixed)
        s, chi, error = (v[0, 0] for v in solve(np.array([here[0]]), np.array([here[1]])))
        place = fixed
    else:
        middle, half, step = np.array([c[0] + 0.2, c[1] + 0.0]), 0.7, 0.05
        for _ in range(3):
            lines, samples = (np.arange(v - half, v + half + step / 2, step) for v in middle)
            s, chi, error = solve(lines, samples)
            i, j = np.unravel_index(chi.argmin(), chi.shape)
            middle, half, step = np.array([lines[i], samples[j]]), 2 * step, step / 5
            s, chi, error = s[i, j], chi[i, j], error[i, j]
        place = middle[0] + noon.first[0], middle[1] + noon.first[1]
    return s, place[0], place[1], chi, error, s * (view * distance) ** 2 / tilt


def megawatts(strength, kelvin, air):
    """Power radiated by a black surface of this temperature that gives this strength, W/(m2 sr um) km2, at the satellite."""
    return strength / air * STEFAN * kelvin ** 4 / planck(kelvin, 3)


# ---------------------------------------------------------------------------
# Section 2
# ---------------------------------------------------------------------------

def unpack(data):
    """14,800 bytes hold 3,700 groups of 32 bits, each with three words of 10 bits and two empty bits."""
    groups = np.frombuffer(data.tobytes(), ">u4").astype(np.int64)
    return np.stack([(groups >> 22) & 1023, (groups >> 12) & 1023, (groups >> 2) & 1023], 1).ravel()


def section_images(noons):
    print("Section 2.1: the images")
    lines = np.load(DATA / "original_lines.npz")
    for day, name, clock in ((25, "line_1191_of_25_april", (115, 12, 13, 53.35)), (26, "line_1083_of_26_april", (116, 12, 3, 7.68))):
        raw = lines[name]
        words, noon, place = unpack(raw), noons[day], HOTTEST[day]
        check(f"{day} April: bytes and words of an original line", (len(raw), len(words)), (14800, 11100))
        check(f"{day} April: its first six words", [int(v) for v in words[:6]], SYNC)
        milliseconds = ((words[9] & 127) << 20) + (words[10] << 10) + words[11]
        hours, rest = divmod(milliseconds / 1000, 3600)
        check(f"{day} April: day of the year and time of this line", (words[8] >> 1, hours, *divmod(rest, 60)), clock, 0.1)
        picture = words[750:10990].reshape(2048, 5)
        row = noon.counts[noon.at(place)[0]]
        check(f"{day} April: the cut-out holds the same counts", np.array_equal(picture[noon.first[1]:noon.first[1] + len(row)], row), True)
        telemetry = np.load(DATA / f"noon_{day}_april.npz")
        k = place[0] - int(telemetry["telemetry_first_line"])
        same = (np.array_equal(words[17:20], telemetry["thermometers"][k]) and np.array_equal(words[22:52].reshape(10, 3), telemetry["target"][k])
                and np.array_equal(words[52:102].reshape(10, 5)[:, 2:], telemetry["space"][k]))
        check(f"{day} April: and the same calibration readings", same, True)
    known = np.load(DATA / "known_words.npz")
    for day, printed in ((25, (425060, 1, 1310)), (26, (425060, 0, None))):
        words = known[f"words_{day}_april"].astype(int)
        content = np.median(words, 0).astype(int)
        content[:6] = SYNC
        wrong = ((words ^ content)[:, :, None] >> np.arange(10) & 1).sum((1, 2))
        damaged = np.flatnonzero(wrong) + int(known[f"first_line_{day}_april"])
        check(f"{day} April: bits with known content in 401 lines, damaged lines, their number",
              (words.size * 10, len(damaged), int(damaged[0]) if len(damaged) else None), printed)
    check("temperature of the warm target on the two days", [float(n.target[60]) for n in noons.values()], (292.5, 292.5), 0.05)
    light = noons[26].offset[3][60]
    check("channel 3 is saturated at", float(temperature(light, 3)), 322.1, 0.05)
    rows = table("calibration_check.csv")
    for day, printed in ((25, (91, -0.27, 0.00, 0.02)), (26, (82, -0.23, 0.10, 0.12))):
        mine = [r for r in rows if r["date"] == f"{day} April"]
        shift = [float(np.median(column(mine, f"channel_{c}") - column(mine, f"channel_{c}_patmosx"))) for c in (3, 4, 5)]
        check(f"{day} April: places compared with PATMOS-x, and the difference in channels 3, 4, 5", (len(mine), *shift), printed, 0.0052)

    print("Section 2.2: the place of the reactor")
    shores = table("shores.csv")
    for day, far, near in ((25, (43, 0.17, 0.18), (2, 0.62, -0.07)), (26, (35, 0.16, 0.15), (16, 0.13, 0.21))):
        used = [r for r in shores if r["date"] == f"{day} April" and r["group"] == "far" and r["used"] == "yes"]
        check(f"{day} April: shores more than 100 km away, scatter in lines and samples",
              (len(used), *(float(np.std(column(used, k))) for k in ("rest_lines", "rest_samples"))), far, 0.0052)
        close = [r for r in shores if r["date"] == f"{day} April" and r["group"] == "near"]
        check(f"{day} April: shores within 100 km, median rest in lines and samples",
              (len(close), *(float(np.median(column(close, k))) for k in ("rest_lines", "rest_samples"))), near, 0.0052)
    for day, printed, spacing, zenith in ((25, (1191.18, 696.65), (1.10, 0.92), 20.3), (26, (1083.56, 909.31), (1.10, 0.83), 7.1)):
        noon = noons[day]
        check(f"{day} April: line and sample of the reactor", noon.find(*SITE), printed, 0.0052)
        check(f"{day} April: distance between lines and between samples, km", noon.spacing(), spacing, 0.0052)
        check(f"{day} April: angle of the satellite from the zenith", noon.satellite[0], zenith, 0.052)
        time = float(np.interp(noon.at(noon.reactor)[0], np.arange(121), noon.seconds))
        check(f"{day} April: time at the reactor, seconds after 12 h", time - 43200, {25: 833.4, 26: 187.8}[day], 0.05)
        after = time - EXPLOSION + (day - 25) * 86400
        check(f"{day} April: hours from the explosion", after / 3600, {25: -9.164, 26: 14.656}[day], 0.0006)
    landsat = np.load(DATA / "landsat_29_april.npz")
    for band, printed in ((5, (56, 17)), (7, (32, -5))):
        picture = landsat[f"band_{band}"].astype(float) * 2.75e-5 - 0.2          # reflectance of the archive
        down, along = np.mgrid[:21, :21]
        near = (abs(down - 10) <= 3) & (abs(along - 10) <= 3)
        weight = np.where(near & (picture > 0.18), picture - 0.09, 0)           # the ground has about 0.09
        easting = float(landsat["corner_easting"]) + 30 * ((along + 0.5) * weight).sum() / weight.sum()
        northing = float(landsat["corner_northing"]) - 30 * ((down + 0.5) * weight).sum() / weight.sum()
        latitude, longitude = from_utm(easting, northing, int(landsat["utm_zone"]))
        east, north = kilometres(SITE, latitude, longitude)
        check(f"Landsat on 29 April, band {band}: hot spot east and north of the place used here, metres", (1000 * east, 1000 * north), printed, 2)


def from_utm(easting, northing, zone):
    """Latitude and longitude from UTM coordinates on the northern hemisphere (WGS84)."""
    a, e2 = 6378137.0, 0.00669438
    m = northing / 0.9996
    mu = m / (a * (1 - e2 / 4 - 3 * e2 ** 2 / 64))
    e1 = (1 - math.sqrt(1 - e2)) / (1 + math.sqrt(1 - e2))
    phi = mu + (1.5 * e1 - 27 * e1 ** 3 / 32) * math.sin(2 * mu) + 21 * e1 ** 2 / 16 * math.sin(4 * mu) + 151 * e1 ** 3 / 96 * math.sin(6 * mu)
    n = a / math.sqrt(1 - e2 * math.sin(phi) ** 2)
    r = a * (1 - e2) / (1 - e2 * math.sin(phi) ** 2) ** 1.5
    t, c, d = math.tan(phi) ** 2, e2 / (1 - e2) * math.cos(phi) ** 2, (easting - 500000) / (n * 0.9996)
    latitude = phi - n * math.tan(phi) / r * (d ** 2 / 2 - (5 + 3 * t + 10 * c) * d ** 4 / 24)
    longitude = (d - (1 + 2 * t + c) * d ** 3 / 6 + (5 + 28 * t) * d ** 5 / 120) / math.cos(phi)
    return math.degrees(latitude), 6 * zone - 183 + math.degrees(longitude)


# ---------------------------------------------------------------------------
# Section 4
# ---------------------------------------------------------------------------

COUNTS = {25: (130, 136, 421, 314, 361), 26: (130, 133, 150, 313, 362)}


def section_noon(noons):
    print("Section 4: the reactor at noon")
    results = {}
    for day, kelvin in ((25, (307.9, 297.4, 296.2)), (26, (317.8, 297.5, 296.1))):
        noon = noons[day]
        i, j = noon.at(HOTTEST[day])
        check(f"{day} April: raw counts of channels 1 to 5 at the place of the source", tuple(int(v) for v in noon.counts[i, j]), COUNTS[day])
        check(f"{day} April: temperatures in channels 3, 4, 5", [noon.data[f"T{c}"][i, j] for c in (3, 4, 5)], kelvin, 0.06)
    lights = [noons[day].data["L3"][noons[day].at(HOTTEST[day])] for day in (25, 26)]
    check("radiance of channel 3 on the two days, and the difference", (*lights, lights[1] - lights[0]), (0.606, 0.893, 0.287), 0.0006)
    square = noons[26].counts[:, :, 2]
    a, b = noons[26].at((1084, 909))
    lowest = np.sort(square[a - 25:a + 26, b - 25:b + 26].ravel())[:3]
    check("26 April: lowest counts of channel 3 in the 51 by 51 elements around", [int(v) for v in lowest], [150, 276, 290])

    for day, printed in ((25, (0.058, 0.020, 2.8)), (26, (0.270, 0.016, 16.9))):
        noon = noons[day]
        m = results[day] = measure(noon.data, noon.water, *noon.at(noon.reactor))
        check(f"{day} April: excess", m["excess"], printed[0], 0.0006)
        check(f"{day} April: scatter of the land, and the ratio", (m["noise"], m["ratio"]), (printed[1], printed[2]), (0.0006, 0.05))
        check(f"{day} April: line and sample of the largest excess", (m["row"] + noon.first[0], m["col"] + noon.first[1]),
              {25: (1190, 696), 26: (1083, 909)}[day])
    change = results[26]["excess"] - results[25]["excess"]
    combined = math.hypot(results[25]["noise"], results[26]["noise"])
    check("change from 25 to 26 April, and in units of the combined scatter", (change, change / combined), (0.213, 8.2), (0.0006, 0.05))
    m, noon = results[26], noons[26]
    a, b = m["row"], m["col"]
    beside = [1000 * float(m["rest"][(m["y"] == a + u) & (m["x"] == b + v)][0]) for u, v in ((0, -1), (0, 1), (1, 0))]
    check("26 April: excess before, after and below the hottest element, thousandths", beside, (29, 76, 60), 0.6)

    for day, printed in ((25, (292.7, 297.4, 295.7, 0.060, 0.024)), (26, (293.4, 297.5, 295.0, 0.023, 0.022))):
        noon, m = noons[day], results[day]
        a, b = (int(round(v)) for v in noon.at(noon.reactor))
        nine = np.s_[a - 1:a + 2, b - 1:b + 2]
        bright = np.sort(noon.data["R1"][nine].ravel() - np.median(noon.data["R1"][m["y"], m["x"]][m["land"]]))[::-1]
        check(f"{day} April: channel 4 of the nine elements, smallest and largest, and of the warm land",
              (noon.data["T4"][nine].min(), noon.data["T4"][nine].max(), m["top"]), printed[:3], 0.06)
        check(f"{day} April: reflectance above that of the land, brightest and second element", bright[:2], printed[3:], 0.0006)

    noon, m = noons[26], results[26]
    cloud = (noon.data["R1"] - np.median(noon.data["R1"][m["y"], m["x"]][m["land"]]) > 0.05) & (noon.data["T4"] < m["top"] - 6)
    east, north = kilometres(SITE, noon.latitude, noon.longitude)
    nearest = np.where(cloud, np.hypot(east, north), np.inf).argmin()
    check("26 April: distance of the nearest cloud in km, and its direction in degrees from north",
          (math.hypot(east.flat[nearest], north.flat[nearest]), math.degrees(math.atan2(east.flat[nearest], north.flat[nearest]))), (3.7, 87), 0.5)

    settings = FRAMES + (dict(inner=5, outer=15), dict(wet=0.5))
    for day, printed, plain in ((25, (2.1, 3.0), (3.6, 4.0)), (26, (13.6, 18.1), (4.6, 6.1))):
        noon = noons[day]
        ratios = [measure(noon.data, noon.water, *noon.at(noon.reactor), **s)["ratio"] for s in settings]
        check(f"{day} April: smallest and largest ratio with seven settings", (min(ratios), max(ratios)), printed, 0.052)
        ratios = [measure(noon.data, noon.water, *noon.at(noon.reactor), visible=False, **s)["ratio"] for s in (dict(), dict(inner=3, outer=12))]
        check(f"{day} April: ratio without channels 1 and 2, two frames", sorted(ratios), plain, 0.052)
    return results


# ---------------------------------------------------------------------------
# Section 5
# ---------------------------------------------------------------------------

def section_comparison(results):
    print("Section 5: comparison places")
    places = table("comparison_places.csv")
    clear = [p for p in places if p["clear_on_both_days"] == "yes"]
    groups = {k: [p for p in places if p["kind"] == k] for k in ("no furnace", "furnace")}
    check("places without furnaces, clear on both days", (len(groups["no furnace"]), sum(p in clear for p in groups["no furnace"])), (45, 19))
    check("places with furnaces, clear on both days", (len(groups["furnace"]), sum(p in clear for p in groups["furnace"])), (7, 5))
    pixels, worst, again = np.load(DATA / "comparison_pixels.npz"), 0.0, {}
    for p in clear:
        values = {}
        for day in (25, 26):
            part = {k: pixels[f"{p['key']}_{k}_{day}"] for k in ("counts", "water", "good", "calibration")}
            slope = {c: part["calibration"][:, 2 * n] for n, c in enumerate((3, 4, 5))}
            offset = {c: part["calibration"][:, 2 * n + 1] for n, c in enumerate((3, 4, 5))}
            m = measure(physical(part["counts"].astype(int), slope, offset), part["water"], 25, 25, good=part["good"])
            values[day] = m["excess"], m["noise"]
            worst = max(worst, abs(m["excess"] - float(p[f"excess_{day}_april"])), abs(m["noise"] - float(p[f"scatter_{day}_april"])))
        step = values[26][0] - values[25][0]
        again[p["place"]] = values[25][0], values[26][0], step, step / math.hypot(values[25][1], values[26][1])
        worst = max(worst, abs(step - float(p["change"])), abs(again[p["place"]][3] - float(p["change_in_scatters"])) / 100)
    check("the reactor and the clear places, measured again from their raw counts", len(again), 1 + 24)
    check("they agree with the table", worst < 2e-4, True)
    quiet = [again[p["place"]] for p in clear if p["kind"] == "no furnace"]
    check("without furnaces: largest change, and in units of the scatter", (max(q[2] for q in quiet), max(q[3] for q in quiet)), (0.061, 1.8), (0.0006, 0.05))
    check("without furnaces: largest excess on 25 and on 26 April", (max(q[0] for q in quiet), max(q[1] for q in quiet)), (0.093, 0.064), 0.0006)
    for name, printed, units in (("Chelm cement", (0.054, 0.169, 0.115), 8.7), ("Cherepovets steel", (0.329, 0.395, 0.066), 7.2),
                                 ("Kosice steel", (0.244, 0.216, -0.028), -1.3), ("Katowice steel", (0.233, 0.103, -0.130), -4.1),
                                 ("Yenakiieve steel", (0.344, 0.325, -0.019), -0.9)):
        check(f"{name}: excess on 25 and 26 April, and the change", again[name][:3], printed, 0.0006)
        check(f"{name}: change in units of the scatter", again[name][3], units, 0.052)
    steel = [e for name, values in again.items() if name.endswith("steel") for e in values[:2]]
    check("the four steel works: smallest and largest excess on the two days", (len(steel), min(steel), max(steel)), (8, 0.10, 0.39), 0.0052)
    ratio = again["Chelm cement"][2] / again["Reactor 4"][2]
    check("change at Chelm against that at the reactor", ratio, 0.54, 0.0052)

    rows = table("random_places.csv")
    old, new = column(rows, "excess_25_april"), column(rows, "excess_26_april")
    units = (new - old) / np.hypot(column(rows, "scatter_25_april"), column(rows, "scatter_26_april"))
    mine = [float(clear[0][k]) for k in ("excess_25_april", "excess_26_april", "change", "change_in_scatters")]
    check("random clear places", len(rows), 4000)
    check("those with as large an excess as the reactor on 26 April, on 26 April and on 25 April",
          (int((new >= mine[1]).sum()), int((old >= mine[1]).sum())), (12, 5))
    check("those with as large a change, both in light and in units of the scatter", int(((new - old >= mine[2]) & (units >= mine[3])).sum()), 6)
    most = {(r["latitude"], r["longitude"]) for r, a, b in zip(rows, new - old, units) if a >= mine[2] and b >= mine[3]}
    pair = {}
    for r in table("largest_changes.csv"):
        pair.setdefault((r["latitude"], r["longitude"]), []).append(float(r["coldest_of_nine_minus_warm_land"]))
    check("the table of the largest changes holds these six", set(pair) == most, True)
    check("of the six, clear on both days, and with cloud on 25 April only and on 26 April", (
        sum(min(v) > -6 for v in pair.values()), sum(v[0] <= -6 < v[1] for v in pair.values()), sum(v[1] <= -6 for v in pair.values())), (3, 1, 2))
    limit = [int((e / column(rows, f"scatter_{day}_april") > 7.3).sum()) for e, day in ((new, 26), (old, 25))]
    check("those above the limit of 7.3 of the rule, on 26 April and on 25 April", limit, [64, 57])
    check("those outside Figure 2", int(((old < -0.13) | (new < -0.13) | (old > 0.45) | (new > 0.425)).sum()), 5)
    drawn = table("figure_2.csv")
    agree = [sorted(float(r[f"{k}_{day}"]) for r in drawn if r[f"{k}_{day}"] != "nan") == sorted(float(p[f"excess_{day}_april"]) for p in clear if p["kind"] == kind)
             for k, kind in (("without_furnace", "no furnace"), ("furnace", "furnace"), ("reactor", "reactor")) for day in (25, 26)]
    check("the table of Figure 2 agrees with the comparison places", all(agree), True)

    spots, land = table("hot_spots.csv"), table("clear_land.csv")
    for day, printed, area in ((25, (5, 17, 73), (17187, 74919, 323519)), (26, (0, 3, 48), (16214, 66595, 285237))):
        away = column([s for s in spots if s["date"] == f"{day} April"], "distance_km")
        found = tuple(int(((away > 3) & (away < limit)).sum()) for limit in (100, 200, 400))
        check(f"{day} April: other hot spots within 100, 200 and 400 km", found, printed)
        ground = tuple(int(float(r["square_km"])) for r in land if r["date"] == f"{day} April" and r["within_km"] in ("100", "200", "400"))
        check(f"{day} April: clear land within these distances, square km", ground, area)
        check(f"{day} April: clear land for each hot spot within 400 km, square km", ground[2] / found[2], {25: 4400, 26: 5900}[day], 50)
        check(f"{day} April: part of the ground within 100 km that is clear land", ground[0] / (math.pi * 100 ** 2), {25: 0.55, 26: 0.52}[day], 0.0052)
    before = [s for s in spots if s["date"] == "25 April" and float(s["distance_km"]) < 100]
    first = max(before, key=lambda s: float(s["excess"]))
    check("25 April: strongest of the five within 100 km, its excess, distance in km, and counts of channels 1 and 4",
          [float(first[k]) for k in ("excess", "distance_km", "count_1", "count_4")], (0.36, 64, 103, 328), (0.0052, 0.5, 0, 0))
    check("the other four: smallest count of channel 1 and of channel 4", (min(int(s["count_1"]) for s in before if s is not first), min(int(s["count_4"]) for s in before if s is not first)), (140, 399))
    check("25 April: nearest hot spot, km", min(float(s["distance_km"]) for s in spots if s["date"] == "25 April"), 14, 0.5)
    here = [s for s in spots if s["date"] == "26 April" and float(s["distance_km"]) < 3]
    check("26 April: hot spots within 3 km of the reactor, and the line and sample", [(int(s["line"]), int(s["sample"])) for s in here], [(1083, 909)])
    whole = {r["date"]: int(r["elements"]) for r in land if r["within_km"] == "all"}
    check("clear dry elements in the whole images", whole, {"25 April": 1616957, "26 April": 1428396})
    return again


# ---------------------------------------------------------------------------
# Section 6
# ---------------------------------------------------------------------------

def decay_heat(hours):
    """Heat of the fission products after Way and Wigner, MW, with the power of the last day in local time of 25 April."""
    history = [(-715 * 24.0, 1.0, 3200.0)] + [(1.0 + i, 2.0 + i, 3200 - 1600 * (i + 0.5) / 12) for i in range(12)]
    history += [(13.0, 23.17, 1600.0), (23.17, 24.5, 800.0), (24.5, 25.396, 200.0)]
    now = 25.396 + hours
    return sum(p * 0.0622 * (((now - b) * 3600) ** -0.2 - ((now - a) * 3600) ** -0.2) for a, b, p in history)


def section_strength(noons, results):
    print("Section 6: strength and temperature")
    noon, every, still = noons[26], [], []
    for view in (1.40e-3, 1.51e-3):
        for frame in FRAMES:
            m = measure(noon.data, noon.water, *noon.at(noon.reactor), **frame)
            every += [point_source(noon, m, HOTTEST[26], view, blur) for blur in (0.2, 0.3)]
    every = np.array(every)
    line, sample = np.median(every[:, 1]), np.median(every[:, 2])
    check("point source: number of fits, line and sample", (len(every), line, sample), (20, 1083.23, 909.08), 0.0052)
    check("point source: smallest and largest chi square for 21 degrees of freedom", (every[:, 3].min(), every[:, 3].max()), (16, 38), 1)
    where = kilometres(SITE, *noon.ground(line, sample))
    check("point source: km east and north of reactor 4", where, (0.29, -0.31), 0.0052)
    better = kilometres(SITE, *noon.ground(line + 0.13, sample + 0.21))
    check("the same with the rest found on the near shores", better, (0.08, -0.21), 0.0052)
    check("distances from reactor 4, km", (math.hypot(*where), math.hypot(*better)), (0.43, 0.23), 0.0052)

    fixed = {26: (line, sample)}
    shift = [fixed[26][k] - noon.reactor[k] for k in (0, 1)]
    lengths = {day: noons[day].spacing() for day in noons}
    fixed[25] = tuple(noons[25].reactor[k] + shift[k] * lengths[26][k] / lengths[25][k] for k in (0, 1))
    fits, boxes, above = {}, {}, []
    for day in (25, 26):
        rows, box = [], []
        for frame in FRAMES:
            n = noons[day]
            m = measure(n.data, n.water, *n.at(n.reactor), **frame)
            box.append(m["box"] * lengths[day][0] * lengths[day][1])
            if day == 26:                           # the computed place rounds to line 1084, the source is on line 1083
                row, col = n.at(n.reactor)
                above.append(measure(n.data, n.water, round(row) - 1, round(col), **frame)["box"] * lengths[day][0] * lengths[day][1])
            centre = tuple(int(round(v)) for v in fixed[day])
            rows += [point_source(n, m, centre, view, blur, fixed[day]) for view in (1.40e-3, 1.51e-3) for blur in (0.2, 0.3)]
        fits[day], boxes[day] = np.array(rows), np.array(box)
    for day, printed in ((25, (0.016, 0.018)), (26, (0.298, 0.020))):
        check(f"{day} April: strength at this place, and its error", (np.median(fits[day][:, 0]), np.median(fits[day][:, 4])), printed, 0.0012)
    check("sum of the 3 by 3 box on the two days", [results[d]["box"] for d in (25, 26)], (0.138, 0.473), 0.0012)
    less = np.concatenate([boxes[26], above]) - np.concatenate([boxes[25], boxes[25]])
    boxes[26] = np.concatenate([boxes[26], above])
    check("nine elements on the two days, five settings, on 26 April centred on line 1084 and on line 1083, MW per steradian and micrometre",
          [float(v) for d in (26, 25) for v in (boxes[d].min(), boxes[d].max())], (0.34, 0.50, 0.06, 0.18), 0.0052)
    strengths = {"fit": fits[26][:, 5], "fit, above the day before": fits[26][:, 5] - fits[25][:, 5],
                 "box": boxes[26], "box, above the day before": less}
    printed = {"fit": (0.487, 0.420, 0.560), "fit, above the day before": (0.458, 0.407, 0.493),
               "box": (0.405, 0.338, 0.495), "box, above the day before": (0.312, 0.249, 0.383)}
    powers = {"fit": ((12.2, 19.4), (9.0, 14.3), (7.0, 11.1), (8.5, 13.5)), "fit, above the day before": ((11.9, 17.1), (8.7, 12.6), (6.8, 9.8), (8.3, 11.9)),
              "box": ((9.9, 17.1), (7.3, 12.6), (5.7, 9.8), (6.9, 12.0)), "box, above the day before": ((7.3, 13.2), (5.3, 9.7), (4.2, 7.6), (5.1, 9.2))}
    for name, s in strengths.items():
        check(f"{name}: radiance times area, middle, smallest, largest", (np.median(s), s.min(), s.max()), printed[name], 0.0015)
        for kelvin, both in zip((600, 700, 1000, 1400), powers[name]):
            check(f"{name}: power in MW at {kelvin} K", (megawatts(s.min(), kelvin, AIR[1]), megawatts(s.max(), kelvin, AIR[0])), both, 0.06)
    hot = np.arange(700.0, 1401.0, 50.0)
    whole = [float(megawatts(e, hot, air).min() if air == AIR[1] else megawatts(e, hot, air).max()) for e, air in (
        (strengths["fit"].min(), AIR[1]), (strengths["fit"].max(), AIR[0]))]
    check("power from 700 to 1400 K, MW", whole, (7, 14), 0.5)
    less = [strengths[k] for k in ("fit, above the day before", "box, above the day before")]
    check("the same above the day before, both methods",
          (min(float(megawatts(s.min(), hot, AIR[1]).min()) for s in less), max(float(megawatts(s.max(), hot, AIR[0]).max()) for s in less)), (4, 13), 0.5)
    middle = float(np.median(strengths["fit"]))
    check("area of the source in m2 at 600, 700, 1000 and 1400 K", [middle / 0.88 / planck(k, 3) * 1e6 for k in (600, 700, 1000, 1400)], (2080, 830, 155, 49), 8)

    m, (i, j) = results[26], noon.at(HOTTEST[26])
    seen, usual = against_neighbours(noon.data["T4"], noon.water, i, j), on_clear_land(noon, m, noon.data["T4"])
    check("channel 4 above the neighbours, scatter on clear land, places", (seen, float(np.std(usual)), len(usual)), (1.0, 1.0, 428), 0.06)
    around, view = noon.data["T4"][i, j] - seen, float(np.median(fits[26][:, 5] / fits[26][:, 0]))
    kelvin = np.arange(330.0, 700.0)
    added = middle / (planck(kelvin, 3) - planck(299.0, 3)) * (planck(kelvin, 4) - planck(299.0, 4)) / view
    limits = [kelvin[np.flatnonzero(added > planck(around + seen + k * float(np.std(usual)), 4) - planck(around, 4))[-1]] for k in (2, 3)]
    check("lowest temperature that channel 4 allows, two and three scatters", limits, (426, 402), 2)

    hours = (43387.8 + 86400 - EXPLOSION) / 3600
    full = 3200 * 0.0622 * ((hours * 3600) ** -0.2 - (hours * 3600 + 715 * 86400) ** -0.2)
    check("decay heat at the time of the image, MW, real history and full power to the end", (decay_heat(hours), full), (15.2, 17.1), 0.06)
    equal = []
    for name in ("fit", "fit, above the day before", "box"):
        for air in AIR:
            hot = np.arange(400.0, 1000.0)
            equal.append(hot[np.flatnonzero(megawatts(np.median(strengths[name]), hot, air) > decay_heat(hours))[-1]])
    check("temperature at which the source radiates this heat, lowest and highest", (min(equal), max(equal)), (547, 626), 2)
    cooler = float(megawatts(middle, 500, 0.88))
    check("power of a source of 500 K, MW, and graphite to burn for the rest, tonnes a day",
          (cooler, (cooler - decay_heat(hours)) * 1e6 / 32.8e6 * 86400 / 1000), (26.9, 31), 0.6)
    check("power of 1.8 m2 at 1130 and at 1430 K, MW", [1.8 * STEFAN * k ** 4 / 1e6 for k in (1130, 1430)], (0.17, 0.43), 0.0052)
    return middle, view


# ---------------------------------------------------------------------------
# Section 7
# ---------------------------------------------------------------------------

def sun(day, seconds):
    """Zenith angle and azimuth of the Sun at the site in degrees, and its distance in astronomical units."""
    n = 2446431.5 + 89 + day + seconds / 86400 - 2451545.0
    g, q = math.radians(357.529 + 0.98560028 * n), 280.459 + 0.98564736 * n
    along = math.radians(q + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g))
    tilt = math.radians(23.439 - 0.00000036 * n)
    ascension, declination = math.atan2(math.cos(tilt) * math.sin(along), math.cos(along)), math.asin(math.sin(tilt) * math.sin(along))
    hour = math.radians((18.697374558 + 24.06570982441908 * n) * 15 + SITE[1]) - ascension
    p = math.radians(SITE[0])
    height = math.asin(math.sin(p) * math.sin(declination) + math.cos(p) * math.cos(declination) * math.cos(hour))
    azimuth = math.atan2(-math.sin(hour), math.tan(declination) * math.cos(p) - math.sin(p) * math.cos(hour))
    return 90 - math.degrees(height), math.degrees(azimuth) + (360 if azimuth < 0 else 0), 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2 * g)


def direction(zenith, azimuth):
    z, a = math.radians(zenith), math.radians(azimuth)
    return np.array([math.sin(z) * math.sin(a), math.sin(z) * math.cos(a), math.cos(z)])


AZIMUTHS = np.arange(0, 360, 10)
WIND = 277                              # degrees towards which the wind blew at noon


def streaks(noon):
    """Contrast of rays from the reactor against their sides: brighter in channel 1, colder in 4, larger 3 minus 4."""
    a, b = (int(round(v)) for v in noon.at(noon.reactor))
    cut = np.s_[a - 24:a + 25, b - 24:b + 25]
    east, north = kilometres(SITE, noon.latitude[cut], noon.longitude[cut])
    dry = noon.water[cut] < 0.05
    pictures = {"channel_1": noon.data["R1"][cut] * 100, "channel_4": -noon.data["T4"][cut], "channel_3_minus_4": noon.data["T3"][cut] - noon.data["T4"][cut]}
    out = {k: np.full(len(AZIMUTHS), np.nan) for k in pictures}
    for n, azimuth in enumerate(np.radians(AZIMUTHS)):
        along, across = east * np.sin(azimuth) + north * np.cos(azimuth), east * np.cos(azimuth) - north * np.sin(azimuth)
        ray, side = (abs(across) <= 1.5) & dry, (abs(across) >= 2.5) & (abs(across) <= 6) & dry
        for name, picture in pictures.items():
            steps = []
            for start in np.arange(2, 15, 2.6):
                part = (along >= start) & (along < start + 2.6)
                if (part & ray).sum() >= 3 and (part & side).sum() >= 5:
                    steps.append(np.median(picture[part & ray]) - np.median(picture[part & side]))
            if len(steps) >= 4:
                out[name][n] = np.mean(steps)
    return out


def section_others(noons, results, middle, view):
    print("Section 7: other explanations")
    for day, printed in ((25, (47.0, 32.8)), (26, (45.5, 25.9))):
        noon = noons[day]
        time = float(np.interp(noon.at(noon.reactor)[0], np.arange(121), noon.seconds))
        zenith, azimuth, away = sun(day, time)
        normal = direction(zenith, azimuth) + direction(*noon.satellite[:2])
        normal /= np.linalg.norm(normal)
        check(f"{day} April: angle of the Sun from the zenith, tilt of a mirror", (zenith, math.degrees(math.acos(normal[2]))), printed, 0.06)
    check("26 April: azimuth to which the mirror leans", math.degrees(math.atan2(normal[0], normal[1])) + 360, 230, 0.6)
    check("how exactly the tilt must be right, degrees", math.degrees(695700 / (away * 149597870.7)) / 2, 0.13, 0.0052)
    incidence = math.acos(float(normal @ direction(zenith, azimuth)))
    disc = math.pi * (695700 / (away * 149597870.7)) ** 2
    paths = 1 / math.cos(math.radians(zenith)) + 1 / math.cos(math.radians(noon.satellite[0]))
    needed = middle * 1e6 / (float(planck(5800.0, 3)) * 0.87 ** paths)          # m2 of a perfect mirror
    check("area of a perfect mirror, m2", needed, 3.9, 0.06)

    def added(channel, area, share):
        s0, s1, s2, _ = VISIBLE[channel]
        air = {1: 0.80, 2: 0.88}[channel] ** paths
        return math.pi * share * air * area / (disc * view * 1e6) / (s0 * (100 + s1 * YEARS + s2 * YEARS ** 2) / 1e4)
    for name, infrared, light, printed in (("metal", 0.9, 0.9, (4, 56, 66)), ("window glass", 0.04, 0.08, (97, 112, 131)), ("water", 0.025, 0.02, (155, 45, 53))):
        area = needed / infrared
        check(f"{name}: area in m2, counts added in channels 1 and 2", (area, added(1, area, light), added(2, area, light)), printed, 0.6)
    m, noon = results[26], noons[26]
    i, j = noon.at(HOTTEST[26])
    for channel, printed in ((1, (4.7, 6.4)), (2, (-3.3, 8.1))):
        picture = noon.counts[:, :, channel - 1].astype(float)
        check(f"channel {channel}: counts above the neighbours, scatter on clear land",
              (against_neighbours(picture, noon.water, i, j), float(np.std(on_clear_land(noon, m, picture)))), printed, 0.06)
    for rough, printed in ((0.05, (4.4, 24, 42)), (0.1, (4.7, 2, 11)), (0.4, (21.6, 0, 0))):
        share = [math.exp(-(4 * math.pi * rough * math.cos(incidence) / um) ** 2) for um in (0.63, 0.86, 1e4 / CHANNEL[3]["nu"])]
        area = needed / 0.9 / share[2]
        check(f"metal with a roughness of {rough} um: area, counts added", (area, added(1, area, 0.9 * share[0]), added(2, area, 0.9 * share[1])), printed, 0.6)

    near = abs((AZIMUTHS - WIND + 180) - 360 * np.floor((AZIMUTHS - WIND + 180) / 360) - 180) <= 30
    rows = table("plume_random.csv")
    for day, printed, counts in ((26, (1.28, 0.87, 2.38), (119, 188, 108)), (25, (4.77, 2.74, 4.96), (14, 31, 20))):
        contrast = {k: float(np.nanmax(v[near])) for k, v in streaks(noons[day]).items()}
        check(f"{day} April: contrast along the wind in channel 1 (hundredths), in 4 and in 3 minus 4 (K)", list(contrast.values()), printed, 0.0062)
        others = [r for r in rows if r["date"] == f"{day} April"]
        check(f"{day} April: random clear places, and those with as much contrast",
              (len(others), *(int((column(others, k) >= v).sum()) for k, v in contrast.items())), (400, *counts))


# ---------------------------------------------------------------------------
# Section 8
# ---------------------------------------------------------------------------

def section_passes(noons, middle):
    print("Section 8: the night pass, the recorder and later passes")
    rows = table("night_pass.csv")
    line, element, rest = column(rows, "line"), column(rows, "element"), column(rows, "excess")
    land = np.array([r["clear_dry_land_of_the_frame"] == "yes" for r in rows])
    keep = land.copy()
    for _ in range(6):
        noise = scatter(rest[keep])
        keep = land & (abs(rest) < 3.5 * noise)
    box = (abs(line - 3474) <= 1) & (abs(element - 345) <= 1)
    k = np.flatnonzero(box)[rest[box].argmax()]
    check("night: largest excess, and in units of the scatter", (rest[k], rest[k] / noise), (0.029, 6.1), (0.0006, 0.06))
    check("night: its line and element", (int(line[k]), int(element[k])), (3474, 345))
    second = float(rest[(line == 3475) & (element == 346)][0])
    check("night: excess of the neighbour that sees the pond only, and in units of the scatter", (second, second / noise), (0.012, 2.5), (0.0006, 0.06))
    cloud = table("night_cloud.csv")
    nine, ground = ([r for r in cloud if r["group"] == g] for g in ("reactor", "land"))
    check("night: channel 4 below the warm land, the coldest three of the nine elements, K",
          np.sort(column(nine, "channel_4_minus_warm_land"))[:3], (-13.0, -8.1, -5.8), 0.06)
    split = {(int(r["line"]), int(r["element"])): float(r["channel_4_minus_5"]) for r in nine}
    check("night: channel 4 minus channel 5 in the element and in its neighbour, K", (split[3474, 345], split[3475, 346]), (0.8, 1.3), 0.052)
    check("night: land elements of the fit, and those with a difference of at least 0.8 K",
          (len(ground), int((column(ground, "channel_4_minus_5") >= 0.795).sum())), (141, 3))
    here = np.flatnonzero((line == 3474) & ((element == 345) | (element == 346)))
    apart = np.hypot(*(np.diff(column(rows, k)[here])[0] for k in ("east_km", "north_km")))
    check("width of an element, four of five samples, km", 0.8 * apart, 6, 0.5)
    views = table("night_footprints.csv")
    shares = {(int(r["line"]), int(r["element"])): (float(r["pond_share"]), float(r["response_to_the_reactor"]))
              for r in views if float(r["shift_lines"]) == float(r["shift_samples"]) == 0}
    check("share of the pond in the two elements", (shares[3474, 345][0], shares[3475, 346][0]), (0.32, 0.32), 0.0052)
    check("their view of the reactor, where 1 is full view", (shares[3474, 345][1], shares[3475, 346][1]), (0.05, 0.0), 0.0052)

    zenith, away = float(views[0]["satellite_zenith"]), float(views[0]["satellite_distance_km"])
    field = (1.51e-3 * away) ** 2 / math.cos(math.radians(zenith))      # km2 seen by one sample
    moved = [float(r["response_to_the_reactor"]) * middle / field for r in views if (r["line"], r["element"]) == ("3474", "345")]
    check("excess that the source of noon would add to this element, and the limits if the pointing is off by 0.6 lines and 0.7 samples",
          (shares[3474, 345][1] * middle / field, min(moved), max(moved)), (0.006, 0, 0.036), 0.0006)

    kelvin = np.arange(286.0, 300.0, 0.1)               # what a pond over a third of an element adds, with 276.8 K for the mixture
    ground4 = np.arange(255.0, 277.0, 0.01)
    land4 = (planck(276.8, 4) - 0.32 * planck(kelvin, 4)) / 0.68
    mixture = 0.32 * planck(kelvin, 3) + 0.68 * planck(np.interp(land4, planck(ground4, 4), ground4), 3) - planck(276.8, 3)
    check("temperatures of the pond that give the excess of the neighbour and of the element", np.interp((second, rest[k]), mixture, kelvin), (290.2, 296.9), 0.3)
    others = np.interp([(planck(276.8, 4) - 0.32 * planck(k, 4)) / 0.68 for k in (296.9, 290.2)], planck(ground4, 4), ground4)
    check("and of the rest of the element and of the neighbour in that case", others, (266, 270), 0.6)

    rows = table("recorder_test.csv")
    for day, printed, reactor in ((25, (2, 0, 1254, 420, 496, 8265), (1190, 696)), (26, (0, 0, 1143, 322, 413, 8259), (1083, 909))):
        mine = sorted((r for r in rows if r["date"] == f"{day} April"), key=lambda r: -int(r["elements_within_0.15_kelvin"]))
        best, others = mine[0], [int(r["elements_within_0.15_kelvin"]) for r in mine[1:]]
        found = (int(best["line_modulo_3"]), int(best["first_sample_modulo_5"]), int(best["elements_within_0.15_kelvin"]), min(others), max(others), int(best["elements"]))
        check(f"{day} April: line and sample rule of the recorder, elements that agree, the other choices, all elements", found, printed)
        kept = (divmod(reactor[0], 3)[1] == found[0], divmod(reactor[1] - found[1], 5)[1] < 4)
        check(f"{day} April: line and sample of the largest excess were recorded", kept, {25: (True, True), 26: (True, False)}[day])

    passes = table("noaa9_passes.csv")
    night = [(p["time"], int(p["satellite_zenith"])) for p in passes if p["date"] == "26 April" and p["day_or_night"] == "night"]
    check("passes in the night after the explosion, and the angle of the satellite from the zenith", night, [("00:31", 55), ("02:12", 44)])
    later = [p for p in passes if p["date"] in ("27 April", "28 April", "29 April", "30 April")]
    high = [(p["date"], p["time"], int(p["satellite_zenith"])) for p in later if int(p["satellite_zenith"]) <= 40]
    check("passes of 27 to 30 April with the satellite within 40 degrees of the zenith", len(high), 8)
    check("their times", " ".join(t for _, t, _ in high), "02:01 11:52 01:50 11:42 01:39 11:31 01:29 11:20")
    computed = [next(p["time"] for p in passes if p["date"] == f"{day} April" and p["satellite_zenith"] == zenith) for day, zenith in ((25, "20"), (26, "7"))]
    recorded = [divmod(round(float(np.interp(noons[day].at(noons[day].reactor)[0], np.arange(121), noons[day].seconds)) / 60), 60) for day in (25, 26)]
    check("computed times of the two noon passes agree with the clock in the lines", computed == [f"{h:02d}:{m:02d}" for h, m in recorded], True)


def main():
    noons = {day: Noon(day) for day in (25, 26)}
    section_images(noons)
    results = section_noon(noons)
    section_comparison(results)
    middle, view = section_strength(noons, results)
    section_others(noons, results, middle, view)
    section_passes(noons, middle)
    print()
    if failed:
        print(f"{len(failed)} OF {len(passed) + len(failed)} CHECKS FAILED")
        raise SystemExit(1)
    print(f"ALL {len(passed)} CHECKS PASSED")


if __name__ == "__main__":
    main()
