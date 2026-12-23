# Veda Ephemeris

A pure-Dart astronomical ephemeris for astrology software: planets, Moon, stars, asteroids and
hypothetical bodies, orbits, houses, eclipses and occultations, risings and heliacal events, time
scales and sidereal (ayanamsa) modes, from **13,141 BCE to AD 17,139**
(exactly JD −3,078,055.0 to 7,981,145.0 TDB: 29 September 13,141 BCE, Julian calendar, to 14 July
17,139, Gregorian calendar).

- **Data:** NASA JPL's DE442 (1550–2650) and DE441 (outside) planetary and lunar ephemerides,
  re-fitted into compact Chebyshev "packs" (~600 KB per century, accurate to 0.0005″). The
  complete set (300 packs, 178 MB) is in [`packs/`](packs/) and attached to the
  [`packs-v1` release](https://github.com/VivXwan/veda-ephemeris/releases/tag/packs-v1) for direct download; a 3.6 MB modern subset is in
  [`assets/vje/`](assets/vje/) for apps to bundle.
- **Models:** IAU 2000A/B nutation, Vondrák 2011 long-term precession, IAU 2006 sidereal time,
  aberration and light deflection, all ported from ERFA (the BSD-licensed edition of IAU SOFA).
- **No dependencies, no native code:** runs anywhere Dart runs (Flutter on Android, iOS, macOS,
  Windows, Linux; servers; CLI). Pure functions over bytes; it never touches the file system itself.
- **Swiss-Ephemeris-style API:** its calls and flags follow the familiar `swe_calc` /
  `swe_houses` / `swe_rise_trans` shape, so astrology code written for that API maps one to one
  ([every call and its counterpart](docs/SWE_API.md)).
  It contains no Swiss Ephemeris code or data. How that API treats its flags was matched
  black-box, by comparing outputs.

Status: complete and validated (see [docs/VALIDATION.md](docs/VALIDATION.md)); version 0.4.0;
licensed under [Apache-2.0](#licensing). What came with each version: [Version history](#version-history).

---

## Contents

1. [What it calculates](#what-it-calculates)
2. [Accuracy at a glance](#accuracy-at-a-glance)
3. [Quick start](#quick-start)
4. [Examples](#examples)
5. [API](#api)
6. [Sidereal modes (ayanamsas)](#sidereal-modes-ayanamsas)
7. [Data packs](#data-packs)
8. [Without any data: formulas](#without-any-data-formulas)
9. [Rebuilding everything from the sources](#rebuilding-everything-from-the-sources)
10. [How it works](#how-it-works)
11. [Repository layout](#repository-layout)
12. [Testing](#testing)
13. [Limitations and known differences](#limitations-and-known-differences)
14. [Version history](#version-history)
15. [Licensing](#licensing)
16. [Acknowledgements](#acknowledgements)

---

## What it calculates

| Area | What there is |
|---|---|
| **Positions** | Sun, Moon, Mercury to Pluto and the Earth, with speeds; seen from the Earth's centre, a place on the Earth, the Sun, the solar system's barycentre or another body; ecliptic, equatorial or Cartesian; of date, J2000 or ICRS; apparent, astrometric or geometric |
| **Lunar points** | Mean and true node; mean, osculating and natural apogee (Lilith); natural perigee |
| **More bodies** | Chiron, Pholus, Ceres, Pallas, Juno, Vesta; any numbered asteroid, planetary moons and planet centres from JPL kernels; 19 hypothetical bodies, and your own |
| **Fixed stars** | 3,644 stars with full space motion, by name or designation |
| **Sidereal** | 47 predefined ayanamsas, a user-defined one, any star held at any longitude, projection on the solar system's plane |
| **Houses** | 25 systems, cusp speeds, house positions, Gauquelin sectors, houses from a sidereal time |
| **Orbits and phases** | Kepler elements, nodes and apsides, greatest and least distance; phase, elongation, disc, magnitude |
| **Searches** | When any body reaches a longitude (seen from the Earth or the Sun), when it turns retrograde or direct, the Moon's node crossings, and any angle you can write as a function |
| **Eclipses** | Solar and lunar eclipses and occultations of planets and stars, anywhere or at a place: kind, magnitude, contacts, path, Saros series |
| **Horizon** | Rise, set, transits, twilights, refraction, raised horizons, azimuth and altitude |
| **Visibility** | First and last sights of planets, stars and the Moon; limiting magnitude; Yallop's crescent criterion |
| **Time** | ΔT from 720 BCE observations to today's, UTC with leap seconds, time zones, sidereal time, equation of time |
| **Without data files** | The same calculations from built-in formulas, marked approximate |

Against the Swiss Ephemeris 2.10 API, every public function has a counterpart or a stated reason for
having none: [docs/SWE_API.md](docs/SWE_API.md).

---

## Accuracy at a glance

| Check | Result |
|---|---|
| Packs vs JPL DE442/DE441 (geocentric directions, every segment) | ≤ 0.0005″ (typically 0.0002–0.0004″) |
| Reference chart (4 Apr 1970, Machilipatnam, True Lahiri) | ayanamsa, Lagna, sidereal time, sunrise, sunset exact to the published precision |
| vs Swiss Ephemeris 2.10.03, Sun–Saturn, 1950–2050, every flag set | 0.002–0.007″ (Jupiter 0.017″: newer JPL data here) |
| Fixed stars vs SE (both on Hipparcos 2007) | 0.0016″ |
| House systems and ARMC vs SE | 0.005″ |
| Chiron, Pholus, Ceres–Vesta vs JPL Horizons | ≤ 0.1″ (tested), planetary moons from JPL kernels ≤ 0.0005″ |
| Solar eclipse contacts vs NASA's Besselian elements (8 Apr 2005) | 0.4–0.8 s |
| Saros series and members vs SE | no mismatch |
| Sunrise/sunset/transit vs SE | 0.004–0.05 s |
| 540 random whole charts (1850–2050) vs an SE-based run | Lagna 0.0035″, Moon 0.014″, planets < 0.01″ |
| Formulas (no packs) vs the packs, over all 30,000 years | planets within about 1″ (2″ at the very ends), Moon 3″; [table](#how-good-they-are) |
| Speed | ~20–60 µs per position with speeds (JIT, Apple M-series); ~0.3 ms by formula |

Details and every measured difference, with its cause: [docs/VALIDATION.md](docs/VALIDATION.md).

---

## Quick start

Add the package as a git dependency (it is not on pub.dev yet):

```yaml
dependencies:
  veda_ephemeris:
    git: https://github.com/VivXwan/veda-ephemeris.git
```

A git dependency fetches the whole repository, including the 178 MB `packs/` folder. To avoid
that, copy `lib/` (with `LICENSE` and `NOTICE`) into your project, or use a path dependency on a
local clone.

Load the packs and the star catalogue, then calculate. The library takes **bytes**, so the app
decides where they come from (Flutter asset bundle, downloaded files, …):

```dart
import 'dart:io';
import 'package:veda_ephemeris/veda_ephemeris.dart';

final eph = VjEphemeris.fromBytes(
  packs: Directory('assets/vje').listSync().whereType<File>()
      .where((f) => f.path.endsWith('.vje'))
      .map((f) => f.readAsBytesSync()),
  starsCsv: File('assets/stars/stars.csv').readAsStringSync(),
);

// 4 April 1970, 17:50:40 IST = 12:20:40 UT.
final ut = eph.julday(1970, 4, 4, 12 + 20 / 60 + 40 / 3600);
final et = ut + eph.deltaT(ut); // Terrestrial Time for positions

const flags = SeFlag.swieph | SeFlag.speed;      // apparent positions with speeds
final moon = eph.calc(et, 1, flags);              // 1 = Moon
print('Moon ${moon.longitude}° (${moon.longitudeSpeed}°/day)');
```

In Flutter, load from the asset bundle:

```dart
final manifest = await AssetManifest.loadFromAssetBundle(rootBundle);
final packs = [
  for (final p in manifest.listAssets().where((a) => a.startsWith('assets/vje/')))
    (await rootBundle.load(p)).buffer.asUint8List(),
];
final eph = VjEphemeris.fromBytes(
    packs: packs, starsCsv: await rootBundle.loadString('assets/stars/stars.csv'));
```

(List `assets/vje/` and `assets/stars/` under `flutter: assets:` in the app's pubspec, or copy the
files into the app.)

### Sidereal (Vedic) positions

```dart
eph.setSidMode(SeConst.sidmLahiri);                       // traditional Lahiri
final sun = eph.calc(et, 0, SeFlag.swieph | SeFlag.truePos | SeFlag.sidereal);

// "True Lahiri / Chitrapaksha": Spica held at exactly 180°, here by its geometric place.
eph.setStarSidMode(',alVir', 180, flags: SeFlag.swieph | SeFlag.truePos);
final ayanamsa = eph.getAyanamsa(et);                     // 23°25′34.50″ here
final sunTrueLahiri = eph.calc(et, 0, SeFlag.swieph | SeFlag.truePos | SeFlag.sidereal);
```

### Houses, Lagna and sidereal time

```dart
final h = eph.houses(ut, 16.1667, 81.1333, 'P');    // UT, latitude, east longitude, Placidus
final lagnaSidereal = (h.ascmc[0] - ayanamsa) % 360;
final siderealTimeHours = h.ascmc[2] / 15;           // ARMC / 15
```

### Sunrise

```dart
const geo = (lon: 81.1333, lat: 16.1667, alt: 0.0);
const rsmi = SeConst.bitDiscCenter | SeConst.bitNoRefraction | SeConst.calcRise;
final rise = eph.riseTrans(ut, SeConst.sunBody, SeFlag.swieph | SeFlag.truePos, rsmi, geo); // JD UT
```

---

## Examples

All of these, and more, run in [`example/veda_ephemeris_example.dart`](example/veda_ephemeris_example.dart)
(`dart run example/veda_ephemeris_example.dart` from the repository's root). They use `eph`, `ut` and `et`
from the quick start, and:

```dart
const geo = (lon: 81.1333, lat: 16.1667, alt: 0.0);          // east, north, metres
final from = eph.julday(2026, 1, 1, 0);                       // 1 January 2026, 0h UT
```

### Other places to look from, other frames

```dart
eph.calc(et, SeBody.mars, SeFlag.helctr | SeFlag.j2000);      // from the Sun, equinox of J2000
eph.calc(et, SeBody.moon, SeFlag.equatorial);                 // right ascension and declination
eph.calcFrom(et, SeBody.earth, SeBody.jupiter, 0);            // the Earth seen from Jupiter
eph.setTopo(geo);
eph.calc(et, SeBody.moon, SeFlag.topoctr);                    // from a place on the Earth
eph.fixstar('Spica', et, 0);
```

### Orbits and phases

```dart
final o = eph.orbitalElements(et, SeBody.mars, 0);            // o.semiMajorAxis, o.eccentricity, …
final n = eph.nodesApsides(et, SeBody.mars, 0, method: NodeMethod.osculating);
final ph = eph.phenomena(et, SeBody.venus, 0);                // ph.phase, ph.elongation, ph.magnitude
```

### When does it happen?

```dart
final equinox = eph.crossingUt(SeBody.sun, 0, from, 0);       // Sun at 0° Aries: 2026-03-20 14:45:58 UT
final node = eph.moonNodeCrossingUt(from, 0);                 // node.jdUt, node.ascending
final turn = eph.stationUt(SeBody.mercury, from, 0);          // turn.jdUt, turn.longitude, turn.retrograde

// Every entry of Saturn into a sign in ten years, retrograde ones too:
final entries = eph.crossingsUt(SeBody.saturn, [for (var i = 0; i < 12; i++) 30.0 * i], from, from + 3653, 0);

// Any angle of your own; here the next full Moon (Terrestrial Time in and out):
double elongation(double jd) =>
    norm360(eph.calc(jd, SeBody.moon, 0).longitude - eph.calc(jd, SeBody.sun, 0).longitude);
final full = AngleSearch.next(elongation, 180, from + eph.deltaT(from), stepDays: 1);
eph.ttToUt(full);                                             // 2026-01-03 10:02:55 UT
```

### Eclipses and occultations

```dart
final e = eph.solarEclipse(from, types: Ecl.total);           // 2026-08-12 17:45:57 UT
final path = eph.solarEclipseWhere(e.maximum)!;               // greatest at 65.2° N, 25.2° W

const madrid = (lon: -3.7038, lat: 40.4168, alt: 650.0);
final here = eph.solarEclipseAt(from, madrid)!;               // here.maximum, here.firstContact, …
print('${here.aspect.magnitude}, Saros ${here.aspect.saros!.series}');      // 0.999, Saros 126

eph.lunarEclipse(from).aspect.umbralMagnitude;                // 1.151 on 2026-03-03
eph.lunarOccultation(from, SeBody.venus)!.maximum;            // the Moon covers Venus: 2026-06-17
```

`kind` is a sum of the `Ecl` bits: `e.kind & Ecl.total != 0`. Add `backward: true` for the last one before
a moment.

### Horizon and visibility

```dart
eph.riseTrans(from, SeBody.sun, 0, SeConst.calcRise, geo);                              // sunrise
eph.riseTrans(from, SeBody.sun, 0, SeConst.calcRise | SeConst.bitAstroTwilight, geo);   // dawn
eph.heliacalEvent(from, geo, SeBody.venus, HeliacalEvent.morningFirst)?.best;           // 2026-10-30
eph.gauquelinSector(from, SeBody.venus, 0, SectorMethod.withLatitude, geo);
```

`riseTrans` gives `null` where the body does not rise or set. `heliacalEvent` takes the air (`Air`) and
the observer's eye (`Eye`) too.

### Time

```dart
final t = eph.utcToJd(2016, 12, 31, 23, 59, 60.5);            // inside a leap second: t.tt, t.ut1
eph.ttToUtc(t.tt);                                            // 23:59:60.5 again
eph.equationOfTime(from) * 1440;                              // −3.33 minutes
eph.siderealTime(from);                                       // Greenwich, hours
```

### Errors

| Thrown | When |
|---|---|
| `VjeRangeError` | No loaded pack covers the moment, and formulas are off or do not reach it; also Chiron, Pholus and the asteroids 17–20 without their pack. `jdTdb` tells which pack to load |
| `EphemerisException` | Unknown star, unsupported flag or body, an asteroid or moon without its JPL kernel |
| `ArgumentError` | An argument outside its range; `housePos` where the system has no answer near the poles |
| `CrossingNotFound` | A search that never reaches its target |

---

## API

Everything is exported from `package:veda_ephemeris/veda_ephemeris.dart`.

### `VjEphemeris` (implements `Ephemeris`)

| Method | Does |
|---|---|
| `julday(y, m, d, hour, {gregorian})` / `revjul(jd, {gregorian})` | Calendar ⇄ Julian day (proleptic Gregorian or Julian; astronomical year numbering, 1 BCE = 0) |
| `deltaT(jdUt)` | ΔT = TT − UT in days (see [ΔT](#δt)) |
| `calc(jdEt, body, flags)` | Position: `values` = [lon/RA, lat/dec, distance AU, and their speeds per day] |
| `fixstar(name, jdEt, flags)` | Fixed star, by name (`Spica`), designation (`,alVir`, `,67Vir`) or both (`Spica,alVir`) |
| `setSidMode(mode)` / `getAyanamsa(jdEt, {nutation})` | Sidereal mode, and its **mean** ayanamsa (or, with `nutation: true`, from the true equinox) |
| `setStarSidMode(star, target, {flags, ssyPlane})` | Sidereal mode that holds a star at a longitude |
| `crossing(body, longitude, jdEt, flags, {backward})` | When a body next reaches (or last reached) a longitude |
| `crossings(body, longitudes, from, to, flags)` | Every time it passes one of several longitudes in a period, and whether it was retrograde |
| `station(body, jdEt, flags, {backward})` | When and where a body next stands still (or last did), and whether it turns retrograde or direct |
| `stations(body, from, to, flags)` | Every station in a period |
| `moonNodeCrossing(jdEt, flags, {backward})` | When and where the Moon crosses the ecliptic |
| `AngleSearch.next(...)` / `nextOf(...)` / `all(...)` | The same searches over any angle (elongations, sums of longitudes, …) for one target, the first of several, or all in a period |
| `SearchMotion.of(body, flags)` | The step and top speed those searches use for a body |
| `houses(jdUt, lat, lonEast, hsys)` | Cusps 1–12 (`cusps[1..12]`) and `ascmc` = [Asc, MC, ARMC, vertex, equatorial ascendant, …] |
| `housePos(jdUt, lat, lonEast, hsys, bodyLon, bodyLat)` | House position 1 ≤ p < 13 of a tropical ecliptic place (4.5 = middle of house 4). Placidus, Koch, Regiomontanus, Campanus, Polich–Page, Alcabitius and axial rotation use the body's latitude. Throws `ArgumentError` where the system has no answer near the poles |
| `riseTrans(jdUt, body, flags, rsmi, geo, {pressure, temperature})` | Next rise / set / upper or lower transit after `jdUt`, or `null` (circumpolar) |
| `azalt(...)` / `azaltRev(...)` | Ecliptic or equatorial ⇄ horizon (azimuth from the south, towards the west) |
| `refrac(alt, pressure, temperature, dir)` | Atmospheric refraction, true ⇄ apparent |
| `setTopo(geo)` | Observer for topocentric positions |

More methods, on the same object:

| Method | Does |
|---|---|
| `calcFrom(jdEt, body, center, flags)` | A body seen from another body |
| `nodesApsides`, `orbitalElements`, `distanceRange` | Nodes and apsides (mean or osculating), Kepler elements, greatest and least distance |
| `phenomena(jdEt, body, flags)`, `starMagnitude(star)` | Phase, elongation, disc, magnitude |
| `helioCrossing(body, longitude, jdEt, flags, {backward})` | When a planet reaches a longitude seen from the Sun |
| `housesArmc(armc, lat, eps, hsys)`, `gauquelinSector(...)` | Houses from the sidereal time; Gauquelin sectors by six methods |
| `solarEclipse`, `solarEclipseAt`, `solarEclipseWhere`, `solarEclipseAspect` | The next or last solar eclipse anywhere or at a place; where it is central and its path's limits; how it looks at a moment |
| `lunarOccultation`, `occultationAt`, `occultationWhere`, `occultationAspect` | The same for the Moon covering a planet or star |
| `lunarEclipse`, `lunarEclipseAt`, `lunarEclipseAspect` | Lunar eclipses, all with Saros series and member |
| `visualLimit`, `heliacalEvent`, `heliacalDetails` | The faintest star visible beside a body; first and last sights of planets, stars and the Moon; the crescent by Yallop's criterion |
| `utcToJd`, `ttToUtc`, `ut1ToUtc`, `utcTimeZone` | UTC with leap seconds (`addLeapSecond` for new ones), time zones |
| `siderealTime`, `equationOfTime`, `localMeanToApparent`, `localApparentToMean` | Sidereal and local times |
| `setDeltaT(days)`, `setTidalAcceleration(value)` | ΔT of your own, or fitted to another lunar tidal acceleration |
| `calcUt`, `fixstarUt`, `crossingUt`, … | Every call that takes TT, for UT |
| `addKernel(SpkKernel(bytes))`, `defineFictitious(number, orbit)` | More bodies (below) |

Functions: `cotrans` (ecliptic ⇄ equator, with speeds), `angleDifference`, `angleMidpoint`,
`splitSexagesimal`, `dayOfWeek`, `refracExtended`, `standardPressure`, `bodyName`, `bodyRadiusKm`,
`sidModeName`, `houseSystemName`.

### Flags (`SeFlag`)

Combine with `|`; 0 gives the apparent geocentric place on the true ecliptic and equinox of date.

| Flag | Effect |
|---|---|
| `speed` | Speeds per day in `values[3..5]` |
| `helctr`, `baryctr`, `topoctr` | Seen from the Sun, the solar system's barycentre, the place given to `setTopo` |
| `truePos` | Geometric place: no light time, aberration or deflection |
| `noAberr`, `noGDefl`, `astrometric` | Without aberration; without the Sun's light deflection; without both |
| `noNut` | Mean equinox and equator of date |
| `j2000`, `icrs` | Equinox of J2000; without the bias between ICRS and J2000 |
| `equatorial` | Right ascension and declination |
| `sidereal` | Longitudes in the current sidereal mode |
| `xyz`, `radians` | Cartesian coordinates in AU; angles in radians |
| `approximate` | Only in `CalcResult.returnFlags`: the place came from formulas |

### Bodies

| Number | Body | Data |
|---|---|---|
| −1 | obliquity and nutation | — |
| 0–9, 14 | Sun, Moon, Mercury … Pluto; Earth | planet packs |
| 10, 11 | mean and true (osculating) lunar node | — |
| 12, 13, 21, 22 | mean, osculating and natural (interpolated) lunar apogee; natural perigee | — |
| 15–20 | Chiron, Pholus, Ceres, Pallas, Juno, Vesta | [small-body packs](#small-bodies) |
| 40–58 | the eight Uranian planets, Transpluto, Nibiru, Harrington's X, Leverrier's and Adams's Neptune, Lowell's and Pickering's Pluto, Vulcan, White Moon, Proserpina, Waldemath's moon. **These do not exist**; `defineFictitious` adds others up to 999 | built in |
| 9000 + n | planetary moon or planet centre with NAIF number n: 9501 Io, 9599 Jupiter itself (5 is its system's centre of mass) | a JPL kernel |
| 10000 + n | numbered asteroid n | a JPL kernel |

Any other asteroid comes from an SPK file of [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/),
moons from JPL's [satellite kernels](https://ssd.jpl.nasa.gov/ftp/eph/satellites/bsp/). A kernel too
large for memory can be read piece by piece:

```dart
eph.addKernel(SpkKernel(File('eros.bsp').readAsBytesSync()));
final eros = eph.calc(et, 10433, SeFlag.speed);

final f = File('jup365.bsp').openSync();
eph.addKernel(SpkKernel.reader((offset, length) => (f..setPositionSync(offset)).readSync(length)));
final io = eph.calc(et, 9501, SeFlag.speed);
```

### Eclipses

```dart
final next = eph.solarEclipse(ut);                         // anywhere
print('${eph.revjul(next.maximum)} total: ${next.kind & Ecl.total != 0}');
final here = eph.solarEclipseAt(ut, geo);                  // seen from a place
print('${here?.aspect.magnitude}, Saros ${here?.aspect.saros?.series}');
```

Semantics worth knowing (they match the Swiss Ephemeris API's behaviour):

- `sidereal` longitudes are measured from the **mean** equinox: tropical (no nutation) − ayanamsa.
- `equatorial` output ignores `sidereal`: RA/Dec on the mean equator of date.
- The mean node includes nutation unless `noNut`; the true node is osculating.
- Mean Lilith is the apogee of the mean lunar orbit, on that orbit (latitude up to ±5.15°), at the
  mean apogee distance; it includes nutation unless `noNut`.
- `riseTrans` takes the standard pressure of the observer's height unless `pressure` is given.
- `riseTrans` honours `truePos` (Swiss Ephemeris 2.10 ignores it there; 2.02 honoured it).
- What is thrown when: [Errors](#errors).

### Lower level

- `VjePack(bytes)`, `VjeStore` — one pack / a set of packs; `state(VjeBody, jdTdb)` gives raw
  ICRF positions (km) and velocities (km/day).
- `StarCatalogue.parse(csv)`, `Star.barycentric(jd)` — the star catalogue and straight-line space
  motion.
- `deltaTSeconds(jdUt)`, `deltaTDays(jdUt)`.
- `nutationModel` — `NutationModel.iau2000b` (default; within 1 mas of 2000A, ~17× faster) or
  `iau2000a`.

---

## Sidereal modes (ayanamsas)

`setSidMode(mode)` with the Swiss Ephemeris mode numbers:

| Mode | Name | Definition used |
|---|---|---|
| 0 | Fagan/Bradley | 24°02′31.36″ on 1 Jan 1950 |
| 1 | Lahiri | 23°15′00.658″ (true) on 21 Mar 1956 0h TT (Indian Astronomical Ephemeris 1985) |
| 2 | DeLuce | 0° on 1 Jan 1 BCE (Julian) |
| 3 | Raman | 21.014210012518° at J1900.0 |
| 4 | Usha-Shashi | 18°39′39.46″ at J1900.0 |
| 5 | Krishnamurti | 22.363889° at J1900.0 |
| 6 | Djwhal Khul | 26.9630976° at J1900.0 |
| 7 | Yukteshwar | 21.082222° at J1900.0 |
| 8 | J.N. Bhasin | 21.365556° at J1900.0 |
| 9, 10, 11 | Babylonian (Kugler 1, 2, 3) | −5°40′, −4°16′, −3°25′ on 1 Jan 100 BCE |
| 12 | Babylonian (Huber) | −4°28′ on 1 Jan 100 BCE |
| 13 | Babylonian (η Piscium) | −5°04′46″ on 1 Jan 130 BCE |
| 14 | Aldebaran at 15° Taurus | from the catalogue, on 1 Jan 100 BCE |
| 15 | Hipparchus | −9°20′ at JD 1674484 |
| 16 | Sassanian | 0° at JD 1927135.8747793 |
| 17 | Galactic Centre at 0° Sagittarius | apparent Sgr A* (Reid & Brunthaler 2004) |
| 18 | J2000 | 0° at J2000.0 |
| 19 | J1900 | 0° at J1900.0 |
| 20 | B1950 | 0° at B1950.0 |
| 21, 22 | Surya Siddhanta | 0° at Kali 3600 (21 Mar 499, 7:30:31.57 UT); 22: at the mean Sun |
| 23, 24 | Aryabhata | 0° at Kali 3600 (6:56:55.57 UT); 24: at the mean Sun |
| 25, 26 | Surya Siddhanta Revati, Citra | ζ Piscium at 359°50′, Spica at 180° in polar longitude, AD 499 |
| 27 | True Citra | Spica at 180° (0° Libra) |
| 28 | True Revati | ζ Piscium at 359°50′ (29°50′ Pisces) |
| 29 | True Pushya (P.V.R. Narasimha Rao) | δ Cancri at 106° (16° Cancer) |
| 30 | Galactic Centre (Gil Brand) | Sgr A* at the golden section of 0° Scorpio – 0° Aquarius |
| 31, 32, 33 | Galactic equator | its node at 0° Sagittarius (IAU 1958 pole; pole of Liu et al. 2011), or at mid-Mula |
| 34 | Skydram (Mardyks) | 30° at the autumn equinox of 1998 |
| 35 | True Mula (Chandra Hari) | λ Scorpii at 240° (0° Sagittarius) |
| 36 | Dhruva Galactic Centre (Wilhelm) | Sgr A*, projected along its hour circle, at mid-Mula |
| 37 | Aryabhata 522 | 0° at the equinox of Shaka 444 |
| 38 | Babylonian (Britton) | −3.2° on 1 Jan 1 BCE |
| 39 | Vedic (Sheoran) | δ Cancri at 103.49264° |
| 40 | Galactic Centre (Cochrane) | Sgr A* at 0° Capricorn |
| 41 | Galactic equator (Fiorenza) | 25° on 1 Jan 2000 |
| 42 | Vettius Valens | −2.9422° on 1 Jan 150 |
| 43 | Lahiri 1940 | 22°26′45.50″ at J1900.0 |
| 44, 45 | Lahiri, Krishnamurti (Senthilathiban) | 0° at the equinox of 285; of 291 |
| 46 | Lahiri (ICRC) | as 1, with 23°15′00″ |
| 255 | User-defined | `setSidMode(255, t0: jdTt, ayanT0: degrees)`; add `SeConst.sidbitUserUt` when `t0` is UT |

Each epoch mode is carried to other dates by the "traditional" algorithm: the vernal point's
motion measured on the ecliptic of the mode's epoch (Vondrák 2011). The "True" modes hold the
star's apparent place (aberration and light deflection, mean ecliptic of date) at its longitude,
so they need the star catalogue.
`setStarSidMode(star, longitude, flags:, ssyPlane:)` does the same with any star and longitude, for
the geometric, astrometric or topocentric star if the flags say so, and also on the solar-system
plane. (Pass the flags used for the bodies: the apparent star swings up to 20″ through the year.)

Option bit `SeConst.sidbitSsyPlane` (0x200): sidereal positions on the solar system's invariable
plane (Souami & Souchay 2012), counted from the mode epoch's vernal point on that plane plus its
ayanamsa. This is used, for example, by the Jagannatha ayanamsa. As in Swiss Ephemeris, the modes anchored
to a star or the Galaxy ignore it. `SeConst.sidbitEclT0` gives coordinates on the mean ecliptic of the
mode's epoch; modes 18–20 and 34 always do, latitude included, unless `SeConst.sidbitEclDate`.

---

## Data packs

(To calculate with no packs at all, see [Without any data: formulas](#without-any-data-formulas).)

| Folder | Packs | Span | Size | Meant for |
|---|---|---|---|---|
| [`packs/`](packs/) | all 300 | 13,141 BCE – AD 17,139 | 178 MB | the complete ephemeris; servers; download-on-demand sources |
| [`assets/vje/`](assets/vje/) | 6 (copies of `packs/vje_m002` … `vje_p003`) and `small_bundled.vje` | 1798–2403 | 4 MB | bundling inside an app |
| [`packs/small/`](packs/small/) | 19 | see below | 8 MB | asteroids and Centaurs at other times |

The set starts and ends about 60 years inside DE441's own limits (13,200 BCE – AD 17,191) so that
every pack is a whole 36,864 days. Packs from 1697 to 2504 come from DE442; the two packs either
side (1596–1697, 2504–2605) blend smoothly between DE441 and DE442, so the two JPL solutions join
without a jump (they differ by up to ~30,000 km for Uranus there); all others come from DE441.

[`packs/manifest.json`](packs/manifest.json) lists every pack's range, JPL source and SHA-256
(`test/full_range_test.dart` checks them). Load any subset: a `VjeStore` picks the pack that
covers each moment, and a moment outside them throws `VjeRangeError`, or is
calculated from [formulas](#without-any-data-formulas) if you allow it. A typical app bundles
`assets/vje/` and downloads further packs when a user asks for an earlier or later date.

### Small bodies

`small_bundled.vje` holds Chiron, Pholus, Ceres, Pallas, Juno and Vesta for 1798–2403. For other times:

| Packs | Bodies | Span |
|---|---|---|
| `small_main_m10` … `small_main_p06` | Ceres, Pallas, Juno, Vesta | 7999 BCE – AD 8997 |
| `small_chiron` | Chiron | AD 676 – 4649 |
| `small_pholus` | Pholus | 2958 BCE – AD 5027 |

The Centaurs' spans end where close encounters with Saturn make their paths unpredictable. Near those
ends their places are good to some tenths of a degree, and no better in any ephemeris.

### Downloading packs

Every pack and `manifest.json` are attached to the [`packs-v1` release](https://github.com/VivXwan/veda-ephemeris/releases/tag/packs-v1), one file each, at

```
https://github.com/VivXwan/veda-ephemeris/releases/download/packs-v1/<file>
```

for example `…/packs-v1/vje_m005.vje`. The [small-body packs](#small-bodies) and their own
`manifest.json` are on the [`small-packs-v1` release](https://github.com/VivXwan/veda-ephemeris/releases/tag/small-packs-v1)
in the same way (`…/releases/download/small-packs-v1/small_chiron.vje`). The links redirect to GitHub's download servers and support
HTTP range requests, so interrupted downloads can resume. Check each file's SHA-256 against a copy
of `manifest.json` that ships with your app, not one fetched alongside the packs, so a changed or
damaged download is rejected. A release's files are never replaced: a new build of the packs gets
a new release tag.

### Pack layout

Pack *i* covers TDB JD `[2451545 + 36864·i, 2451545 + 36864·(i+1))`, about 101 years. That is a
multiple of every body's segment length, so segments never straddle packs. Packs that lie wholly
inside DE442's span come from DE442 (the outermost two blended with DE441, see above); all others
come from DE441.

### Format (`.vje`, little-endian)

```
header (36 bytes): "VJE1", u16 version = 1, u16 bodies, f64 start JD, f64 end JD (TDB),
                   f64 EMRAT (Earth/Moon mass ratio), u16 source (441 or 442),
                   u16 flags (1 = blended with DE441 towards the pack's outer edge)
per body (36 bytes): u16 body, u16 index stride, f64 segment days, f64 quantum (km),
                     u32 segments, u32 index offset, u32 data offset, u32 data length
index: u32 byte offsets (within the body's data) of every stride-th segment
data: per segment, per x/y/z: u8 coefficient count, then zigzag-LEB128 varints in units of the quantum
```

Bodies: Moon (geocentric), Earth–Moon barycentre, Sun, Mercury, Venus, Mars, Jupiter, Saturn,
Uranus, Neptune and Pluto (system barycentres), all ICRF, relative to the solar-system barycentre
except the Moon. Earth = EMB − Moon/(1 + EMRAT).

Segment lengths and degrees were chosen by measurement. Tolerances: 0.0005″ geocentric at each
body's closest approach, split between the body (0.6) and the Earth (0.4, sized at Venus's 0.26 AU).

---

## Without any data: formulas

The planets and the Moon can also come from formulas inside the library, over the same time as the full
set of packs (13,141 BCE – AD 17,139) and with no pack at all. They are approximate, and off unless asked for:

```dart
// Packs where there are some, formulas elsewhere:
final eph = VjEphemeris.fromBytes(packs: packs, starsCsv: stars, formulas: FormulaUse.whenMissing);
if (eph.isApproximate(et)) print('approximate');   // also: returnFlags & SeFlag.approximate

// No data at all:
final small = VjEphemeris.fromFormulas(starsCsv: stars);
```

| `FormulaUse` | Effect |
|---|---|
| `never` (default) | Packs only; a moment outside them throws `VjeRangeError` |
| `whenMissing` | Packs where they are loaded, formulas elsewhere |
| `always` | Formulas everywhere, even where a pack is loaded |

Houses, eclipses, risings, crossings and the rest work on them too. Chiron, Pholus and the asteroids
still need their packs. A place takes about 0.3 ms, several times longer than from a pack.

### How good they are

Apparent geocentric longitudes against the packs, 3,500 random moments per body over the whole time (rms in
the worst of seven spans, and the greatest difference found):

| Body | rms | greatest | | Body | rms | greatest |
|---|---|---|---|---|---|---|
| Sun | 0.05″ | 0.16″ | | Saturn | 0.32″ | 1.24″ |
| Moon | 0.57″ | 2.1″ | | Uranus | 0.17″ | 0.58″ |
| Mercury | 0.05″ | 0.24″ | | Neptune | 0.17″ | 0.62″ |
| Venus | 0.11″ | 0.83″ | | Pluto | 0.11″ | 0.42″ |
| Mars | 0.07″ | 0.53″ | | True node | 4.9″ | 21″ |
| Jupiter | 0.32″ | 1.05″ | | Osculating apogee | 18″ | 99″ |

Near the joins and the ends the Moon reaches 3.0″ and Venus 1.2″, and in the very first and last decades
Jupiter and Neptune 1.9″ and Saturn 2.2″. The mean node and the Ascendant do not change at all; eclipses and
equinoxes stay within 2 s and sunrise within 0.01 s.

For comparison, Swiss Ephemeris' own formula mode (after Moshier), which covers 3000 BCE – AD 3000, against
the same packs: the Moon up to 12″ in AD 1000–3000 and up to 581″ before 1000 BCE
([docs/VALIDATION.md](docs/VALIDATION.md)).

### How they are made

They are this project's own, fitted to its JPL packs by [`tool/fit_series.dart`](tool/fit_series.dart).
Nothing of Moshier's program, which is under the GPL, was used.

- **Planets:** the six elements of the osculating orbit (about the Sun up to Mars, about the solar system's
  barycentre from Jupiter on) are polynomials in time plus 60 to 260 periodic terms. The fit finds the
  periods one after another in the spectrum of what is left; each amplitude may itself change with time.
- **Moon:** longitude, latitude and distance in the arguments of the lunar theory, some 200 terms, then some
  200 more found as for the planets.
- **Five sets** of 6,200 years cover the span, joined in 7030 BCE, 1010 BCE, AD 5009 and AD 11,029. One
  calculation never mixes two sets, or a set and a pack, so speeds have no jump at a join, and places shift by no
  more than the errors above. The tables take 0.9 MB of source code.

---

## Rebuilding everything from the sources

Nothing generated needs to be trusted: every table and pack can be rebuilt. Source downloads go in
`.ephe-src/` (git-ignored).

```sh
# 1. JPL ephemerides (public domain): DE442 120 MB, DE441 3.3 GB
mkdir -p .ephe-src/jpl && cd .ephe-src/jpl
curl -O https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de442.bsp
curl -O https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de441.bsp
cd ../..

# 2. Packs: bundled 1798–2403, or all 300 (≈ 3–5 minutes compiled)
dart run tool/build_vje.dart assets/vje -2 3
dart compile exe tool/build_vje.dart -o /tmp/build_vje && /tmp/build_vje packs -150 149
# (then regenerate packs/manifest.json: see tool/make_manifest.py)

# 2b. Small bodies (sb441-n16.bsp 616 MB from JPL; chiron.bsp, pholus.bsp from Horizons)
dart run tool/build_small.dart assets/vje bundled
for i in -10 -9 -8 -7 -6 -5 -4 -3 -2 -1 0 1 2 3 4 5 6; do dart run tool/build_small.dart packs/small main $i; done
dart run tool/build_small.dart packs/small chiron
dart run tool/build_small.dart packs/small pholus
python3 -I tool/make_manifest.py packs/small

# 2c. The Moon's series and the Saros table, from the packs
dart run tool/fit_moon.dart > lib/src/vj/moon_series.dart
dart run tool/gen_saros.dart packs

# 2d. The formulas, from the packs: SET (0–4) BODY TERMS as in docs/DATA_SOURCES.md; some 40 minutes in all
dart compile exe tool/fit_series.dart -o /tmp/fit_series
/tmp/fit_series fit 2 1 200 /tmp/series   # … and the other sets and bodies
/tmp/fit_series write /tmp/series > lib/src/vj/series_table.dart

# 3. ERFA tables (from a checkout of github.com/liberfa/erfa)
git clone --depth 1 https://github.com/liberfa/erfa .ephe-src/erfa
python3 -I tool/gen_erfa_tables.py .ephe-src/erfa/src

# 4. ΔT tables: Skyfield's bundled SMH 2016 table + historic table, IERS finals
#    (see the header of tool/gen_deltat.py for the files and where they go)
python3 -I tool/gen_deltat.py .ephe-src/deltat

# 5. Star catalogue: CDS VizieR (I/311, IV/27A, III/213) and the IAU WGSN names
#    (see the header of tool/build_stars.py)
python3 -I tool/build_stars.py .ephe-src/stars
```

The builder checks every segment densely against the JPL file and raises the polynomial degree
where needed, so the tolerance is guaranteed, not sampled.

---

## How it works

Pipeline for one apparent position at TT `t`:

1. TDB = TT + (TDB−TT). Uses a two-term approximation (Kaplan 2005), within ~50 µs of the full
   Fairhead–Bretagnon series, which is also included.
2. Barycentric Earth from the EMB and geocentric Moon packs; target from its pack.
3. Light time: three iterations of `P(t − τ) − E(t)`.
4. Light deflection by the Sun (`eraLd`), then annual aberration (`eraAb`, relativistic).
5. ICRS → mean equator of date: Vondrák 2011 long-term precession with frame bias (`eraLtpb`).
   Then nutation (`eraNut00b`/`a`) → true equator of date.
6. Ecliptic of date via the true obliquity (Vondrák mean obliquity + Δε), or equatorial output.
7. Speeds by central differences.

**Fixed stars:** Hipparcos 2007 (epoch J1991.25) with parallax, proper motion and radial
velocity, moved in a straight line, then parallax, deflection (`eraLdsun`) and aberration.

**Sidereal time:** IAU 2006 GMST plus the equation of the equinoxes for 1850–2050. Outside that
window it is the Earth rotation angle minus the equation of the origins, taken from the same
Vondrák/nutation matrix as the planets and joined continuously at both ends. This keeps the Lagna
consistent with the planets over millennia.

**Houses:** equal (`A`, `E`), Alcabitius (`B`), Campanus (`C`), equal from the MC (`D`), Carter
(`F`), Gauquelin's 36 sectors (`G`), horizontal (`H`), Sunshine (`I` Makransky, `i` Treindl), Savard
(`J`), Koch (`K`), Pullen (`L`, `Q`), Morinus (`M`), whole sign from Aries (`N`), Porphyry (`O`),
Placidus (`P`), Regiomontanus (`R`), Sripati (`S`), Polich–Page (`T`), Krusinski (`U`), Vehlow (`V`),
whole sign (`W`), axial rotation (`X`) and APC (`Y`), built from first principles (great-circle
constructions and semi-arc iterations). Inside the polar circles Placidus and Koch become Porphyry,
and the Ascendant is kept following the MC, as in Swiss Ephemeris.

**Eclipses and occultations:** the Moon's and the other body's discs and shadow cones on the Earth's
ellipsoid, solved from the apparent places at every step, with one lunar radius (0.2725076 Earth
radii). Lunar eclipses use Danjon's enlargement of the shadow.

**Heliacal events:** Schaefer's model of sky brightness, extinction and the eye; the Moon's crescent
also by Yallop's criterion. Such predictions are good to a day or two at best: the air decides.

**Crossings and stations:** a search samples the angle in steps short enough for the body, and splits a step
where the motion turns back. A longitude reached just before a station and again just after it is therefore met
twice, even when both fall in one step. Time in which the body, at its greatest speed, cannot reach the target is
skipped. A station is the moment the longitude speed is zero, good to about a second for the planets. The true
node turns several times a month, at times twice within minutes.

**Rise/set:** an altitude-crossing search with horizontal parallax; upper limb, centre or lower limb;
refraction (Saemundsson), a raised or dipped horizon, twilights, and stars.

**Nodes and apsides:** the mean lunar node and apogee follow the published ELP2000-85 elements; the true node
and the osculating apogee come from the Moon's position and velocity at the moment. The natural apogee and
perigee are series fitted to the actual passages of the Moon in the packs (`tool/fit_moon.dart`). Planetary
mean elements are those of Simon et al. 1994.

**Chiron and Pholus:** JPL Horizons gives them for 1600–2500; outside, their orbits are integrated here
(`tool/integrate.dart`, Gauss–Legendre of order 16) with the planets of the packs.

**Saros:** the series are worked out from the packs (`tool/gen_saros.dart`) and numbered after van den Bergh.

### ΔT

| Span | Source |
|---|---|
| before 720 BCE | Cubic join (800 years) to the SMH 2016 long-term parabola, then the parabola |
| 720 BCE – 1955 | Stephenson, Morrison & Hohenkerk 2016 splines, with the 2020 addendum |
| 1955 – Dec 2026 | Observed: yearly values with 4-point cubic interpolation (historic table, then IERS) |
| after Dec 2026 | Cubic join from the current trend to the parabola by AD 2800 |

To refresh the observed part, re-run `tool/gen_deltat.py` with a new IERS `finals` file.

---

## Repository layout

| Path | Contents |
|---|---|
| `lib/veda_ephemeris.dart` | Public exports |
| `lib/src/ephemeris.dart` | The `Ephemeris` interface, flags, constants, result types |
| `lib/src/vje.dart` | `.vje` pack reader (`VjePack`, `VjeStore`) |
| `lib/src/vj/vj_ephemeris.dart` | `VjEphemeris`: the implementation |
| `lib/src/vj/reduce.dart` | Apparent places (light time, deflection, aberration, frames) |
| `lib/src/vj/erfa.dart`, `erfa_tables.dart` | ERFA ports and their coefficient tables (generated) |
| `lib/src/vj/houses.dart` | House systems |
| `lib/src/crossings.dart` | Searches for the moment an angle reaches a value |
| `lib/src/eclipses.dart`, `saros.dart`, `saros_table.dart` | Eclipses and occultations; Saros series (generated table) |
| `lib/src/horizon.dart`, `visibility.dart` | Risings, refraction, sectors; limiting magnitude and heliacal events |
| `lib/src/time.dart`, `universal.dart` | UTC and local times; the calls in UT |
| `lib/src/phenomena.dart`, `names.dart`, `coordinates.dart` | Phases and magnitudes; names; coordinate turns |
| `lib/src/spk.dart` | JPL kernels (SPK types 1, 2, 3, 21) |
| `lib/src/vj/orbits.dart`, `moon_series.dart`, `fictitious.dart` | Orbital elements, the Moon's natural apsides (generated series), hypothetical bodies |
| `lib/src/vj/series.dart`, `series_table.dart` | Planets and Moon by formula (generated table) |
| `lib/src/vj/stars.dart` | Star catalogue and space motion |
| `lib/src/vj/ayanamsa_modes.dart` | Sidereal mode definitions |
| `lib/src/vj/deltat.dart`, `deltat_tables.dart` | ΔT model and data (generated) |
| `assets/vje/` | Bundled packs, 1798–2403, with the small bodies' |
| `assets/stars/stars.csv` | 3,644 stars (Bayer/Flamsteed/IAU names) |
| `packs/` | The complete set: 300 packs and `manifest.json` (range, source, SHA-256 of each); also on the `packs-v1` release; `packs/small/`: 19 packs of small bodies, also on the `small-packs-v1` release |
| `tool/` | `spk.dart` (JPL SPK/DAF reader), `fit.dart`, `build_vje.dart`, `build_small.dart` with `integrate.dart` (the Centaurs' orbits), `fit_series.dart` (the formulas), `fit_moon.dart` (natural apsides), `gen_saros.dart`, and the other table generators |
| `example/` | The examples above as one program |
| `third_party/` | Licence notices of ERFA (BSD-3) and Skyfield (MIT) |
| `docs/` | `ROADMAP.md` (the stages of the work), `SWE_API.md` (each Swiss Ephemeris call and its counterpart), `DATA_SOURCES.md` (every input and its terms), `VALIDATION.md` (all checks and differences) |

---

## Testing

```sh
flutter test        # (dev dependencies use Flutter's test package)
flutter analyze
```

- `test/erfa_test.dart`: the ports against ERFA's published test values.
- `test/vje_test.dart`: the bundled packs cover 1798–2403 without gaps.
- `test/full_range_test.dart`: the 300 packs match the manifest, cover 13,141 BCE – AD 17,139
  without gaps, and agree at every pack boundary.
- `test/formulas_test.dart`: the formulas against the packs in every era, at the joins and with no pack at all.
- `test/vj_deltat_test.dart`: ΔT anchors and smooth joins.
- `test/reference_test.dart`: the reference chart, golden values, every house system, errors.
- `test/orbits_test.dart`, `phenomena_test.dart`, `small_bodies_test.dart`, `eclipses_test.dart`,
  `horizon_test.dart`, `visibility_test.dart`, `time_test.dart`, `universal_test.dart`,
  `house_systems_test.dart`, …: each feature, against published values where there are any.
- `test/tool/vje_test.dart`: rebuilds a pack and checks it against DE442 (runs only when
  `.ephe-src/jpl/de442.bsp` is present).

The comparisons against Swiss Ephemeris (results in [docs/VALIDATION.md](docs/VALIDATION.md)) are
not in this repository, because they need Swiss Ephemeris itself, which this project does not
include or depend on.

---

## Limitations and known differences

- Chiron, Pholus and the four asteroids need their packs at other times than 1798–2403; further
  asteroids and planetary moons need JPL kernels. Magnitudes of such asteroids need H and G
  (`phenomena(..., h:, g:)`).
- UTC knows the leap seconds announced so far; add later ones with `addLeapSecond`.
- Not provided: older precession and nutation models, Moshier's ephemeris (there are [formulas](#without-any-data-formulas) of our own), reading of `.se1` files
  ([docs/SWE_API.md](docs/SWE_API.md)).
- Outside 1600–2100 the real uncertainty of ΔT (minutes in antiquity, hours by 3000 BCE)
  dominates. Planet positions stay good; the Lagna, houses and Moon timing do not.
- Each difference from Swiss Ephemeris (JPL version, the mean-node theory, far-era obliquity and
  sidereal time, ΔT model, a few ayanamsa constants, refraction above 5°, the topocentric Moon) is
  measured and explained in [docs/VALIDATION.md](docs/VALIDATION.md).

---

## Version history

**0.4.0**: stations, and crossings that miss nothing
- `station`, `stations` and `crossings`, also in UT; `AngleSearch.nextOf`; `SearchMotion`.
- `AngleSearch` finds both crossings of a target around a turn, also inside one step. `all` gives its results in
  time order throughout. `maxSpeed` and `slack` let a search skip time, `maxDays` limits it.
- Fixed: `crossing` could miss a planet that turned within a day of the longitude.

**0.3.0** (`53108d0`): calculation without data files
- Formulas for the Sun, Moon and planets over the whole span of the packs: `FormulaUse`,
  `VjEphemeris.fromFormulas`, `isApproximate`, `SeFlag.approximate`.
- Off by default, so nothing changes for code written for 0.2.0.

**0.2.0** (`9061ee0`): the full feature set of a professional ephemeris, in eleven [stages](docs/ROADMAP.md)
- Places from the Sun, the barycentre or another body; J2000, ICRS, Cartesian and radian output.
- Osculating and natural lunar apsides; nodes, apsides, elements and distances of the planets.
- Phases, magnitudes, discs; every predefined ayanamsa; every house system, cusp speeds, Gauquelin sectors.
- UTC and leap seconds, local times, a ΔT of your own; twilights, disc options and raised horizons for risings.
- Eclipses and occultations with Saros series; heliacal events and limiting magnitude.
- Chiron, Pholus and four asteroids in packs (release `small-packs-v1`); JPL kernels; hypothetical bodies.
- Heliocentric crossings, and a UT form of every call.
- Fixed: the Sun's radius in risings; the sidereal time and equinox of `noNut` houses; `crossing` gave up after
  11 years, before a return of Saturn.
- To mind when upgrading: star magnitudes are V instead of Hipparcos' Hp, and other implementations of the
  `Ephemeris` interface must add its new members.

**Before 0.2.0**
- Sidereal modes held by any star, and searches for crossings (`d636e4e`).
- Mean Lilith, `housePos`, further ayanamsas and house systems; fixes to the true node and to houses inside
  the polar circles (`4a7f119`).
- All 300 packs, with DE441 and DE442 joined without a jump (`8971769`, release `packs-v1`).

**0.1.0** (`4b32aef`): the first version
- JPL packs, apparent places, fixed stars, houses, rise and set, ΔT and the first sidereal modes.

---

## Licensing

**Apache License 2.0** ([LICENSE](LICENSE)), Copyright 2026 Vivaswan. Anyone may use, modify and
distribute it, also in closed-source and commercial software, provided that they:
- keep the licence and the [NOTICE](NOTICE) file (with its third-party attributions);
- state significant changes they make.

The licence includes a patent grant from contributors. Contributions are accepted under the same
licence.

Third-party parts keep their own terms, all compatible with Apache-2.0 (details in
[NOTICE](NOTICE) and [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md)):
- ERFA ports: BSD 3-clause ([third_party/erfa/LICENSE](third_party/erfa/LICENSE)).
- ΔT tables via Skyfield: MIT ([third_party/skyfield/LICENSE](third_party/skyfield/LICENSE)).
- JPL ephemerides: public domain.
- IERS, CDS/VizieR and IAU data: free use with acknowledgement.

---

## Acknowledgements

NASA JPL (DE442, DE441, SB441, Horizons) · ERFA / IAU SOFA · Stephenson, Morrison & Hohenkerk (ΔT) · IERS ·
CDS/VizieR (Hipparcos, IV/27A, III/213) · IAU WGSN (star names) · Skyfield (B. Rhodes) ·
Vondrák, Capitaine & Wallace (precession) · B. E. Schaefer (visibility) · B. D. Yallop (crescent) ·
Mallama & Hilton (magnitudes) · Souami & Souchay (invariable plane) · Reid &
Brunthaler (Sgr A*).
