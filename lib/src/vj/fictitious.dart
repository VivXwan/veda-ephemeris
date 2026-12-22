// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Bodies that astrologers use and no one has seen: unperturbed orbits from
/// published elements. **These planets do not exist.**
library;

import 'dart:math' as math;

import 'erfa.dart';

/// An orbit from mean elements, about the Sun or (if [geocentric]) the
/// Earth. Every angle is a polynomial in centuries since [epoch], in
/// degrees; with a constant [meanAnomaly] alone the body moves by Kepler's
/// third law.
final class FictitiousOrbit {
  const FictitiousOrbit(
      {required this.name,
      required this.epoch,
      required this.equinox,
      required this.meanAnomaly,
      required this.semiMajorAxis,
      this.eccentricity = 0,
      this.argumentOfPerihelion = const [0],
      this.ascendingNode = const [0],
      this.inclination = const [0],
      this.geocentric = false});

  final String name;

  /// Julian day (TT) of the elements.
  final double epoch;

  /// Julian day of the ecliptic and equinox they refer to; null: of date.
  final double? equinox;
  final List<double> meanAnomaly;

  /// AU.
  final double semiMajorAxis;
  final double eccentricity;
  final List<double> argumentOfPerihelion, ascendingNode, inclination;
  final bool geocentric;

  static double _at(List<double> c, double t) {
    var v = 0.0;
    for (final x in c.reversed) {
      v = v * t + x;
    }
    return v;
  }

  /// Place in AU in the ICRF, from the Sun or the Earth, at TT [jd].
  Vec3 position(double jd) {
    final t = (jd - epoch) / 36525, a = semiMajorAxis, e = eccentricity;
    var m = _at(meanAnomaly, t);
    // The Gaussian constant in degrees a day.
    if (meanAnomaly.length == 1) m += 0.985607668601425 / (a * math.sqrt(a)) * (jd - epoch);
    m = m % 360 * dd2r;
    var x = m + e * math.sin(m);
    for (var k = 0; k < 50; k++) {
      final d = (x - e * math.sin(x) - m) / (1 - e * math.cos(x));
      x -= d.clamp(-1.0, 1.0);
      if (d.abs() < 1e-15) break;
    }
    final p = a * (math.cos(x) - e), q = a * math.sqrt(1 - e * e) * math.sin(x);
    final w = _at(argumentOfPerihelion, t) * dd2r, n = _at(ascendingNode, t) * dd2r, i = _at(inclination, t) * dd2r;
    final u = p * math.cos(w) - q * math.sin(w), v = p * math.sin(w) + q * math.cos(w);
    final Vec3 r = [
      u * math.cos(n) - v * math.cos(i) * math.sin(n),
      u * math.sin(n) + v * math.cos(i) * math.cos(n),
      v * math.sin(i),
    ];
    final y = julianEpoch(equinox ?? jd), f = mxm(rx(ltpObliquity(y)), ltpb(y));
    return [for (var k = 0; k < 3; k++) f[0][k] * r[0] + f[1][k] * r[1] + f[2][k] * r[2]];
  }
}

const double _j1900 = 2415020;

FictitiousOrbit _uranian(String name, double m, double a, [double e = 0, double w = 0, double n = 0, double i = 0]) => FictitiousOrbit(
    name: name,
    epoch: _j1900,
    equinox: _j1900,
    meanAnomaly: [m],
    semiMajorAxis: a,
    eccentricity: e,
    argumentOfPerihelion: [w],
    ascendingNode: [n],
    inclination: [i]);

FictitiousOrbit _planet(String name, double epoch, double? equinox, double m, double a, double e, double w, [double n = 0, double i = 0]) =>
    FictitiousOrbit(
        name: name,
        epoch: epoch,
        equinox: equinox,
        meanAnomaly: [m],
        semiMajorAxis: a,
        eccentricity: e,
        argumentOfPerihelion: [w],
        ascendingNode: [n],
        inclination: [i]);

/// By body number, as in the Swiss Ephemeris (whose manual lists the
/// elements and their sources).
final Map<int, FictitiousOrbit> fictitiousOrbits = {
  // The Hamburg School's planets (Witte, Sieggrün), elements refined by James
  // Neely, Matrix Journal VII (1980).
  40: _uranian('Cupido', 163.7409, 40.99837, 0.00460, 171.4333, 129.8325, 1.0833),
  41: _uranian('Hades', 27.6496, 50.66744, 0.00245, 148.1796, 161.3339, 1.0500),
  42: _uranian('Zeus', 165.1232, 59.21436, 0.00120, 299.0440),
  43: _uranian('Kronos', 169.0193, 64.81690, 0.00305, 208.8801),
  44: _uranian('Apollon', 138.0533, 70.29949),
  45: _uranian('Admetos', 351.3350, 73.62765),
  46: _uranian('Vulkanus', 55.8983, 77.25568),
  47: _uranian('Poseidon', 165.5163, 83.66907),
  // M. E. Sevin's planet: Die Sterne 3/1952, p. 70; equinox 1945 by custom.
  48: _planet('Transpluto (Isis)', 2368547.66, 2431456.5, 0, 77.775, 0.3, 0.7),
  // C. Woeltge, after Z. Sitchin.
  49: _planet('Nibiru', 1856113.380954, 1856113.380954, 0, 234.8921, 0.981092, 103.966, -44.567, 158.708),
  // R. S. Harrington, Astronomical Journal 96(4), 1988.
  50: _planet("Harrington's planet X", 2374696.5, 2451545, 0, 101.2, 0.411, 208.5, 275.4, 32.4),
  // W. G. Hoyt, Planets X and Pluto (1980), p. 63.
  51: _planet('Neptune (Leverrier)', 2395662.5, 2395662.5, 34.05, 36.15, 0.10761, 284.75),
  52: _planet('Neptune (Adams)', 2395662.5, 2395662.5, 24.28, 37.25, 0.12062, 299.11),
  53: _planet('Pluto (Lowell)', 2425977.5, 2425977.5, 281, 43.0, 0.202, 204.9),
  54: _planet('Pluto (Pickering)', 2425977.5, 2425977.5, 48.95, 55.1, 0.31, 280.1, 100, 15),
  // L. H. Weston's intra-Mercurial planet.
  55: const FictitiousOrbit(
      name: 'Vulcan',
      epoch: _j1900,
      equinox: null,
      meanAnomaly: [252.8987988, 707550.7341],
      semiMajorAxis: 0.13744,
      eccentricity: 0.019,
      argumentOfPerihelion: [322.212069, 1670.056],
      ascendingNode: [47.787931, -1670.056],
      inclination: [7.5]),
  // A second moon on a circle of seven years.
  56: const FictitiousOrbit(
      name: 'White Moon (Selena)',
      epoch: 2451545,
      equinox: null,
      meanAnomaly: [242.2205555, 5143.5418158],
      semiMajorAxis: 0.05280098949,
      geocentric: true),
  57: _planet('Proserpina', _j1900, null, 170.73, 79.22563, 0, 0),
  // G. Waldemath's moon of 1898, as D. Koch and G. Dawson read his data.
  58: const FictitiousOrbit(
      name: "Waldemath's dark moon",
      epoch: 2414290.95827875,
      equinox: 2414290.95827875,
      meanAnomaly: [70.3407215, 109023.2634989],
      semiMajorAxis: 0.0068400705250028,
      eccentricity: 0.1587,
      argumentOfPerihelion: [8.14049594, 2393.47417444],
      ascendingNode: [136.24878256, -1131.71719709],
      inclination: [2.5],
      geocentric: true),
};
