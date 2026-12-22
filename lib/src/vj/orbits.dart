// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Two-body orbits: osculating elements from a state vector, the mean
/// elements of the planets, and the Moon's natural (interpolated) apsides.
library;

import 'dart:math' as math;

import 'erfa.dart';
import 'moon_series.dart';
import 'reduce.dart';

/// GM (km³/s²) of JPL's DE440 series: the Sun, and the planetary systems by
/// Swiss Ephemeris body number (14: Earth and Moon together).
const double gmSunKm = 132712440041.279419;
const Map<int, double> _gmSystemKm = {
  2: 22031.868551,
  3: 324858.592000,
  4: 42828.375816,
  5: 126712764.100000,
  6: 37940584.841800,
  7: 5794556.400000,
  8: 6836527.100580,
  9: 975.500000,
  14: 398600.435507 + 4902.800118,
};
const double _gmEarthKm = 398600.435507, _gmMoonKm = 4902.800118;

double _auDay(double gmKm) => gmKm * 86400 * 86400 / (auKm * auKm * auKm);

/// GM in AU³/day².
final double gmSun = _auDay(gmSunKm);
final double gmEarthMoon = _auDay(_gmEarthKm + _gmMoonKm);

/// GM of a planet's system in AU³/day²; zero for small bodies.
double gmSystem(int body) => _auDay(_gmSystemKm[body] ?? 0);

/// An osculating (or mean) Kepler orbit in some ecliptic frame. Angles in
/// radians, lengths in AU.
final class KeplerOrbit {
  const KeplerOrbit({required this.a, required this.e, required this.i, required this.node, required this.argPeri,
      this.trueAnomaly = 0});

  /// From a position (AU) and velocity (AU/day) about a mass [gm].
  factory KeplerOrbit.fromState(Vec3 r, Vec3 v, double gm) {
    final h = cross(r, v), rr = mod(r), hh = mod(h);
    final vxh = cross(v, h);
    final ev = [for (var k = 0; k < 3; k++) vxh[k] / gm - r[k] / rr];
    final node = math.atan2(h[0], -h[1]);
    final n = [math.cos(node), math.sin(node), 0.0];
    final w = unit(h), m = cross(w, n);
    final argPeri = math.atan2(dot(ev, m), dot(ev, n));
    return KeplerOrbit(
      a: 1 / (2 / rr - dot(v, v) / gm),
      e: mod(ev),
      i: math.atan2(math.sqrt(h[0] * h[0] + h[1] * h[1]), h[2]),
      node: node,
      argPeri: argPeri,
      trueAnomaly: math.atan2(hh * dot(r, v), hh * hh - gm * rr),
    );
  }

  /// Semi-major axis (negative for a hyperbola) and eccentricity.
  final double a, e;

  /// Inclination, longitude of the ascending node, argument of periapsis.
  final double i, node, argPeri;

  /// True anomaly at the moment of the state.
  final double trueAnomaly;

  double radiusAt(double nu) => a * (1 - e * e) / (1 + e * math.cos(nu));

  /// The point at distance [r] in the direction of true anomaly [nu].
  Vec3 point(double nu, [double? r]) {
    final d = r ?? radiusAt(nu), u = nu + argPeri;
    final cu = math.cos(u), su = math.sin(u), cn = math.cos(node), sn = math.sin(node), ci = math.cos(i);
    return [d * (cn * cu - sn * su * ci), d * (sn * cu + cn * su * ci), d * su * math.sin(i)];
  }

  Vec3 get ascendingNode => point(-argPeri);
  Vec3 get descendingNode => point(math.pi - argPeri);
  Vec3 get periapsis => point(0, a * (1 - e));
  Vec3 get apoapsis => point(math.pi, a * (1 + e));

  /// The empty focus of the ellipse.
  Vec3 get secondFocus => point(math.pi, 2 * a * e);
}

/// Mean elements referred to the mean ecliptic and equinox of date
/// (VSOP87 with the IAU 1976 precession; Simon et al. 1994, as given by
/// Meeus 1998, table 31.A): a, e, i, node, longitude of perihelion;
/// polynomials in Julian centuries of TT from J2000.0.
const Map<int, List<List<double>>> _meanElements = {
  2: [
    [0.387098310],
    [0.20563175, 0.000020407, -0.0000000283, -0.00000000018],
    [7.004986, 0.0018215, -0.00001810, 0.000000056],
    [48.330893, 1.1861883, 0.00017542, 0.000000215],
    [77.456119, 1.5564776, 0.00029544, 0.000000009],
  ],
  3: [
    [0.723329820],
    [0.00677192, -0.000047765, 0.0000000981, 0.00000000046],
    [3.394662, 0.0010037, -0.00000088, -0.000000007],
    [76.679920, 0.9011206, 0.00040618, -0.000000093],
    [131.563703, 1.4022288, -0.00107618, -0.000005678],
  ],
  14: [
    [1.000001018],
    [0.01670863, -0.000042037, -0.0000001267, 0.00000000014],
    [0],
    [0],
    [102.937348, 1.7195366, 0.00045688, -0.000000018],
  ],
  4: [
    [1.523679342],
    [0.09340065, 0.000090484, -0.0000000806, -0.00000000025],
    [1.849726, -0.0006011, 0.00001276, -0.000000007],
    [49.558093, 0.7720959, 0.00001557, 0.000002267],
    [336.060234, 1.8410449, 0.00013477, 0.000000536],
  ],
  5: [
    [5.202603209, 0.0000001913],
    [0.04849793, 0.000163225, -0.0000004714, -0.00000000201],
    [1.303267, -0.0054965, 0.00000466, -0.000000002],
    [100.464407, 1.0209774, 0.00040315, 0.000000404],
    [14.331207, 1.6126352, 0.00103042, -0.000004464],
  ],
  6: [
    [9.554909192, -0.0000021390, 0.000000004],
    [0.05554814, -0.000346641, -0.0000006436, 0.00000000340],
    [2.488879, -0.0037362, -0.00001519, 0.000000087],
    [113.665503, 0.8770880, -0.00012176, -0.000002249],
    [93.057237, 1.9637613, 0.00083753, 0.000004928],
  ],
  7: [
    [19.218446062, -0.0000000372, 0.00000000098],
    [0.04638122, -0.000027293, 0.0000000789, 0.00000000024],
    [0.773197, 0.0007744, 0.00003749, -0.000000092],
    [74.005957, 0.5211278, 0.00133947, 0.000018484],
    [173.005291, 1.4863790, 0.00021406, 0.000000434],
  ],
  8: [
    [30.110386869, -0.0000001663, 0.00000000069],
    [0.00945575, 0.000006033, 0, -0.00000000005],
    [1.769953, -0.0093082, -0.00000708, 0.000000027],
    [131.784057, 1.1022039, 0.00025952, -0.000000637],
    [48.120276, 1.4262957, 0.00038434, 0.000000020],
  ],
};

/// The mean orbit of a planet (Mercury to Neptune, 14: Earth) on the mean
/// ecliptic of date, or null for a body without mean elements.
KeplerOrbit? meanOrbit(int body, double jdTt) {
  final m = _meanElements[body];
  if (m == null) return null;
  final t = centuries(jdTt);
  double p(List<double> c) {
    var s = 0.0;
    for (final x in c.reversed) {
      s = s * t + x;
    }
    return s;
  }

  final node = p(m[3]) * dd2r;
  return KeplerOrbit(a: p(m[0]), e: p(m[1]), i: p(m[2]) * dd2r, node: node, argPeri: p(m[4]) * dd2r - node);
}

// ------------------------------------------------ the Moon's natural apsides

/// The mean arguments of the lunar theory (degrees; ELP2000-82, as given by
/// Meeus 1998): mean longitude L′, elongation D, the Sun's anomaly M, the
/// Moon's anomaly M′, argument of latitude F; and the factor E that scales
/// terms in M with the Earth's changing eccentricity.
typedef LunarArguments = ({double lp, double d, double m, double mp, double f, double e});

/// At [jdTt], with the Moon moved on by [shift] degrees while the Sun, the
/// perigee and the node stay.
LunarArguments lunarArguments(double jdTt, [double shift = 0]) {
  final t = centuries(jdTt), t2 = t * t, t3 = t2 * t, t4 = t3 * t;
  return (
    lp: 218.3164477 + 481267.88123421 * t - 0.0015786 * t2 + t3 / 538841 - t4 / 65194000 + shift,
    d: 297.8501921 + 445267.1114034 * t - 0.0018819 * t2 + t3 / 545868 - t4 / 113065000 + shift,
    m: 357.5291092 + 35999.0502909 * t - 0.0001536 * t2 + t3 / 24490000,
    mp: 134.9633964 + 477198.8675055 * t + 0.0087414 * t2 + t3 / 69699 - t4 / 14712000 + shift,
    f: 93.2720950 + 483202.0175233 * t - 0.0036539 * t2 - t3 / 3526000 + t4 / 863310000 + shift,
    e: 1 - 0.002516 * t - 0.0000074 * t2,
  );
}

double _series(List<List<int>> terms, LunarArguments a, double Function(double) fn) {
  var s = 0.0;
  for (final c in terms) {
    final x = c[4] * fn((c[0] * a.d + c[1] * a.m + c[2] * a.mp + c[3] * a.f) * dd2r);
    s += switch (c[1].abs()) { 0 => x, 1 => x * a.e, 2 => x * a.e * a.e, _ => x * a.e * a.e * a.e };
  }
  return s;
}

/// The Moon's distance (km) from the series, moved on by [shift] degrees.
double _seriesDistance(double jdTt, double shift) =>
    moonDistance0 + _series(moonDistanceTerms, lunarArguments(jdTt, shift), math.cos) / 1000;

/// The Moon's natural apogee (or perigee): the Moon is moved round its orbit,
/// with the Sun, its perigee and its node held where they are at [jdTt], to
/// the place where its distance would be at a standstill in time. That is the
/// Moon's own place each time it passes its apogee (perigee), and a smooth
/// curve between those passages.
({double lon, double lat, double dist}) naturalApsis(double jdTt, {required bool apogee}) {
  final centre = (apogee ? 180.0 : 0.0) - lunarArguments(jdTt).mp;
  // Rate of change of the distance in time, with the Moon moved on by x.
  const h = 0.02;
  double rate(double x) => _seriesDistance(jdTt + h, centre + x) - _seriesDistance(jdTt - h, centre + x);
  // It falls through zero at an apogee and rises through zero at a perigee.
  final sign = apogee ? -1.0 : 1.0;
  var lo = -45.0, hi = 45.0;
  for (var x = -45.0; x < 45; x += 5) {
    if (sign * rate(x) <= 0 && sign * rate(x + 5) > 0) {
      lo = x;
      hi = x + 5;
      if (x >= -5) break;
    }
  }
  for (var k = 0; k < 40; k++) {
    final m = (lo + hi) / 2;
    sign * rate(m) <= 0 ? lo = m : hi = m;
  }
  final at = centre + (lo + hi) / 2, a = lunarArguments(jdTt, at);
  return (
    lon: a.lp + _series(moonLongitudeTerms, a, math.sin) / 1e6,
    lat: _series(moonLatitudeTerms, a, math.sin) / 1e6,
    dist: _seriesDistance(jdTt, at),
  );
}
