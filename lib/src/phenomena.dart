// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// How a body looks: phase, elongation, disc and magnitude (`swe_pheno`).
///
/// Magnitudes: Mallama & Hilton 2018 (the Astronomical Almanac's formulas)
/// for the planets, Allen (Astrophysical Quantities) for the Moon, the IAU's
/// H, G system (Bowell et al. 1989) for small bodies.
library;

import 'dart:math' as math;

import 'ephemeris.dart';

const double _d2r = math.pi / 180;
const double _au = 149597870.7;

/// Mean radii in km (IAU WGCCRE 2015; the Sun's conventional 696,000).
const Map<int, double> _radii = {
  0: 696000, 1: 1737.4, 2: 2439.4, 3: 6051.8, 4: 3389.5, 5: 69911, 6: 58232, 7: 25362, 8: 24622, 9: 1188.3,
  14: 6371.0084, 15: 83, 16: 95, 17: 469.7, 18: 256, 19: 123, 20: 261.4,
  9401: 11.1, 9402: 6.2, 9501: 1821.5, 9502: 1560.8, 9503: 2631.2, 9504: 2410.3, 9601: 198.2, 9602: 252.1,
  9603: 531, 9604: 561.4, 9605: 763.5, 9606: 2575, 9607: 135, 9608: 734.3, 9609: 106.5, 9701: 578.9, 9702: 584.7,
  9703: 788.9, 9704: 761.4, 9705: 235.8, 9801: 1352.6, 9901: 606, //
};

/// The planet whose own centre [body] is (9599 → 5, Jupiter), or [body].
int _planet(int body) => body >= 9499 && body <= 9999 && body % 100 == 99 ? (body - 9000) ~/ 100 : body;

/// The mean radius of a body in km; 0 when it is unknown or has none.
double bodyRadiusKm(int body) => _radii[_planet(body)] ?? 0;

/// Absolute magnitude H and slope G of small bodies (JPL Small-Body
/// Database).
const Map<int, (double, double)> _hg = {
  15: (5.55, 0.15), 16: (7.21, 0.15), 17: (3.34, 0.12), 18: (4.12, 0.11), 19: (5.12, 0.32), 20: (3.25, 0.32), //
};

/// What [PhenomenaOf.phenomena] gives.
final class Phenomena {
  const Phenomena(
      {required this.phaseAngle, required this.phase, required this.elongation, required this.diameter, required this.magnitude});

  /// Angle Sun–body–observer (degrees).
  final double phaseAngle;

  /// Lit fraction of the disc, 0–1.
  final double phase;

  /// Angle between the body and the Sun in the sky (degrees).
  final double elongation;

  /// Apparent diameter of the disc (degrees).
  final double diameter;

  /// Apparent visual magnitude; null where none is known.
  final double? magnitude;
}

/// Angle between two directions, precise at any size (degrees).
double _angle(List<double> a, List<double> b) {
  final c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  return math.atan2(math.sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / _d2r;
}

/// Unit vector of an ICRF pole.
List<double> _pole(double ra, double dec) => [
      math.cos(dec * _d2r) * math.cos(ra * _d2r),
      math.cos(dec * _d2r) * math.sin(ra * _d2r),
      math.sin(dec * _d2r),
    ];

extension PhenomenaOf on Ephemeris {
  /// `swe_pheno` at TT [jdEt]. [flags]: `truePos` for the geometric places,
  /// `topoctr` for the observer of `setTopo`. For the Sun the phase is 1 and
  /// the angles are 0. [h] and [g] give a small body's magnitude parameters
  /// where this package has none.
  Phenomena phenomena(double jdEt, int body, int flags, {double? h, double? g}) {
    if (body == SeBody.earth || body >= 10 && body <= 13 || body == 21 || body == 22 || body < 0) {
      throw EphemerisException('body $body has no disc');
    }
    final f = (flags & (SeFlag.truePos | SeFlag.topoctr)) | SeFlag.xyz | SeFlag.equatorial | SeFlag.j2000;
    List<double> v(int b, [int extra = 0]) => calc(jdEt, b, f | extra).values.sublist(0, 3);
    double len(List<double> a) => math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    final p = v(body), d = len(p);
    final diameter = 2 * math.asin(bodyRadiusKm(body) / (d * _au)) / _d2r;
    if (body == SeBody.sun) {
      return Phenomena(phaseAngle: 0, phase: 1, elongation: 0, diameter: diameter, magnitude: -26.86 + 5 * _log10(d));
    }
    // The body from the Sun when the light left it, and from the observer
    // without aberration (which turns the whole sky, not the triangle).
    final sun = v(0);
    final elongation = _angle(p, sun);
    const plain = SeFlag.noAberr | SeFlag.noGDefl;
    final seen = v(body, plain);
    final tau = flags & SeFlag.truePos != 0 ? 0.0 : d / 173.1446326846693;
    final helio =
        calc(jdEt - tau, body, SeFlag.truePos | SeFlag.helctr | SeFlag.xyz | SeFlag.equatorial | SeFlag.j2000).values.sublist(0, 3);
    final r = len(helio);
    final a = _angle(helio, seen);
    return Phenomena(
      phaseAngle: a,
      phase: (1 + math.cos(a * _d2r)) / 2,
      elongation: elongation,
      diameter: diameter,
      magnitude: _magnitude(_planet(body), jdEt, a, r, d, helio, seen, h, g),
    );
  }

  /// The visual magnitude of a catalogue star (`swe_fixstar2_mag`).
  double starMagnitude(String star) => findStar(star).magnitude;
}

double _log10(double x) => math.log(x) / math.ln10;

/// Magnitude at phase angle [a], [r] from the Sun and [d] from the observer.
double? _magnitude(int body, double jd, double a, double r, double d, List<double> helio, List<double> geo, double? h, double? g) {
  final dist = 5 * _log10(r * d);
  final a2 = a * a, a3 = a2 * a, a4 = a3 * a;
  // Latitude (degrees) of the Sun or the observer as seen from the body.
  double latitude(List<double> pole, List<double> from) {
    final l = math.sqrt(from[0] * from[0] + from[1] * from[1] + from[2] * from[2]);
    return -math.asin(((pole[0] * from[0] + pole[1] * from[1] + pole[2] * from[2]) / l).clamp(-1.0, 1.0)) / _d2r;
  }

  switch (body) {
    case 1:
      // −12.73 when full at the mean distance (384,400 km, 1 AU).
      // Allen's curve ends where the crescent gets thin; from 147.14° the
      // light falls with the cube of the crescent's angle (after Samaha,
      // Asaad & Mikhail 1969).
      const thin = 147.1385;
      double allen(double x) => 0.026 * x + 4e-9 * x * x * x * x;
      final curve = a <= thin ? allen(a) : allen(thin) - 7.5 * _log10(math.max(180 - a, 0.01) / (180 - thin));
      return dist - 12.73 - 5 * _log10(384400 / _au) + curve;
    case 2:
      return dist - 0.613 + 6.3280e-2 * a - 1.6336e-3 * a2 + 3.3644e-5 * a3 - 3.4265e-7 * a4 + 1.6893e-9 * a4 * a - 3.0334e-12 * a4 * a2;
    case 3:
      return a <= 163.7
          ? dist - 4.384 - 1.044e-3 * a + 3.687e-4 * a2 - 2.814e-6 * a3 + 8.938e-9 * a4
          : dist + 236.05828 - 2.81914 * a + 8.39034e-3 * a2;
    case 4:
      return a <= 50 ? dist - 1.601 + 0.02267 * a - 0.0001302 * a2 : dist - 0.367 - 0.02573 * a + 0.0003445 * a2;
    case 5:
      if (a <= 12) return dist - 9.395 - 3.7e-4 * a + 6.16e-4 * a2;
      final x = a / 180;
      return dist - 9.428 -
          2.5 * _log10(1 - 1.507 * x - 0.363 * x * x - 0.062 * x * x * x + 2.809 * x * x * x * x - 1.876 * x * x * x * x * x);
    case 6:
      // Globe and rings: the rings' tilt is the geometric mean of the Sun's
      // and the observer's latitudes, 0 when they stand on opposite sides.
      final pole = _pole(40.589, 83.537);
      final bs = latitude(pole, helio), bo = latitude(pole, geo);
      final s = math.sin(bs * bo > 0 ? math.sqrt(bs * bo) * _d2r : 0);
      return dist - 8.914 - 1.825 * s + 0.026 * a - 0.378 * s * math.exp(-2.25 * a);
    case 7:
      // The mean planetographic latitude of the Sun and the observer.
      final pole = _pole(257.311, -15.175);
      double graphic(double b) => math.atan(math.tan(b * _d2r) / ((1 - 0.0022927) * (1 - 0.0022927))).abs() / _d2r;
      final phi = (graphic(latitude(pole, helio)) + graphic(latitude(pole, geo))) / 2;
      return dist - 7.110 - 8.4e-4 * phi + 6.587e-3 * a + 1.045e-4 * a2;
    case 8:
      final year = 2000 + (jd - 2451545) / 365.25;
      final v0 = year < 1980 ? -6.89 : (year > 2000 ? -7.00 : -6.89 - 0.0055 * (year - 1980));
      return dist + v0 + (a > 1.9 ? 7.944e-3 * a + 9.617e-5 * a2 : 0);
    case 9:
      return dist - 1.0;
  }
  final (h0, g0) = h == null ? (_hg[body] ?? (double.nan, 0.15)) : (h, g ?? 0.15);
  if (h0.isNaN) return null;
  final t = math.tan(a * _d2r / 2);
  final phi1 = math.exp(-3.33 * math.pow(t, 0.63)), phi2 = math.exp(-1.87 * math.pow(t, 1.22));
  return dist + h0 - 2.5 * _log10((1 - g0) * phi1 + g0 * phi2);
}
