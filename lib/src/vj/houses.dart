// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// House cusps from first principles: ARMC (apparent sidereal time + east
/// longitude), the true obliquity and the observer's latitude. Each system's
/// cusps are intersections of the ecliptic with that system's house
/// circles, or (Placidus, Koch, Alcabitius) time/semi-arc divisions.
library;

import 'dart:math' as math;

const double _d2r = math.pi / 180;

double _n360(double x) {
  final r = x % 360;
  return r < 0 ? r + 360 : r;
}

/// Ecliptic longitude where the circle with pole latitude [pole] meets the
/// ecliptic at right ascension [ra] (the generalised ascendant formula).
double _ascendantLike(double ra, double pole, double eps) {
  final r = ra * _d2r, e = eps * _d2r, p = pole * _d2r;
  return _n360(math.atan2(math.sin(r), math.cos(r) * math.cos(e) - math.tan(p) * math.sin(e)) / _d2r);
}

/// Ecliptic longitude on the hour circle of right ascension [ra].
double _onHourCircle(double ra, double eps) {
  final r = ra * _d2r;
  return _n360(math.atan2(math.sin(r), math.cos(r) * math.cos(eps * _d2r)) / _d2r);
}

double _declination(double lon, double eps) =>
    math.asin(math.sin(lon * _d2r) * math.sin(eps * _d2r)) / _d2r;

double _rightAscension(double lon, double eps) {
  final l = lon * _d2r;
  return _n360(math.atan2(math.sin(l) * math.cos(eps * _d2r), math.cos(l)) / _d2r);
}

/// Diurnal semi-arc (degrees) of a point of declination [dec] at latitude
/// [lat]; null when it never sets or never rises.
double? _dsa(double dec, double lat) {
  final x = math.tan(dec * _d2r) * math.tan(lat * _d2r);
  if (x.abs() > 1) return null;
  return 90 + math.asin(x) / _d2r;
}

/// Whether [asc] falls behind [mc] (only inside the polar circles).
bool _behind(double asc, double mc) => _n360(asc - mc) > 180;

/// Cusps 1..12 (index 0 unused) and (asc, mc, armc, vertex, equatorial
/// ascendant).
///
/// [sunDec] is the Sun's declination, needed by the Sunshine systems (I, i).
/// Gauquelin sectors (G) give 36 cusps, counted clockwise.
({List<double> cusps, List<double> ascmc}) computeHouses(double armc, double lat, double eps, String hsys,
    {double? sunDec}) {
  if (hsys == 'G') return _gauquelin(armc, lat, eps);
  var mc = _onHourCircle(armc, eps);
  var asc = _ascendantLike(armc + 90, lat, eps);
  final polar = lat.abs() >= 90 - eps;
  // Inside the polar circles the rising point can fall behind the MC. As in
  // Swiss Ephemeris the Ascendant is then the opposite point, so that it
  // always follows the MC; the systems of house circles keep the rising
  // order and turn as a whole instead, MC included.
  final flipped = _behind(asc, mc);
  if (flipped) asc = _n360(asc + 180);
  final cusps = List<double>.filled(13, 0);
  cusps[1] = asc;
  cusps[10] = mc;

  void opposite() {
    cusps[4] = _n360(cusps[10] + 180);
    cusps[5] = _n360(cusps[11] + 180);
    cusps[6] = _n360(cusps[12] + 180);
    cusps[7] = _n360(cusps[1] + 180);
    cusps[8] = _n360(cusps[2] + 180);
    cusps[9] = _n360(cusps[3] + 180);
  }

  void porphyry() {
    final q1 = _n360(asc - mc); // MC → Asc
    cusps[11] = _n360(mc + q1 / 3);
    cusps[12] = _n360(mc + 2 * q1 / 3);
    final q2 = 180 - q1; // Asc → IC
    cusps[2] = _n360(asc + q2 / 3);
    cusps[3] = _n360(asc + 2 * q2 / 3);
  }

  /// Twelve 30° houses, house 1 starting at [first].
  void equalFrom(double first) {
    for (var k = 1; k <= 12; k++) {
      cusps[k] = _n360(first + 30 * (k - 1));
    }
  }

  // Some systems place all twelve cusps themselves.
  var complete = false;

  switch (hsys) {
    case 'O':
      porphyry();
    case 'F': // Carter: equal steps in right ascension from the Ascendant's.
      final ra = _rightAscension(asc, eps);
      for (var k = 1; k <= 12; k++) {
        cusps[k] = k == 1 ? asc : _onHourCircle(ra + 30 * (k - 1), eps);
      }
      complete = true;
    case 'M': // Morinus: equal steps on the equator, carried along circles of longitude.
      for (var k = 1; k <= 12; k++) {
        final r = (armc + 60 + 30 * k) * _d2r;
        cusps[k] = _n360(math.atan2(math.sin(r) * math.cos(eps * _d2r), math.cos(r)) / _d2r);
      }
      complete = true;
    case 'H': // Horizontal: the horizon divided, vertical circles.
      final h = _Sky(armc, lat, eps);
      for (final (k, a) in [(11, 30.0), (12, 60.0), (1, 90.0), (2, 120.0), (3, 150.0), (10, 0.0)]) {
        final v = [
          // From the south, or in the southern hemisphere from the north.
          for (var i = 0; i < 3; i++) (lat < 0 ? 1 : -1) * math.cos(a * _d2r) * h.north[i] + math.sin(a * _d2r) * h.east[i],
        ];
        cusps[k] = h.meet(h.zenith, v);
      }
    case 'L': // Pullen SD: a sine wave added to the houses of a quadrant.
      final q1 = _n360(asc - mc), q2 = 180 - q1;
      double side(double q) => q < 30 ? q / 2 : 30 + (q - 90) / 4;
      cusps[11] = _n360(mc + side(q1));
      cusps[12] = _n360(asc - side(q1));
      cusps[2] = _n360(asc + side(q2));
      cusps[3] = _n360(mc + 180 - side(q2));
    case 'Q': // Pullen SR: the houses in the ratios r, 1, r and r³, r⁴, r³.
      final q1 = _n360(asc - mc), q = math.min(q1, 180 - q1);
      var lo = 1.0, hi = 2.0;
      double g(double r) => q * (2 * r * r * r + r * r * r * r) - (180 - q) * (2 * r + 1);
      while (g(hi) < 0 && hi < 1e6) {
        hi *= 2;
      }
      for (var i = 0; i < 100; i++) {
        final m = (lo + hi) / 2;
        g(m) < 0 ? lo = m : hi = m;
      }
      final x = q / (2 * lo + 1), small = lo * x, large = lo * lo * lo * x;
      final (a, b) = q1 <= 90 ? (small, large) : (large, small);
      cusps[11] = _n360(mc + a);
      cusps[12] = _n360(asc - a);
      cusps[2] = _n360(asc + b);
      cusps[3] = _n360(mc + 180 - b);
    case 'U': // Krusinski: the circle Ascendant–zenith divided, hour circles.
      final h = _Sky(armc, lat, eps), a = h.ecliptic(asc);
      for (final (k, t) in [(11, 60.0), (12, 30.0), (2, -30.0), (3, -60.0)]) {
        final p = [for (var i = 0; i < 3; i++) math.cos(t * _d2r) * a[i] + math.sin(t * _d2r) * h.zenith[i]];
        cusps[k] = _onHourCircle(math.atan2(p[1], p[0]) / _d2r, eps);
      }
    case 'J': // Savard A: prime-vertical points whose declinations trisect the latitude.
      final h = _Sky(armc, lat, eps), f = lat * _d2r;
      for (final (k, n, up) in [(11, 2, 1), (12, 1, 1), (2, 1, -1), (3, 2, -1)]) {
        final x = lat.abs() < 1e-9 ? n / 3 : math.sin(f * n / 3) / math.sin(f);
        final v = [for (var i = 0; i < 3; i++) up * x * h.zenith[i] + math.sqrt(1 - x * x) * h.east[i]];
        cusps[k] = h.meet(h.north, v);
      }
    case 'Y' || 'I' || 'i': // APC: the Ascendant's parallel; Sunshine: the Sun's.
      if (hsys != 'Y' && sunDec == null) throw ArgumentError('the Sunshine houses need the Sun\'s declination');
      final dec = hsys == 'Y' ? _declination(asc, eps) : sunDec!;
      final h = _Sky(armc, lat, eps);
      final d = _dsa(dec, lat) ?? (dec * lat > 0 ? 180.0 : 0.0);
      for (var k = 1; k <= 12; k++) {
        if (k == 1 || k == 4 || k == 7 || k == 10) continue;
        // Steps of a third of the semi-arc from the MC eastwards.
        final n = (k + 2) % 12; // 10 → 0, 11 → 1, …
        final md = switch (n) {
          1 || 2 => d * n / 3,
          4 || 5 => d + (180 - d) * (n - 3) / 3,
          7 || 8 => 180 + (180 - d) * (n - 6) / 3,
          _ => 360 - d * (12 - n) / 3,
        };
        cusps[k] = h.meet(h.north, h.equatorial(armc + md, dec));
      }
      cusps[4] = _n360(mc + 180);
      cusps[7] = _n360(asc + 180);
      // Without a day (or a night) its cusps fall together on the meridian.
      if (d == 0 || d == 180) {
        for (final k in d == 0 ? const [8, 9, 11, 12] : const [2, 3, 5, 6]) {
          cusps[k] = _n360(mc + (d == 0 ? 0 : 180) + (flipped ? 180 : 0));
        }
      }
      complete = true;
    case 'E' || 'A': // Equal from the Ascendant.
      equalFrom(asc);
    case 'D': // Equal from the MC (house 10 starts at the MC).
      equalFrom(mc + 90);
    case 'V': // Vehlow: equal, the Ascendant in the middle of house 1.
      equalFrom(asc - 15);
    case 'W': // Whole sign: house 1 is the Ascendant's sign.
      equalFrom((asc / 30).floorToDouble() * 30);
    case 'N': // Whole sign with Aries as house 1.
      equalFrom(0);
    case 'S': // Sripati: each cusp midway between two Porphyry cusps.
      porphyry();
      opposite();
      final p = List.of(cusps);
      for (var k = 1; k <= 12; k++) {
        final prev = p[k == 1 ? 12 : k - 1];
        cusps[k] = _n360(prev + _n360(p[k] - prev) / 2);
      }
    case 'R': // Regiomontanus: equator divided from the east point.
      for (final (k, h) in [(11, 30.0), (12, 60.0), (2, 120.0), (3, 150.0)]) {
        final pole = math.atan(math.tan(lat * _d2r) * math.sin(h * _d2r)) / _d2r;
        cusps[k] = _ascendantLike(armc + h, pole, eps);
      }
    case 'C': // Campanus: prime vertical divided from the zenith.
      for (final (k, h) in [(11, 30.0), (12, 60.0), (2, 120.0), (3, 150.0)]) {
        cusps[k] = _campanus(armc, lat, eps, h);
      }
    case 'T': // Polich-Page (topocentric).
      for (final (k, h, f) in [(11, 30.0, 1 / 3), (12, 60.0, 2 / 3), (2, 120.0, 2 / 3), (3, 150.0, 1 / 3)]) {
        final pole = math.atan(math.tan(lat * _d2r) * f) / _d2r;
        cusps[k] = _ascendantLike(armc + h, pole, eps);
      }
    case 'X': // Axial rotation (meridian houses): equal RA steps from the MC.
      for (final (k, h) in [(11, 30.0), (12, 60.0), (1, 90.0), (2, 120.0), (3, 150.0)]) {
        cusps[k] = _onHourCircle(armc + h, eps);
      }
    case 'B': // Alcabitius: the Ascendant's semi-arcs divided in RA.
      final dsa = _dsa(_declination(asc, eps), lat);
      if (dsa == null) {
        porphyry();
        break;
      }
      final nsa = 180 - dsa;
      cusps[11] = _onHourCircle(armc + dsa / 3, eps);
      cusps[12] = _onHourCircle(armc + 2 * dsa / 3, eps);
      cusps[2] = _onHourCircle(armc + dsa + nsa / 3, eps);
      cusps[3] = _onHourCircle(armc + dsa + 2 * nsa / 3, eps);
    case 'P' || 'K' when polar: // Undefined there.
      porphyry();
    case 'P': // Placidus: each cusp's own semi-arc trisected in time.
      var ok = true;
      double solve(double frac, bool above) {
        var lon = _onHourCircle(armc + (above ? frac * 90 : 180 - frac * 90), eps);
        for (var i = 0; i < 100; i++) {
          final d = _dsa(_declination(lon, eps), lat);
          if (d == null) {
            ok = false;
            return lon;
          }
          final ra = above ? armc + frac * d : armc + 180 - frac * (180 - d);
          final next = _onHourCircle(ra, eps);
          final diff = (next - lon + 540) % 360 - 180;
          lon = next;
          if (diff.abs() < 1e-11) break;
        }
        return lon;
      }
      cusps[11] = solve(1 / 3, true);
      cusps[12] = solve(2 / 3, true);
      cusps[2] = solve(2 / 3, false);
      cusps[3] = solve(1 / 3, false);
      if (!ok) porphyry();
    case 'K': // Koch: the MC's semi-arc trisected; cusps are ascendants.
      final d = _dsa(_declination(mc, eps), lat);
      if (d == null) {
        porphyry();
        break;
      }
      final ad = d - 90; // ascensional difference of the MC degree
      for (final (k, steps) in [(11, 1), (12, 2), (2, 4), (3, 5)]) {
        // Oblique ascension OA(MC) + steps × semi-arc/3; the cusp is the
        // ecliptic point rising at that oblique ascension.
        cusps[k] = _ascendantLike(armc - ad + steps * d / 3, lat, eps);
      }
    default:
      throw ArgumentError.value(hsys, 'hsys');
  }
  if (flipped) {
    // Constructions on the sky already give the right end of their
    // intermediate cusps; the others turn with the MC.
    final turn = switch (hsys) {
      'R' || 'T' => const [10, 11, 12, 2, 3],
      'C' || 'J' => const [10],
      'Y' || 'I' => const [4, 10],
      'i' => const [2, 3, 5, 6, 8, 9, 11, 12],
      _ => const <int>[],
    };
    for (final k in turn) {
      cusps[k] = _n360(cusps[k] + 180);
    }
    if (turn.contains(10)) mc = _n360(mc + 180);
  }
  if (!complete) opposite();
  return (cusps: cusps, ascmc: _angles(asc, mc, armc, lat, eps));
}

/// Ascendant, MC, ARMC, vertex, equatorial ascendant, co-ascendant (Koch),
/// co-ascendant (Munkasey), polar ascendant (Munkasey).
List<double> _angles(double asc, double mc, double armc, double lat, double eps) {
  final co = lat < 0 ? -90 - lat : 90 - lat;
  final polar = _ascendantLike(armc - 90, lat, eps);
  // The vertex is the western one of the prime vertical's two crossings.
  var vertex = _ascendantLike(armc - 90, co, eps);
  final h = _Sky(armc, lat, eps);
  if (_Sky._dot(h.ecliptic(vertex), h.east) > 0) vertex = _n360(vertex + 180);
  return [
    asc,
    mc,
    armc,
    vertex,
    _onHourCircle(armc + 90, eps),
    _n360(polar + 180),
    _ascendantLike(armc + 90, co, eps),
    polar,
    0,
    0,
  ];
}

/// Directions of the observer's sky in the equator-of-date frame.
final class _Sky {
  _Sky(double armc, double lat, double eps)
      : _e = eps * _d2r,
        zenith = [
          math.cos(lat * _d2r) * math.cos(armc * _d2r),
          math.cos(lat * _d2r) * math.sin(armc * _d2r),
          math.sin(lat * _d2r),
        ],
        east = [-math.sin(armc * _d2r), math.cos(armc * _d2r), 0.0],
        north = [
          -math.sin(lat * _d2r) * math.cos(armc * _d2r),
          -math.sin(lat * _d2r) * math.sin(armc * _d2r),
          math.cos(lat * _d2r),
        ];

  final double _e;
  final List<double> zenith, east, north;

  static List<double> _cross(List<double> a, List<double> b) =>
      [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  static double _dot(List<double> a, List<double> b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

  List<double> equatorial(double ra, double dec) => [
        math.cos(dec * _d2r) * math.cos(ra * _d2r),
        math.cos(dec * _d2r) * math.sin(ra * _d2r),
        math.sin(dec * _d2r),
      ];

  List<double> ecliptic(double lon) =>
      [math.cos(lon * _d2r), math.sin(lon * _d2r) * math.cos(_e), math.sin(lon * _d2r) * math.sin(_e)];

  /// Where the half circle from [axis] through [v] to the opposite of [axis]
  /// meets the ecliptic.
  double meet(List<double> axis, List<double> v) {
    var p = _cross([0.0, -math.sin(_e), math.cos(_e)], _cross(axis, v));
    final along = _dot(axis, v);
    final side = [for (var i = 0; i < 3; i++) v[i] - along * axis[i]];
    if (_dot(p, side) < 0) p = [-p[0], -p[1], -p[2]];
    return _n360(math.atan2(p[1] * math.cos(_e) + p[2] * math.sin(_e), p[0]) / _d2r);
  }
}

/// The 36 Gauquelin sectors: Placidus' semi-arcs in ninths, clockwise from
/// the Ascendant (10: MC, 19: Descendant, 28: IC). Inside the polar circles
/// each quadrant is divided evenly on the ecliptic instead.
({List<double> cusps, List<double> ascmc}) _gauquelin(double armc, double lat, double eps) {
  final base = computeHouses(armc, lat, eps, 'O');
  final asc = base.ascmc[0], mc = base.ascmc[1];
  final c = List<double>.filled(37, 0);
  final polar = lat.abs() >= 90 - eps;
  double solve(int n, bool above) {
    // n ninths of the semi-arc from the meridian, on the eastern side.
    var lon = _onHourCircle(armc + (above ? n * 10 : 180 - n * 10), eps);
    for (var i = 0; i < 200; i++) {
      final d = _dsa(_declination(lon, eps), lat)!;
      final next = _onHourCircle(above ? armc + n / 9 * d : armc + 180 - n / 9 * (180 - d), eps);
      final diff = (next - lon + 540) % 360 - 180;
      lon = next;
      if (diff.abs() < 1e-11) break;
    }
    return lon;
  }

  final q1 = _n360(asc - mc), q2 = 180 - q1;
  for (var n = 0; n <= 9; n++) {
    // Above, from the Ascendant (sector 1) to the MC (10).
    c[1 + n] = n == 0 ? asc : (n == 9 ? mc : (polar ? _n360(asc - q1 * n / 9) : solve(9 - n, true)));
    // Below, from the IC (28) to the Ascendant (37 = 1).
    if (n < 9) c[28 + n] = n == 0 ? _n360(mc + 180) : (polar ? _n360(asc + q2 * (9 - n) / 9) : solve(n, false));
  }
  for (var k = 11; k <= 27; k++) {
    c[k] = _n360(c[k > 18 ? k - 18 : k + 18] + 180);
  }
  return (cusps: c, ascmc: base.ascmc);
}

/// Campanus cusp: the ecliptic meets the great circle through the north
/// and south points of the horizon and the prime-vertical point [h]
/// degrees from the zenith towards the east.
double _campanus(double armc, double lat, double eps, double h) {
  final t = armc * _d2r, f = lat * _d2r, e = eps * _d2r, hr = h * _d2r;
  final z = [math.cos(f) * math.cos(t), math.cos(f) * math.sin(t), math.sin(f)];
  final east = [-math.sin(t), math.cos(t), 0.0];
  final north = [-math.sin(f) * math.cos(t), -math.sin(f) * math.sin(t), math.cos(f)];
  final v = [for (var i = 0; i < 3; i++) math.cos(hr) * z[i] + math.sin(hr) * east[i]];
  List<double> cross(List<double> a, List<double> b) =>
      [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  final q = cross(north, v);
  final k = [0.0, -math.sin(e), math.cos(e)];
  var p = cross(k, q);
  if (p[0] * v[0] + p[1] * v[1] + p[2] * v[2] < 0) p = [-p[0], -p[1], -p[2]];
  return _n360(math.atan2(p[1] * math.cos(e) + p[2] * math.sin(e), p[0]) / _d2r);
}

/// Right ascension of an ecliptic longitude (exported for tests).
double rightAscensionOf(double lon, double eps) => _rightAscension(lon, eps);

/// Position in the houses, 1 ≤ p < 13 (4.5: the middle of house 4), of the
/// point at ecliptic longitude [lon] and latitude [beta]. The quadrant
/// systems place the body itself (its latitude counts); Porphyry, Sripati
/// and the equal types use the longitude alone.
double computeHousePos(double armc, double lat, double eps, String hsys, double lon, double beta, {double? sunDec}) {
  final l = lon * _d2r, b = beta * _d2r, e = eps * _d2r, f = lat * _d2r;
  final x0 = math.cos(b) * math.cos(l);
  final y0 = math.cos(b) * math.sin(l) * math.cos(e) - math.sin(b) * math.sin(e);
  final z0 = math.cos(b) * math.sin(l) * math.sin(e) + math.sin(b) * math.cos(e);
  final dec = math.asin(z0.clamp(-1.0, 1.0)) / _d2r;
  // Right ascension east of the meridian, 0..360.
  final md = _n360(math.atan2(y0, x0) / _d2r - armc);

  // [x]: degrees from the MC eastwards, 90 per quadrant.
  double fromMc(double x) {
    final p = _n360(x + 270) / 30 + 1;
    return p >= 13 ? 1 : p;
  }

  // Meridian distance [m] with the eastern diurnal arc [d] (and nocturnal
  // 180 − d) each stretched to 90.
  double bySemiArc(double m, double d) {
    final s = m > 180 ? m - 360 : m, a = s.abs();
    final x = a <= d ? (d == 0 ? 90.0 : a / d * 90) : 90 + (a - d) / (180 - d) * 90;
    return s < 0 ? -x : x;
  }

  // The body's own semi-arc, stretched. A body that never sets (rises) is
  // taken to do so at its lower (upper) culmination, after O. Ludwig.
  double ownArc() => bySemiArc(md, _dsa(dec, lat) ?? (dec * lat > 0 ? 180 : 0));

  double byLongitude() {
    final c = computeHouses(armc, lat, eps, hsys, sunDec: sunDec).cusps;
    for (var k = 1; k <= 12; k++) {
      final width = _n360(c[k == 12 ? 1 : k + 1] - c[k]), into = _n360(lon - c[k]);
      if (into < width) return k + into / width;
    }
    return 1; // Rounding at a cusp.
  }

  switch (hsys) {
    case 'X': // Right ascension.
      return fromMc(md);
    case 'C' || 'R': // The house circle through the north and south points.
      final m = md * _d2r, d = dec * _d2r;
      final east = math.cos(d) * math.sin(m);
      final zenith = math.cos(d) * math.cos(m) * math.cos(f) + math.sin(d) * math.sin(f);
      // Campanus counts on the prime vertical, Regiomontanus on the equator.
      return fromMc(math.atan2(hsys == 'C' ? east : east * math.cos(f), zenith) / _d2r);
    case 'P': // The body's own semi-arc.
      return fromMc(ownArc());
    case 'G': // The same, in 36 sectors counted clockwise from the horizon.
      final x = _n360(90 - ownArc()) / 10 + 1;
      return x >= 37 ? 1 : x;
    case 'F': // Right ascension from the Ascendant's.
      final asc = computeHouses(armc, lat, eps, 'O').ascmc[0];
      return fromMc(md + armc - _rightAscension(asc, eps) + 90);
    case 'M': // Longitude of the equator point of the body's circle of longitude.
      return fromMc(math.atan2(math.sin(l) / math.cos(e), math.cos(l)) / _d2r - armc);
    case 'H': // Azimuth.
      final m = md * _d2r, d = dec * _d2r;
      final south = (math.cos(d) * math.cos(m) * math.sin(f) - math.sin(d) * math.cos(f)) * (lat < 0 ? -1 : 1);
      return fromMc(math.atan2(math.cos(d) * math.sin(m), south) / _d2r);
    case 'U': // The hour circle carries the body onto the Ascendant–zenith circle.
      final h = _Sky(armc, lat, eps), a = h.ecliptic(computeHouses(armc, lat, eps, 'O').ascmc[0]);
      final ra = (md + armc) * _d2r;
      // cos t·a + sin t·zenith on the half circle of right ascension [ra].
      double across(List<double> v) => v[1] * math.cos(ra) - v[0] * math.sin(ra);
      double along(List<double> v) => v[0] * math.cos(ra) + v[1] * math.sin(ra);
      var t = math.atan2(-across(a), across(h.zenith));
      if (math.cos(t) * along(a) + math.sin(t) * along(h.zenith) < 0) t += math.pi;
      return fromMc(90 - t / _d2r);
    case 'Y' || 'I' || 'i': // The body's house circle, on the Ascendant's or the Sun's parallel.
      if (hsys != 'Y' && sunDec == null) throw ArgumentError('the Sunshine houses need the Sun\'s declination');
      final ref = hsys == 'Y' ? _declination(computeHouses(armc, lat, eps, 'O').ascmc[0], eps) : sunDec!;
      final h = _Sky(armc, lat, eps);
      final own = math.atan2(_Sky._dot([x0, y0, z0], h.east), _Sky._dot([x0, y0, z0], h.zenith));
      // Where the half circle at [own] on the prime vertical cuts the parallel.
      final u = math.cos(f) * math.sin(own), v = math.cos(own);
      final k = math.tan(ref * _d2r) * math.sin(f) * math.sin(own) / math.sqrt(u * u + v * v);
      if (k.abs() > 1) throw ArgumentError('no house position: the house circle misses the parallel');
      final m = _n360((math.atan2(u, v) + math.asin(k)) / _d2r);
      return fromMc(bySemiArc(m, _dsa(ref, lat) ?? (ref * lat > 0 ? 180 : 0)));
    case 'J': // Between the house circles through north and south.
      final h = _Sky(armc, lat, eps);
      double angle(List<double> v) => _n360(math.atan2(_Sky._dot(v, h.east), _Sky._dot(v, h.zenith)) / _d2r);
      final c = computeHouses(armc, lat, eps, hsys).cusps;
      final own = angle([x0, y0, z0]);
      // The circles stand at the cusps' own angles, on the prime vertical.
      for (var k = 1; k <= 12; k++) {
        final a = angle(h.ecliptic(c[k])), b = angle(h.ecliptic(c[k == 12 ? 1 : k + 1]));
        final width = _n360(b - a), into = _n360(own - a);
        if (into < width) return k + into / width;
      }
      return 1;
    case 'B': // The Ascendant's semi-arc.
      final asc = computeHouses(armc, lat, eps, 'O').ascmc[0];
      final d = _dsa(_declination(asc, eps), lat);
      if (d == null) return byLongitude();
      // West of the meridian: the opposite points, as for the cusps.
      return fromMc(md <= 180 ? bySemiArc(md, d) : 180 + bySemiArc(md - 180, d));
    case 'K': // Oblique ascension, in units of the MC's semi-arc.
      final d = _dsa(_declination(_onHourCircle(armc, eps), eps), lat), own = _dsa(dec, lat);
      if (d == null) throw ArgumentError('no Koch house position: the MC does not rise or set');
      if (own == null) throw ArgumentError('no Koch house position: the point does not rise or set');
      // Western half: the opposite point (its semi-arc is 180 − own), rising.
      final west = md > 180;
      final x = (west ? md - 180 - (180 - own) + d : md - own + d) / d * 90;
      // At high latitudes a body can rise outside its half's range.
      if (x < -1e-9 || x > 180 + 1e-9) throw ArgumentError('no Koch house position for this point');
      return fromMc(west ? 180 + x : x);
    case 'T': // The circle whose pole's tangent grows evenly from the meridian.
      final s = md > 180 ? md - 360 : md, a = s.abs();
      final k = math.tan(dec * _d2r) * math.tan(f);
      if (k.abs() > 1) throw ArgumentError('no Polich-Page house position: the point does not rise or set');
      double meridianDistance(double x) =>
          x + math.asin(k * (x <= 90 ? x : 180 - x) / 90) / _d2r;
      var lo = 0.0, hi = 180.0;
      for (var i = 0; i < 60; i++) {
        final mid = (lo + hi) / 2;
        meridianDistance(mid) < a ? lo = mid : hi = mid;
      }
      return fromMc(s < 0 ? -lo : lo);
    case 'S': // Half a house on from Porphyry: the angles are mid-house.
      final p = computeHousePos(armc, lat, eps, 'O', lon, beta) + 0.5;
      return p >= 13 ? p - 12 : p;
    default:
      return byLongitude();
  }
}
