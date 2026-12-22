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
({List<double> cusps, List<double> ascmc}) computeHouses(double armc, double lat, double eps, String hsys) {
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

  switch (hsys) {
    case 'O':
      porphyry();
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
  if (flipped && (hsys == 'R' || hsys == 'C' || hsys == 'T')) {
    mc = _n360(mc + 180);
    // _campanus already gives the right end of its intermediate cusps.
    for (final k in hsys == 'C' ? [10] : [10, 11, 12, 2, 3]) {
      cusps[k] = _n360(cusps[k] + 180);
    }
  }
  opposite();

  final vertex = _ascendantLike(armc - 90, 90 - lat.abs() * (lat < 0 ? -1 : 1), eps);
  final eqAsc = _onHourCircle(armc + 90, eps);
  return (cusps: cusps, ascmc: [asc, mc, armc, vertex, eqAsc, 0, 0, 0, 0, 0]);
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
double computeHousePos(double armc, double lat, double eps, String hsys, double lon, double beta) {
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
    final x = a <= d ? a / d * 90 : 90 + (a - d) / (180 - d) * 90;
    return s < 0 ? -x : x;
  }

  double byLongitude() {
    final c = computeHouses(armc, lat, eps, hsys).cusps;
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
      final d = _dsa(dec, lat);
      if (d == null) throw ArgumentError('no Placidus house position: the point does not rise or set');
      return fromMc(bySemiArc(md, d));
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
