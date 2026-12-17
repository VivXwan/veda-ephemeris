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

/// Cusps 1..12 (index 0 unused) and (asc, mc, armc, vertex, equatorial
/// ascendant).
({List<double> cusps, List<double> ascmc}) computeHouses(double armc, double lat, double eps, String hsys) {
  final mc = _onHourCircle(armc, eps);
  final asc = _ascendantLike(armc + 90, lat, eps);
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

  switch (hsys) {
    case 'O':
      porphyry();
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
