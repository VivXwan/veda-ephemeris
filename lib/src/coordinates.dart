// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Turning coordinates between the ecliptic and the equator, and arithmetic
/// on the circle.
library;

import 'dart:math' as math;

import 'vj/vj_ephemeris.dart' show norm360;

const double _d2r = math.pi / 180;

/// Turns spherical coordinates (degrees) about the equinox by [eps] degrees
/// (`swe_cotrans`, `swe_cotrans_sp`): from the equator to the ecliptic with
/// the obliquity, from the ecliptic to the equator with minus the obliquity.
///
/// [v] holds longitude and latitude, then the distance if there is one, then
/// the three speeds if there are any (2, 3 or 6 values); so does the result.
List<double> cotrans(List<double> v, double eps) {
  if (v.length != 2 && v.length != 3 && v.length != 6) throw ArgumentError.value(v, 'v', 'must have 2, 3 or 6 values');
  final l = v[0] * _d2r, b = v[1] * _d2r, ce = math.cos(eps * _d2r), se = math.sin(eps * _d2r);
  final cl = math.cos(l), sl = math.sin(l), cb = math.cos(b), sb = math.sin(b);
  final x = cb * cl, y0 = cb * sl, y = y0 * ce + sb * se, z = sb * ce - y0 * se;
  final rho = math.sqrt(x * x + y * y);
  final out = [norm360(math.atan2(y, x) / _d2r), math.atan2(z, rho) / _d2r, ...v.skip(2)];
  if (v.length == 6) {
    // The motion of the unit vector.
    final dl = v[3], db = v[4];
    final dx = -sb * cl * db - cb * sl * dl, dy0 = -sb * sl * db + cb * cl * dl, dz0 = cb * db;
    final dy = dy0 * ce + dz0 * se, dz = dz0 * ce - dy0 * se;
    out[3] = rho == 0 ? 0 : (x * dy - y * dx) / (rho * rho);
    out[4] = rho == 0 ? 0 : dz / rho;
  }
  return out;
}

/// [a] − [b] on the circle, in [−180, 180) (`swe_difdeg2n`).
double angleDifference(double a, double b) => norm360(a - b + 180) - 180;

/// The middle of the shorter arc between two longitudes (`swe_deg_midp`).
double angleMidpoint(double a, double b) => norm360(b + angleDifference(a, b) / 2);
