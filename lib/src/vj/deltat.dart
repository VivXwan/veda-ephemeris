// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// ΔT = TT − UT: the Stephenson–Morrison–Hohenkerk (2016, 2020) splines for
/// 720 BC – AD 1955, observed values since (4-point cubic), and the SMH long-term
/// parabola beyond, joined by cubic (Hermite) splines over 800 years as in
/// Skyfield's construction.
library;

import 'deltat_tables.dart';

/// Julian year (TT-like) of a Julian day.
double _year(double jd) => (jd - 1721045.0) / 365.25;

/// SMH 2016 long-term parabola: −320 + 32.5·((y − 1825)/100)² s.
double _parabola(double y) {
  final u = (y - 1825) / 100;
  return -320 + 32.5 * u * u;
}

double _parabolaSlope(double y) => 65 * (y - 1825) / 10000; // s per year

/// Cubic through (x0, y0, slope d0) and (x1, y1, slope d1).
double _hermite(double x, double x0, double y0, double d0, double x1, double y1, double d1) {
  final h = x1 - x0, t = (x - x0) / h;
  final t2 = t * t, t3 = t2 * t;
  return (2 * t3 - 3 * t2 + 1) * y0 + (t3 - 2 * t2 + t) * h * d0 + (-2 * t3 + 3 * t2) * y1 + (t3 - t2) * h * d1;
}

const double _patch = 800;

double _segment(double y) {
  const s = smh2016Segments;
  for (var i = 0; i < s.length; i += 6) {
    if (y >= s[i] && y <= s[i + 1]) {
      final t = (y - s[i]) / (s[i + 1] - s[i]);
      return s[i + 2] + t * (s[i + 3] + t * (s[i + 4] + t * s[i + 5]));
    }
  }
  throw RangeError('year $y outside the SMH 2016 table');
}

double _segmentSlope(double y) {
  const s = smh2016Segments;
  for (var i = 0; i < s.length; i += 6) {
    if (y >= s[i] && y <= s[i + 1]) {
      final w = s[i + 1] - s[i], t = (y - s[i]) / w;
      return (s[i + 3] + t * (2 * s[i + 4] + t * 3 * s[i + 5])) / w;
    }
  }
  throw RangeError('year $y outside the SMH 2016 table');
}

/// ΔT in seconds at UT Julian day [jdUt].
double deltaTSeconds(double jdUt) {
  final y = _year(jdUt);
  const o = observedDeltaT;
  final firstObs = o[0], lastObs = o[o.length - 2];
  final tableStart = smh2016Segments.first;
  if (jdUt >= firstObs && jdUt <= lastObs) {
    // 4-point cubic (Lagrange) through the nodes around [jdUt].
    final n = o.length ~/ 2;
    var k = 0;
    while (k < n - 2 && o[2 * (k + 1)] <= jdUt) {
      k++;
    }
    final lo = (k - 1).clamp(0, n - 4), hi = lo + 3;
    var sum = 0.0;
    for (var i = lo; i <= hi; i++) {
      var term = o[2 * i + 1];
      for (var j = lo; j <= hi; j++) {
        if (j != i) term *= (jdUt - o[2 * j]) / (o[2 * i] - o[2 * j]);
      }
      sum += term;
    }
    return sum;
  }
  if (jdUt > lastObs) {
    // Recent trend (last year of observations) joined to the parabola.
    final y0 = _year(lastObs), v0 = o[o.length - 1];
    final yearAgo = lastObs - 365.25;
    var vAgo = v0;
    for (var i = 0; i < o.length; i += 2) {
      if (o[i] >= yearAgo) {
        vAgo = o[i + 1];
        break;
      }
    }
    final d0 = (v0 - vAgo) / (y0 - _year(yearAgo));
    final x1 = ((y0 + _patch) / 100).floorToDouble() * 100;
    if (y <= x1) return _hermite(y, y0, v0, d0, x1, _parabola(x1), _parabolaSlope(x1));
    return _parabola(y);
  }
  if (y >= tableStart) {
    // Over 1945–1955 the smoothed spline is shifted linearly onto the first
    // observed value, so the two pieces meet without a jump.
    final y1 = _year(firstObs);
    if (y > y1 - 10) {
      final gap = o[1] - _segment(y1);
      return _segment(y) + gap * (y - (y1 - 10)) / 10;
    }
    return _segment(y);
  }
  final x0 = tableStart - _patch;
  if (y >= x0) {
    return _hermite(y, x0, _parabola(x0), _parabolaSlope(x0), tableStart, _segment(tableStart), _segmentSlope(tableStart));
  }
  return _parabola(y);
}

/// What a tidal acceleration of the Moon greater by [change] (″/century²) adds
/// to ΔT, in seconds: observations before 1955 are timed by the Moon.
double tidalCorrection(double jdUt, double change) {
  final y = _year(jdUt) - 1955;
  return y >= 0 ? 0 : -0.000091 * change * y * y;
}

/// ΔT in days.
double deltaTDays(double jdUt) => deltaTSeconds(jdUt) / 86400;
