// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Carries the orbit of a small body beyond the span of JPL's kernels.
///
/// Forces: the Sun with its first relativistic correction, and the nine
/// planetary systems, at their places from this project's own packs. The
/// method is Gauss–Legendre collocation with 8 stages (order 16); between
/// steps the solution is the integral of the collocation polynomial.
library;

import 'dart:math' as math;
import 'dart:typed_data';

import 'package:veda_ephemeris/src/vje.dart';

/// GM of DE440/441 in km³/s²: Mercury … Pluto's system (EMB at 2).
const _gm = [22031.868551, 324858.592000, 398600.435507 + 4902.800118, 42828.375816, 126712764.1, 37940584.8418, 5794556.4, 6836527.100580, 975.5];
const _gmSun = 132712440041.279419;
const _bodies = [VjeBody.mercury, VjeBody.venus, VjeBody.emb, VjeBody.mars, VjeBody.jupiter, VjeBody.saturn, VjeBody.uranus, VjeBody.neptune, VjeBody.pluto];
const _day2 = 86400.0 * 86400.0;
const double _cKmDay = 299792.458 * 86400;
const int _s = 8;

/// Gauss–Legendre nodes on 0…1, their weights, and the integrals of the
/// Lagrange polynomials, once and twice, up to each node.
final (List<double>, List<double>) _rule = () {
  final x = List<double>.filled(_s, 0), w = List<double>.filled(_s, 0);
  for (var i = 0; i < _s; i++) {
    var z = math.cos(math.pi * (i + 0.75) / (_s + 0.5)), d = 0.0;
    for (var k = 0; k < 100; k++) {
      var p0 = 1.0, p1 = 0.0;
      for (var j = 0; j < _s; j++) {
        final p2 = p1;
        p1 = p0;
        p0 = ((2 * j + 1) * z * p1 - j * p2) / (j + 1);
      }
      d = _s * (z * p0 - p1) / (z * z - 1);
      final dz = p0 / d;
      z -= dz;
      if (dz.abs() < 1e-16) break;
    }
    x[_s - 1 - i] = (1 + z) / 2;
    w[_s - 1 - i] = 1 / ((1 - z * z) * d * d);
  }
  return (x, w);
}();
final List<double> _nodes = _rule.$1, _weights = _rule.$2;

/// Power-basis coefficients of each Lagrange polynomial.
final List<List<double>> _lagrange = [
  for (var j = 0; j < _s; j++)
    () {
      var c = <double>[1];
      for (var m = 0; m < _s; m++) {
        if (m == j) continue;
        final k = 1 / (_nodes[j] - _nodes[m]);
        final n = List<double>.filled(c.length + 1, 0);
        for (var i = 0; i < c.length; i++) {
          n[i + 1] += c[i] * k;
          n[i] -= c[i] * k * _nodes[m];
        }
        c = n;
      }
      return c;
    }(),
];

double _once(int j, double x) {
  var v = 0.0;
  for (var i = _s - 1; i >= 0; i--) {
    v = v * x + _lagrange[j][i] / (i + 1);
  }
  return v * x;
}

double _twice(int j, double x) {
  var v = 0.0;
  for (var i = _s - 1; i >= 0; i--) {
    v = v * x + _lagrange[j][i] / ((i + 1) * (i + 2));
  }
  return v * x * x;
}

/// An integrated orbit, barycentric, in km and days.
final class Orbit {
  Orbit._(this._t0, this._h, this._r, this._v, this._a);

  final double _t0, _h;
  final List<Float64List> _r, _v, _a; // per step: place, velocity, 8 accelerations

  double get end => _t0 + _h * _r.length;

  List<double> position(double t) {
    final i = ((t - _t0) / _h).floor().clamp(0, _r.length - 1), x = (t - _t0) / _h - i;
    final w = [for (var j = 0; j < _s; j++) _twice(j, x) * _h * _h];
    return [
      for (var d = 0; d < 3; d++)
        () {
          var p = _r[i][d] + x * _h * _v[i][d];
          for (var j = 0; j < _s; j++) {
            p += w[j] * _a[i][3 * j + d];
          }
          return p;
        }(),
    ];
  }
}

/// From the barycentric state at [t0] (km, km/day) to [t1] in steps of
/// [step] days.
Orbit integrate(VjeStore store, List<double> pos, List<double> vel, double t0, double t1, {double step = 32}) {
  final h = t1 > t0 ? step : -step, n = ((t1 - t0) / h).ceil();
  final once = [for (var i = 0; i < _s; i++) [for (var j = 0; j < _s; j++) _once(j, _nodes[i]) * h]];
  final twice = [for (var i = 0; i < _s; i++) [for (var j = 0; j < _s; j++) _twice(j, _nodes[i]) * h * h]];
  final ahead = [for (var i = 0; i < _s; i++) [for (var j = 0; j < _s; j++) () {
    var v = 0.0; // the last step's polynomial, run on into this one
    for (var k = _s - 1; k >= 0; k--) {
      v = v * (1 + _nodes[i]) + _lagrange[j][k];
    }
    return v;
  }()]];
  final endTwice = [for (var j = 0; j < _s; j++) _twice(j, 1) * h * h];
  final rs = <Float64List>[], vs = <Float64List>[], as = <Float64List>[];
  var r = Float64List.fromList(pos), v = Float64List.fromList(vel);
  Float64List? before;
  final gm = [for (final g in _gm) g * _day2];
  const gs = _gmSun * _day2;
  for (var k = 0; k < n; k++) {
    final t = t0 + k * h;
    final suns = [for (final c in _nodes) store.state(VjeBody.sun, t + c * h)];
    final others = [for (final c in _nodes) [for (final b in _bodies) store.state(b, t + c * h).pos]];
    var a = Float64List(3 * _s);
    if (before != null) {
      for (var i = 0; i < _s; i++) {
        for (var d = 0; d < 3; d++) {
          var x = 0.0;
          for (var j = 0; j < _s; j++) {
            x += ahead[i][j] * before[3 * j + d];
          }
          a[3 * i + d] = x;
        }
      }
    }
    for (var pass = 0; pass < 40; pass++) {
      final next = Float64List(3 * _s);
      var change = 0.0, size = 0.0;
      for (var i = 0; i < _s; i++) {
        final x = List<double>.filled(3, 0), u = List<double>.filled(3, 0);
        for (var d = 0; d < 3; d++) {
          var p = r[d] + _nodes[i] * h * v[d], q = v[d];
          for (var j = 0; j < _s; j++) {
            p += twice[i][j] * a[3 * j + d];
            q += once[i][j] * a[3 * j + d];
          }
          x[d] = p - suns[i].pos[d];
          u[d] = q - suns[i].vel[d];
        }
        final r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], rr = math.sqrt(r2);
        final u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2], ru = x[0] * u[0] + x[1] * u[1] + x[2] * u[2];
        const c2 = _cKmDay * _cKmDay;
        final k0 = gs / (r2 * rr), kx = k0 * (4 * gs / rr - u2) / c2 - k0, ku = 4 * k0 * ru / c2;
        for (var d = 0; d < 3; d++) {
          next[3 * i + d] = kx * x[d] + ku * u[d];
        }
        for (var b = 0; b < 9; b++) {
          final o = others[i][b];
          final e0 = o[0] - suns[i].pos[0] - x[0], e1 = o[1] - suns[i].pos[1] - x[1], e2 = o[2] - suns[i].pos[2] - x[2];
          final q = e0 * e0 + e1 * e1 + e2 * e2, g = gm[b] / (q * math.sqrt(q));
          next[3 * i] += g * e0;
          next[3 * i + 1] += g * e1;
          next[3 * i + 2] += g * e2;
        }
        for (var d = 0; d < 3; d++) {
          change = math.max(change, (next[3 * i + d] - a[3 * i + d]).abs());
          size = math.max(size, next[3 * i + d].abs());
        }
      }
      a = next;
      if (change < 2e-15 * size) break;
    }
    rs.add(r);
    vs.add(v);
    as.add(a);
    final r1 = Float64List(3), v1 = Float64List(3);
    for (var d = 0; d < 3; d++) {
      var p = r[d] + h * v[d], q = v[d];
      for (var j = 0; j < _s; j++) {
        p += endTwice[j] * a[3 * j + d];
        q += _weights[j] * h * a[3 * j + d];
      }
      r1[d] = p;
      v1[d] = q;
    }
    r = r1;
    v = v1;
    before = a;
  }
  return Orbit._(t0, h, rs, vs, as);
}
