// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Places of the planets and the Moon from formulas alone.
library;

import 'dart:convert';
import 'dart:math' as math;
import 'dart:typed_data';

import '../vje.dart' show VjeBody;
import 'erfa.dart';
import 'orbits.dart';
import 'reduce.dart' show Reducer, auKm;
import 'series_table.dart';

/// The formulas come in five sets, each fitted over 6,200 years: the middles
/// of their times and the half length (TDB). Neighbours overlap by 180 years;
/// the joins are in 7030 BCE, 1010 BCE, AD 5009 and AD 11,029.
const List<double> seriesMids = [-1945780, 252882.5, 2451545, 4650207.5, 6848870];
const double seriesHalf = 1132275;

/// Units of the packed tables: coefficients (radians, or parts of the axis),
/// and turning rates (radians per unit of the scaled time).
const double seriesQuantum = 5e-9, seriesRateScale = 1e7;

/// Mean distances (AU) that the semi-major axes are counted in, and the Moon's (km).
const Map<int, double> seriesAxis = {
  2: 0.3870983, 3: 0.7233298, 14: 1.0000010, 4: 1.5236793, 5: 5.2026, 6: 9.5549, 7: 19.2184, 8: 30.1104, 9: 39.5, //
};
const double seriesMoonAxis = 384400;

/// ICRF → mean ecliptic and equinox of J2000.0.
final Mat3 seriesFrame = mxm(rx(Reducer.obliquityJ2000), Reducer.biasMatrix);

bool seriesAboutSun(int body) => body < 5 || body == 14;

/// The mass (AU³/day²) that holds [body] in the orbit its elements describe.
double seriesGm(int body) {
  if (seriesAboutSun(body)) return gmSun + gmSystem(body);
  var inside = gmSun;
  for (final b in const [2, 3, 14, 4, 5, 6, 7, 8]) {
    if (b == 14 || b < body) inside += gmSystem(b);
  }
  // About the common centre of mass.
  return inside * math.pow(inside / (inside + gmSystem(body)), 2);
}

/// a, mean longitude, e cos ϖ, e sin ϖ, sin i/2 cos Ω, sin i/2 sin Ω.
List<double> elementsOf(Vec3 r, Vec3 v, double gm) {
  final o = KeplerOrbit.fromState(r, v, gm);
  final w = o.node + o.argPeri, nu = o.trueAnomaly;
  final ea = 2 * math.atan2(math.sqrt(1 - o.e) * math.sin(nu / 2), math.sqrt(1 + o.e) * math.cos(nu / 2));
  final s = math.sin(o.i / 2);
  return [o.a, w + ea - o.e * math.sin(ea), o.e * math.cos(w), o.e * math.sin(w), s * math.cos(o.node), s * math.sin(o.node)];
}

/// Position and velocity from elements and their rates.
({Vec3 pos, Vec3 vel}) _fromElements(Float64List x, Float64List dx, double gm) {
  Vec3 at(double h) {
    double e(int i) => x[i] + h * dx[i];
    final a = e(0), l = e(1), k = e(2), s = e(3), q = e(4), p = e(5);
    // Kepler's equation in the eccentric longitude.
    var u = l + k * math.sin(l) - s * math.cos(l);
    for (var n = 0; n < 12; n++) {
      final su = math.sin(u), cu = math.cos(u), d = (u - k * su + s * cu - l) / (1 - k * cu - s * su);
      u -= d;
      if (d.abs() < 1e-14) break;
    }
    final su = math.sin(u), cu = math.cos(u), b = 1 / (1 + math.sqrt(1 - k * k - s * s));
    final xx = a * ((1 - s * s * b) * cu + k * s * b * su - k), yy = a * ((1 - k * k * b) * su + k * s * b * cu - s);
    final w = 2 * math.sqrt(1 - p * p - q * q);
    return [
      xx * (1 - 2 * p * p) + yy * 2 * p * q,
      xx * 2 * p * q + yy * (1 - 2 * q * q),
      w * (q * yy - p * xx),
    ];
  }

  const h = 0.02;
  final p0 = at(0), a = at(-h), b = at(h);
  return (pos: p0, vel: [for (var i = 0; i < 3; i++) (b[i] - a[i]) / (2 * h)]);
}

/// One body's formulas, unpacked from its table.
final class _Table {
  _Table(String packed, this.variables, this.mid) {
    final bytes = base64.decode(packed);
    var p = 0;
    // Without shifts, which are 32 bits wide on the web.
    int next() {
      var v = 0, m = 1, b = 0;
      do {
        b = bytes[p++];
        v += (b % 128) * m;
        m *= 128;
      } while (b >= 128);
      return v.isEven ? v ~/ 2 : -((v + 1) ~/ 2);
    }

    poly = next();
    final n = next();
    for (var i = 0; i < n; i++) {
      final d = next();
      degree.add(d);
      if (next() == 0) {
        lunar.add([for (var k = 0; k < 4; k++) next()]);
        rate.add(0);
      } else {
        lunar.add(null);
        rate.add(next() / seriesRateScale);
      }
    }
    final columns = poly + 1 + 2 * degree.fold(0, (s, d) => s + d + 1);
    x = [
      for (var v = 0; v < variables; v++) Float64List.fromList([for (var c = 0; c < columns; c++) next() * seriesQuantum])
    ];
  }

  final int variables;
  final double mid;
  late final int poly;
  final List<int> degree = [];
  final List<List<int>?> lunar = [];
  final List<double> rate = [];
  late final List<Float64List> x;

  /// The variables and their rates per day. [args] and [argRates]: the
  /// lunar arguments (radians, radians per day).
  (Float64List, Float64List) at(double jd, {List<double>? args, List<double>? argRates}) {
    final tau = (jd - mid) / seriesHalf;
    final t = Float64List(12), dt = Float64List(12); // Chebyshev polynomials
    t[0] = 1;
    t[1] = tau;
    dt[1] = 1 / seriesHalf;
    for (var k = 2; k < 12; k++) {
      t[k] = 2 * tau * t[k - 1] - t[k - 2];
      dt[k] = 2 * tau * dt[k - 1] + 2 * dt[1] * t[k - 1] - dt[k - 2];
    }
    final y = Float64List(variables), dy = Float64List(variables);
    for (var v = 0; v < variables; v++) {
      for (var k = 0; k <= poly; k++) {
        y[v] += x[v][k] * t[k];
        dy[v] += x[v][k] * dt[k];
      }
    }
    var o = poly + 1;
    for (var i = 0; i < degree.length; i++) {
      final l = lunar[i], d = degree[i] + 1;
      double phase, w;
      if (l == null) {
        phase = rate[i] * tau;
        w = rate[i] / seriesHalf;
      } else {
        phase = l[0] * args![0] + l[1] * args[1] + l[2] * args[2] + l[3] * args[3];
        w = l[0] * argRates![0] + l[1] * argRates[1] + l[2] * argRates[2] + l[3] * argRates[3];
      }
      final c = math.cos(phase), s = math.sin(phase);
      for (var v = 0; v < variables; v++) {
        final xv = x[v];
        var a = 0.0, b = 0.0, da = 0.0, db = 0.0;
        for (var k = 0; k < d; k++) {
          final p = xv[o + k], q = xv[o + d + k];
          a += p * t[k];
          da += p * dt[k];
          b += q * t[k];
          db += q * dt[k];
        }
        y[v] += a * c + b * s;
        dy[v] += (da + b * w) * c + (db - a * w) * s;
      }
      o += 2 * d;
    }
    return (y, dy);
  }
}

typedef _State = ({Vec3 pos, Vec3 vel});

/// The planets and the Moon by formula, over the whole time of the packs: the
/// planets within about 1″ and the Moon within a few (docs/VALIDATION.md).
final class SeriesTheory {
  SeriesTheory._(this.set) : mid = seriesMids[set];

  static final List<SeriesTheory> sets = [for (var i = 0; i < seriesMids.length; i++) SeriesTheory._(i)];

  final int set;
  final double mid;

  /// TDB Julian days: 13,141 BCE and AD 17,139, as the packs.
  static const double start = -3078055, end = 7981145;

  static bool covers(double jd) => jd >= start && jd <= end;

  /// The number of the set whose middle is nearest to [jd].
  static int setAt(double jd) =>
      ((jd - seriesMids.first) / (seriesMids[1] - seriesMids[0])).round().clamp(0, seriesMids.length - 1);

  /// Earth/Moon mass ratio of DE441.
  static const double emrat = 81.3005682214972154;

  final Map<int, _Table> _tables = {};
  _Table _table(int body) => _tables[body] ??= _Table(seriesTables[set][body]!, body == 1 ? 3 : 6, mid);

  /// About the Sun or the barycentre, on the ecliptic of J2000 (AU).
  _State _orbit(int body, double jd) {
    final (y, dy) = _table(body).at(jd);
    final a = seriesAxis[body]!, gm = seriesGm(body);
    y[1] += math.sqrt(gm / (a * a * a)) * (jd - mid);
    dy[1] += math.sqrt(gm / (a * a * a));
    y[0] *= a;
    dy[0] *= a;
    return _fromElements(y, dy, gm);
  }

  static const List<int> _all = [2, 3, 14, 4, 5, 6, 7, 8, 9];
  final Map<int, _State> _sunNodes = {};

  /// The Sun balances the planets about the barycentre. It moves so evenly
  /// that a cubic between moments four days apart keeps every digit.
  _State _sun(double jd) {
    const h = 4.0;
    final n = (jd / h).floor();
    _State node(int k) {
      final known = _sunNodes[k];
      if (known != null) return known;
      if (_sunNodes.length > 64) _sunNodes.clear();
      final pos = [0.0, 0.0, 0.0], vel = [0.0, 0.0, 0.0];
      var inside = gmSun;
      for (final b in _all) {
        final s = _orbit(b, k * h), m = gmSystem(b);
        if (seriesAboutSun(b)) inside += m;
        for (var i = 0; i < 3; i++) {
          pos[i] -= m * s.pos[i];
          vel[i] -= m * s.vel[i];
        }
      }
      return _sunNodes[k] = (pos: [for (final v in pos) v / inside], vel: [for (final v in vel) v / inside]);
    }

    final a = node(n), b = node(n + 1), t = jd / h - n, u = 1 - t;
    return (
      pos: [
        for (var i = 0; i < 3; i++)
          (1 + 2 * t) * u * u * a.pos[i] + t * u * u * h * a.vel[i] + t * t * (3 - 2 * t) * b.pos[i] - t * t * u * h * b.vel[i]
      ],
      vel: [
        for (var i = 0; i < 3; i++)
          6 * t * u * (b.pos[i] - a.pos[i]) / h + u * (1 - 3 * t) * a.vel[i] + t * (3 * t - 2) * b.vel[i]
      ],
    );
  }

  static Vec3 _turn(Mat3 m, Vec3 v) => [for (var k = 0; k < 3; k++) m[0][k] * v[0] + m[1][k] * v[1] + m[2][k] * v[2]];

  int? _frameAt;
  late Mat3 _frame0, _frame1;

  /// The geocentric Moon in the ICRF (AU, AU/day).
  _State _moon(double jd) {
    LunarArguments a(double t) => lunarArguments(t);
    final m = a(jd), p = a(jd - 0.5), q = a(jd + 0.5);
    final (y, dy) = _table(1).at(jd,
        args: [m.d * dd2r, m.m * dd2r, m.mp * dd2r, m.f * dd2r],
        argRates: [(q.d - p.d) * dd2r, (q.m - p.m) * dd2r, (q.mp - p.mp) * dd2r, (q.f - p.f) * dd2r]);
    const scale = seriesMoonAxis / auKm;
    final l = m.lp * dd2r + y[0], dl = (q.lp - p.lp) * dd2r + dy[0], b = y[1], db = dy[1], r = y[2] * scale, dr = dy[2] * scale;
    final cl = math.cos(l), sl = math.sin(l), cb = math.cos(b), sb = math.sin(b);
    final pos = [r * cb * cl, r * cb * sl, r * sb];
    final vel = [
      dr * cb * cl - r * sb * cl * db - r * cb * sl * dl,
      dr * cb * sl - r * sb * sl * db + r * cb * cl * dl,
      dr * sb + r * cb * db,
    ];
    // Out of the mean ecliptic of date, which turns.
    const span = 100.0;
    final n = (jd / span).floor();
    if (n != _frameAt) {
      Mat3 f(double t) {
        final e = julianEpoch(t);
        return mxm(rx(ltpObliquity(e)), ltpb(e));
      }

      _frame0 = f(n * span);
      _frame1 = f((n + 1) * span);
      _frameAt = n;
    }
    final t = jd / span - n;
    final f = [
      for (var i = 0; i < 3; i++) [for (var k = 0; k < 3; k++) _frame0[i][k] * (1 - t) + _frame1[i][k] * t]
    ];
    final df = [
      for (var i = 0; i < 3; i++) [for (var k = 0; k < 3; k++) (_frame1[i][k] - _frame0[i][k]) / span]
    ];
    final v = _turn(f, vel), w = _turn(df, pos);
    return (pos: _turn(f, pos), vel: [for (var i = 0; i < 3; i++) v[i] + w[i]]);
  }

  static const Map<VjeBody, int> _numbers = {
    VjeBody.emb: 14, VjeBody.mercury: 2, VjeBody.venus: 3, VjeBody.mars: 4, VjeBody.jupiter: 5, VjeBody.saturn: 6, //
    VjeBody.uranus: 7, VjeBody.neptune: 8, VjeBody.pluto: 9,
  };

  /// As [VjePack.state]: ICRF, km and km/day.
  ({Float64List pos, Float64List vel}) state(VjeBody body, double jd) {
    _State s;
    if (body == VjeBody.moon) {
      s = _moon(jd);
    } else {
      final n = _numbers[body];
      final o = n == null ? null : _orbit(n, jd), sun = n == null || seriesAboutSun(n) ? _sun(jd) : null;
      Vec3 sum(Vec3? a, Vec3? b) => [for (var i = 0; i < 3; i++) (a?[i] ?? 0) + (b?[i] ?? 0)];
      s = (pos: _turn(seriesFrame, sum(o?.pos, sun?.pos)), vel: _turn(seriesFrame, sum(o?.vel, sun?.vel)));
    }
    Float64List km(Vec3 v) => Float64List.fromList([for (final c in v) c * auKm]);
    return (pos: km(s.pos), vel: km(s.vel));
  }
}
