// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// When an angle reaches a value: a search over any function of time, and
/// ready-made searches for bodies (solar and lunar returns, sign entries,
/// stations, the Moon's node crossings).
library;

import 'dart:math' as math;

import 'ephemeris.dart';
import 'vj/vj_ephemeris.dart' show norm360;

/// Thrown when a search ends without a crossing.
final class CrossingNotFound implements Exception {
  const CrossingNotFound(this.message);

  final String message;

  @override
  String toString() => 'CrossingNotFound: $message';
}

/// [x] in (−180, 180].
double _signed(double x) {
  final n = norm360(x);
  return n > 180 ? n - 360 : n;
}

/// How a body's longitude (or right ascension) moves, for the searches: a
/// [stepDays] short enough to see every turn, and what lets a search skip the
/// time in which a target is out of reach.
final class SearchMotion {
  const SearchMotion(this.stepDays, {this.maxSpeed, this.slack = 0});

  /// For [body], with [flags] as for `calc`.
  factory SearchMotion.of(int body, int flags) {
    if (flags & (SeFlag.helctr | SeFlag.baryctr) != 0) return const SearchMotion(1);
    final m = body >= 0 && body < _bodies.length ? _bodies[body] : const SearchMotion(1);
    if (flags & SeFlag.topoctr == 0) return m;
    // The turning Earth carries the observer to and fro every day.
    return SearchMotion(1 / 12, maxSpeed: m.maxSpeed, slack: body == SeBody.moon ? 2.6 : 0.05);
  }

  final double stepDays;

  /// Degrees a day the angle never exceeds, or null when not known.
  final double? maxSpeed;

  /// Degrees the angle can swing at any speed, on top of [maxSpeed].
  final double slack;

  /// Sun … osculating apogee (0–13). The speeds are at least 8% above the
  /// greatest found in longitude and right ascension over the packs' span.
  static const List<SearchMotion> _bodies = [
    SearchMotion(10, maxSpeed: 1.25),
    SearchMotion(1, maxSpeed: 19),
    SearchMotion(4, maxSpeed: 2.8),
    SearchMotion(5, maxSpeed: 1.6),
    SearchMotion(8, maxSpeed: 1),
    SearchMotion(8, maxSpeed: 0.3),
    SearchMotion(8, maxSpeed: 0.18),
    SearchMotion(8, maxSpeed: 0.09),
    SearchMotion(8, maxSpeed: 0.065),
    SearchMotion(8, maxSpeed: 0.065),
    SearchMotion(10, maxSpeed: 0.07),
    SearchMotion(0.5, maxSpeed: 0.33),
    SearchMotion(10, maxSpeed: 0.15),
    SearchMotion(0.5, maxSpeed: 8),
  ];
}

/// Searches over an angle given as a function of time (degrees, any wrap):
/// a longitude, an elongation, the sum of two longitudes, …
///
/// They step by `stepDays` and split every step at the moments the angle
/// turns back, so a target reached twice around a turn is met twice. Between
/// two samples the angle must move less than 120° and smoothly, turning at
/// most twice. With `maxSpeed` (degrees a day the angle never exceeds) and
/// `slack` (degrees it may swing on top of that), time in which no target can
/// be reached is skipped.
abstract final class AngleSearch {
  /// Steps after which [next] gives up by default.
  static const int maxSteps = 4000;

  /// The first moment from [startJd] at which [q] equals [target], going
  /// forward, or backward when [backward], to within [toleranceDays]. Gives
  /// up with [CrossingNotFound] after [maxDays], or after [maxSteps].
  static double next(double Function(double jd) q, double target, double startJd,
          {bool backward = false,
          required double stepDays,
          double toleranceDays = 1e-7,
          int maxSteps = AngleSearch.maxSteps,
          double? maxDays,
          double? maxSpeed,
          double slack = 0}) =>
      nextOf(q, [target], startJd,
              backward: backward,
              stepDays: stepDays,
              toleranceDays: toleranceDays,
              maxSteps: maxSteps,
              maxDays: maxDays,
              maxSpeed: maxSpeed,
              slack: slack)
          .$1;

  /// Like [next] for several [targets]: the first (moment, target).
  static (double, double) nextOf(double Function(double jd) q, Iterable<double> targets, double startJd,
      {bool backward = false,
      required double stepDays,
      double toleranceDays = 1e-7,
      int maxSteps = AngleSearch.maxSteps,
      double? maxDays,
      double? maxSpeed,
      double slack = 0}) {
    final ts = targets.toList();
    if (ts.isEmpty) throw ArgumentError.value(targets, 'targets', 'must not be empty');
    final q0 = q(startJd);
    for (final t in ts) {
      if (norm360(q0 - t) == 0) return (startJd, t);
    }
    for (final hit in _hits(q, ts, startJd, q0,
        backward: backward,
        days: maxDays,
        stepDays: stepDays,
        toleranceDays: toleranceDays,
        maxSteps: maxSteps,
        maxSpeed: maxSpeed,
        slack: slack)) {
      return hit;
    }
    throw CrossingNotFound('target ${ts.join(', ')} not reached within ${maxDays == null ? '$maxSteps steps' : '$maxDays days'} from $startJd');
  }

  /// Every (moment, target) at which [q] crosses one of [targets] between
  /// [from] and [to], in time order.
  static List<(double, double)> all(double Function(double jd) q, Iterable<double> targets, double from, double to,
      {required double stepDays, double toleranceDays = 1e-6, double? maxSpeed, double slack = 0}) {
    final ts = targets.toList();
    if (ts.isEmpty || !(to > from)) return [];
    return _hits(q, ts, from, q(from),
            days: to - from, stepDays: stepDays, toleranceDays: toleranceDays, maxSpeed: maxSpeed, slack: slack)
        .toList();
  }

  static Iterable<(double, double)> _hits(double Function(double) q, List<double> targets, double start, double q0,
      {bool backward = false,
      double? days,
      required double stepDays,
      required double toleranceDays,
      int? maxSteps,
      double? maxSpeed,
      required double slack}) sync* {
    if (!(stepDays > 0)) throw ArgumentError.value(stepDays, 'stepDays', 'must be positive');
    if (!(toleranceDays > 0)) throw ArgumentError.value(toleranceDays, 'toleranceDays', 'must be positive');
    if (maxSpeed != null && !(maxSpeed > 0)) throw ArgumentError.value(maxSpeed, 'maxSpeed', 'must be positive');
    final dir = backward ? -1.0 : 1.0;
    // Days since the start, in the direction of the search.
    double g(double t) => q(start + dir * t);
    double nearest(double x) => targets.fold(360, (m, t) => math.min(m, _signed(x - t).abs()));

    var a = 0.0, qa = q0, da = nearest(q0);
    double? last; // the movement in the step before
    for (var i = 0; (maxSteps == null || i < maxSteps) && (days == null || a < days); i++) {
      if (maxSpeed != null) {
        final free = (da - slack) / maxSpeed * 0.999;
        if (free > stepDays) {
          a += free;
          if (days != null && a >= days) return;
          qa = g(a);
          da = nearest(qa);
          last = null;
          continue;
        }
      }
      final b = days == null ? a + stepDays : math.min(a + stepDays, days);
      final qb = g(b), db = nearest(qb), moved = _signed(qb - qa).abs();
      // Beyond its ends, a step reaches at most a fraction of these movements.
      final turns = last == null || math.min(da, db) <= 4 * (moved + last) ? _turns(g, a, b) : const <double>[];
      var u = a, qu = qa;
      for (final v in [...turns, b]) {
        final qv = v == b ? qb : g(v);
        final met = <(double, double)>[];
        for (final t in targets) {
          final su = _signed(qu - t), sv = _signed(qv - t);
          // A real crossing changes sign with a small jump (not a 180° wrap).
          if ((su < 0) != (sv < 0) && (su - sv).abs() < 180) met.add((su.abs(), t));
        }
        if (met.length > 1) met.sort((x, y) => x.$1.compareTo(y.$1));
        for (final (_, t) in met) {
          yield (_refine((jd) => _signed(q(jd) - t), start + dir * u, start + dir * v, toleranceDays), t);
        }
        u = v;
        qu = qv;
      }
      a = b;
      qa = qb;
      da = db;
      last = moved;
    }
  }

  /// Where [g] turns back inside [a, b], without looking outside.
  static List<double> _turns(double Function(double) g, double a, double b) {
    final h = (b - a) / 32;
    double slope(double t) {
      if (t - h < a) return -_signed(g(t + 2 * h) - g(t)) + 4 * _signed(g(t + h) - g(t));
      if (t + h > b) return _signed(g(t - 2 * h) - g(t)) - 4 * _signed(g(t - h) - g(t));
      return _signed(g(t + h) - g(t - h));
    }

    return [for (final z in _zeros(slope, a, slope(a), b, slope(b), (b - a) * 1e-7)) z.$1];
  }

  /// The zeros of a smooth [f] in [a, b], and whether it rises there. Two
  /// zeros close together are found where a parabola through the ends and the
  /// middle comes near zero.
  static List<(double, bool)> _zeros(double Function(double) f, double a, double fa, double b, double fb, double tol) {
    final m = (a + b) / 2, fm = f(m);
    (double, bool) zero(double lo, double flo, double hi, double fhi) => (_refine(f, lo, hi, tol), flo < 0);
    final out = [
      if ((fa < 0) != (fm < 0)) zero(a, fa, m, fm),
      if ((fm < 0) != (fb < 0)) zero(m, fm, b, fb),
    ];
    if (out.isNotEmpty) return out;

    final bend = (fa + fb) / 2 - fm, tilt = (fb - fa) / 2;
    final sign = fm < 0 ? -1.0 : 1.0;
    if (sign * bend <= 0 || tilt.abs() >= 2 * bend.abs()) return out; // no dip towards zero inside
    if (sign * (fm - tilt * tilt / (4 * bend)) > 0.3 * fm.abs()) return out; // not deep enough
    const golden = 0.6180339887498949;
    var lo = a, hi = b;
    var x = hi - golden * (hi - lo), y = lo + golden * (hi - lo);
    var fx = sign * f(x), fy = sign * f(y);
    while (hi - lo > tol) {
      if (fx < 0) return [zero(a, fa, x, sign * fx), zero(x, sign * fx, b, fb)];
      if (fy < 0) return [zero(a, fa, y, sign * fy), zero(y, sign * fy, b, fb)];
      if (fx < fy) {
        hi = y;
        y = x;
        fy = fx;
        x = hi - golden * (hi - lo);
        if (x <= lo || x >= y) break;
        fx = sign * f(x);
      } else {
        lo = x;
        x = y;
        fx = fy;
        y = lo + golden * (hi - lo);
        if (y >= hi || y <= x) break;
        fy = sign * f(y);
      }
    }
    return out;
  }

  /// Linear interpolation inside [a, b], then bisection until the bracket is
  /// narrower than [tol] (or cannot be halved any more).
  static double _refine(double Function(double) s, double a, double b, double tol) {
    var lo = a, hi = b;
    var slo = s(lo), shi = s(hi);
    if (shi == 0) return hi;
    if (slo != shi) {
      final x = lo + (hi - lo) * (slo / (slo - shi));
      if ((x - lo) * (x - hi) < 0) {
        final sx = s(x);
        if (sx == 0) return x;
        if ((sx < 0) == (slo < 0)) {
          lo = x;
          slo = sx;
        } else {
          hi = x;
          shi = sx;
        }
      }
    }
    while ((hi - lo).abs() > tol) {
      final mid = (lo + hi) / 2;
      if (mid == lo || mid == hi) break;
      final sm = s(mid);
      if (sm == 0) return mid;
      if ((sm < 0) == (slo < 0)) {
        lo = mid;
        slo = sm;
      } else {
        hi = mid;
      }
    }
    return (lo + hi) / 2;
  }
}

/// Crossings of bodies. Moments are TT Julian days, as for `calc`.
extension Crossings on Ephemeris {
  /// When [body] next reaches [longitude] (degrees) from [jdEt], or last did
  /// when [backward]. [flags] as for `calc`: with `sidereal`, the longitude
  /// is sidereal; with `equatorial`, it is a right ascension.
  ///
  /// For the Sun and the Moon this is `swe_solcross` and `swe_mooncross`. A
  /// body that turns back near [longitude] meets it once before its station
  /// and once after; both are found.
  double crossing(int body, double longitude, double jdEt, int flags, {bool backward = false}) {
    final f = flags & ~_shape;
    final m = SearchMotion.of(body, f);
    return AngleSearch.next((jd) => calc(jd, body, f).longitude, longitude, jdEt,
        backward: backward,
        stepDays: m.stepDays,
        maxSpeed: m.maxSpeed,
        slack: m.slack,
        toleranceDays: 1e-8,
        // The slowest planet needs 248 years to come round.
        maxSteps: math.max(100000, 100000 ~/ m.stepDays));
  }

  /// Every time [body] passes one of [longitudes] between [from] and [to]
  /// (TT), in time order, and whether it was moving backward (retrograde).
  /// [flags] as for [crossing].
  List<({double jdEt, double longitude, bool retrograde})> crossings(
      int body, Iterable<double> longitudes, double from, double to, int flags) {
    final f = flags & ~_shape;
    final m = SearchMotion.of(body, f);
    return [
      for (final (jd, x) in AngleSearch.all((jd) => calc(jd, body, f).longitude, longitudes, from, to,
          stepDays: m.stepDays, maxSpeed: m.maxSpeed, slack: m.slack, toleranceDays: 1e-8))
        (jdEt: jd, longitude: x, retrograde: calc(jd, body, f | SeFlag.speed).longitudeSpeed < 0),
    ];
  }

  /// When [body] next stands still from [jdEt], or last did when [backward]:
  /// the moment its longitude speed is zero. `retrograde` tells which way it
  /// goes afterwards. [flags] as for `calc`; with `equatorial`, the station is
  /// in right ascension.
  ///
  /// To go from one station to the next, start a little past the last one.
  /// Throws [CrossingNotFound] for what never turns back: the Sun, the Moon
  /// and their mean node and apogee.
  ({double jdEt, double longitude, bool retrograde}) station(int body, double jdEt, int flags,
      {bool backward = false}) {
    // Mars, the slowest to turn again, needs a little over two years.
    const limit = 2000.0;
    for (final s in _stations(body, jdEt, limit, flags, backward: backward)) {
      return s;
    }
    throw CrossingNotFound('body $body does not turn back within $limit days of $jdEt');
  }

  /// Every [station] of [body] between [from] and [to] (TT), in time order.
  List<({double jdEt, double longitude, bool retrograde})> stations(int body, double from, double to, int flags) =>
      _stations(body, from, to - from, flags).toList();

  Iterable<({double jdEt, double longitude, bool retrograde})> _stations(int body, double start, double days, int flags,
      {bool backward = false}) sync* {
    final f = flags & ~_shape;
    final dir = backward ? -1.0 : 1.0;
    double speed(double t) => calc(start + dir * t, body, f | SeFlag.speed).longitudeSpeed;
    final step = SearchMotion.of(body, f).stepDays;
    var a = 0.0, va = speed(0);
    while (a < days) {
      final b = math.min(a + step, days), vb = speed(b);
      for (final (t, rising) in AngleSearch._zeros(speed, a, va, b, vb, 1e-8)) {
        final jd = start + dir * t;
        yield (jdEt: jd, longitude: calc(jd, body, f).longitude, retrograde: rising == backward);
      }
      a = b;
      va = vb;
    }
  }

  /// Flags that change the form of a result and not the place.
  static const int _shape = SeFlag.speed | SeFlag.radians | SeFlag.xyz;

  /// When [body], seen from the Sun, next reaches [longitude] from [jdEt], or
  /// last did when [backward] (`swe_helio_cross`). [flags] as for [crossing].
  double helioCrossing(int body, double longitude, double jdEt, int flags, {bool backward = false}) {
    if (body == SeBody.sun || body < 0 || body >= 10 && body <= 13 || body == 21 || body == 22) {
      throw EphemerisException('body $body has no orbit about the Sun');
    }
    final f = flags & ~(_shape | SeFlag.baryctr | SeFlag.topoctr) | SeFlag.helctr;
    double g(double jd) => norm360(calc(jd, body, f).longitude - longitude);
    var a = jdEt, ga = g(a);
    if (ga == 0) return a;
    for (var i = 0; i < AngleSearch.maxSteps; i++) {
      // About 20° on, but less where a long orbit falls towards the Sun.
      final c = calc(a, body, f | SeFlag.speed);
      final step = math.min(20 / c.longitudeSpeed.abs(), 0.3 * c.distance / c.distanceSpeed.abs());
      final b = backward ? a - step : a + step, gb = g(b);
      if (gb == 0 || ga > 240 && gb < 120 || ga < 120 && gb > 240) {
        return AngleSearch._refine((jd) => _signed(calc(jd, body, f).longitude - longitude), a, b, 1e-8);
      }
      a = b;
      ga = gb;
    }
    throw CrossingNotFound('body $body did not reach $longitude from $jdEt');
  }

  /// When the Moon next crosses the ecliptic from [jdEt] (last did, when
  /// [backward]), its longitude there, and whether it was going north
  /// (ascending node). `swe_mooncross_node`.
  ({double jdEt, double longitude, bool ascending}) moonNodeCrossing(double jdEt, int flags, {bool backward = false}) {
    if (flags & SeFlag.equatorial != 0) throw ArgumentError('moonNodeCrossing needs ecliptic coordinates');
    final f = flags & ~_shape;
    double lat(double jd) => calc(jd, 1, f).latitude;
    final step = backward ? -1.0 : 1.0;
    var a = jdEt, la = lat(a);
    for (var i = 0; i < 40; i++) {
      final b = a + step, lb = lat(b);
      if ((la < 0) != (lb < 0)) {
        final t = AngleSearch._refine(lat, a, b, 1e-8);
        return (jdEt: t, longitude: calc(t, 1, f).longitude, ascending: (la < 0) != backward);
      }
      a = b;
      la = lb;
    }
    throw CrossingNotFound('the Moon did not cross the ecliptic within 40 days of $jdEt');
  }
}
