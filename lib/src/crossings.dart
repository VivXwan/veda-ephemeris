// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// When an angle reaches a value: a search over any function of time, and
/// ready-made searches for bodies (solar and lunar returns, sign entries,
/// the Moon's node crossings).
library;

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

/// Searches over an angle given as a function of time (degrees, any wrap):
/// a longitude, an elongation, the sum of two longitudes, …
abstract final class AngleSearch {
  /// Steps after which [next] gives up.
  static const int maxSteps = 4000;

  /// The first moment from [startJd] at which [q] equals [target], going
  /// forward, or backward when [backward]. Works through retrograde motion.
  ///
  /// It steps by [stepDays] until the angle passes the target, then narrows
  /// that step down to [toleranceDays]. The angle must move less than 120°
  /// in a step; two crossings inside one step (around a station) are missed.
  static double next(double Function(double jd) q, double target, double startJd,
      {bool backward = false, required double stepDays, double toleranceDays = 1e-7}) {
    if (!(stepDays > 0)) throw ArgumentError.value(stepDays, 'stepDays', 'must be positive');
    if (!(toleranceDays > 0)) throw ArgumentError.value(toleranceDays, 'toleranceDays', 'must be positive');
    final step = backward ? -stepDays : stepDays;
    double g(double jd) => norm360(q(jd) - target);

    var a = startJd;
    var ga = g(a);
    if (ga == 0) return a;
    for (var i = 0; i < maxSteps; i++) {
      final b = a + step;
      final gb = g(b);
      final wrapped = (ga > 240 && gb < 120) || (ga < 120 && gb > 240);
      if (wrapped || gb == 0) return _refine((jd) => _signed(q(jd) - target), a, b, toleranceDays);
      a = b;
      ga = gb;
    }
    throw CrossingNotFound('target $target not reached within $maxSteps steps from $startJd');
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

  /// Every (moment, target) at which [q] crosses one of [targets] between
  /// [from] and [to], sampling every [stepDays]. In time order from step to
  /// step; within one step, in the order of [targets].
  static List<(double, double)> all(double Function(double jd) q, Iterable<double> targets, double from, double to,
      {required double stepDays, double toleranceDays = 1e-6}) {
    if (!(stepDays > 0)) throw ArgumentError.value(stepDays, 'stepDays', 'must be positive');
    if (!(toleranceDays > 0)) throw ArgumentError.value(toleranceDays, 'toleranceDays', 'must be positive');
    final out = <(double, double)>[];
    final ts = targets.toList();
    var a = from;
    var qa = q(a);
    while (a < to) {
      final b = a + stepDays > to ? to : a + stepDays;
      final qb = q(b);
      for (final t in ts) {
        final da = _signed(qa - t), db = _signed(qb - t);
        // A real crossing changes sign with a small jump (not a 180° wrap).
        if ((da < 0) != (db < 0) && (da - db).abs() < 90) {
          var lo = a, hi = b, slo = da;
          while (hi - lo > toleranceDays) {
            final mid = (lo + hi) / 2;
            if (mid == lo || mid == hi) break;
            final sm = _signed(q(mid) - t);
            if ((sm < 0) == (slo < 0)) {
              lo = mid;
              slo = sm;
            } else {
              hi = mid;
            }
          }
          out.add(((lo + hi) / 2, t));
        }
      }
      a = b;
      qa = qb;
    }
    return out;
  }
}

/// Crossings of bodies. Moments are TT Julian days, as for `calc`.
extension Crossings on Ephemeris {
  /// When [body] next reaches [longitude] (degrees) from [jdEt], or last did
  /// when [backward]. [flags] as for `calc`: with `sidereal`, the longitude
  /// is sidereal; with `equatorial`, it is a right ascension.
  ///
  /// For the Sun and the Moon this is `swe_solcross` and `swe_mooncross`. A
  /// planet that turns within a day of [longitude] can touch it twice
  /// between two samples, and that pair is missed.
  double crossing(int body, double longitude, double jdEt, int flags, {bool backward = false}) {
    final f = flags & ~SeFlag.speed;
    return AngleSearch.next((jd) => calc(jd, body, f).longitude, longitude, jdEt,
        backward: backward, stepDays: body == 0 ? 10 : 1, toleranceDays: 1e-8);
  }

  /// When the Moon next crosses the ecliptic from [jdEt] (last did, when
  /// [backward]), its longitude there, and whether it was going north
  /// (ascending node). `swe_mooncross_node`.
  ({double jdEt, double longitude, bool ascending}) moonNodeCrossing(double jdEt, int flags, {bool backward = false}) {
    if (flags & SeFlag.equatorial != 0) throw ArgumentError('moonNodeCrossing needs ecliptic coordinates');
    final f = flags & ~SeFlag.speed;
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
