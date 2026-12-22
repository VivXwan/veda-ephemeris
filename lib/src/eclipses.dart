// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Solar and lunar eclipses, and occultations of planets and stars by the
/// Moon: when, where, and as seen from a place.
///
/// The Moon's shadow is treated as two cones (umbra and penumbra) around the
/// line from the body through the Moon, meeting the WGS84 ellipsoid without
/// approximation. For a star the cones are one cylinder.
library;

import 'dart:math' as math;

import 'ephemeris.dart';
import 'phenomena.dart' show bodyRadiusKm;
import 'saros.dart';

const double _d2r = math.pi / 180;
const double _au = 149597870.7;
const double _ea = 6378.137, _eb = 6356.752314245; // WGS84, km
const double _pi2 = 2 * math.pi;

/// The Moon's radius for eclipses: k = 0.2725076 equatorial radii of the
/// Earth (IAU 1982), the mean limb with its mountains.
const double eclipseMoonRadiusKm = 0.2725076 * _ea;

/// Bits describing an eclipse or occultation; the values of `SE_ECL_…`.
abstract final class Ecl {
  static const int central = 1;
  static const int nonCentral = 2;
  static const int total = 4;
  static const int annular = 8;
  static const int partial = 16;

  /// Annular at the ends of its path and total in the middle.
  static const int hybrid = 32;
  static const int penumbral = 64;

  /// Local events: something is above the horizon, and which moments are.
  static const int visible = 128;
  static const int maxVisible = 256;
  static const int partialBeginVisible = 512;
  static const int totalBeginVisible = 1024;
  static const int totalEndVisible = 2048;
  static const int partialEndVisible = 4096;
  static const int penumbralBeginVisible = 8192;
  static const int penumbralEndVisible = 16384;

  /// Occultations: the beginning or the end is in daylight.
  static const int beginInDaylight = 8192;
  static const int endInDaylight = 16384;
}

/// A solar eclipse or an occultation for the Earth as a whole. Times are UT
/// Julian days; those of a phase that does not happen are null.
final class GlobalEclipse {
  const GlobalEclipse(
      {required this.kind,
      required this.maximum,
      required this.gamma,
      required this.apparentNoon,
      required this.begin,
      required this.end,
      this.coreBegin,
      this.coreEnd,
      this.centreLineBegin,
      this.centreLineEnd,
      this.becomesTotal,
      this.becomesAnnular});

  /// [Ecl] bits.
  final int kind;

  /// When the shadow's axis passes nearest the Earth's centre.
  final double maximum;

  /// That least distance in equatorial radii, positive to the north.
  final double gamma;

  /// When Moon and body have the same right ascension.
  final double apparentNoon;

  /// First and last touch of the penumbra (a star's or planet's occultation:
  /// the first and last place that sees one).
  final double begin, end;

  /// First and last touch of the umbra (total or annular phase).
  final double? coreBegin, coreEnd;
  final double? centreLineBegin, centreLineEnd;

  /// For a hybrid eclipse: the turns from annular to total and back.
  final double? becomesTotal, becomesAnnular;
}

/// What an eclipse or occultation looks like from one place at one time.
final class EclipseAspect {
  const EclipseAspect(
      {required this.kind,
      required this.magnitude,
      required this.ratio,
      required this.obscuration,
      required this.coreShadowKm,
      required this.azimuth,
      required this.altitude,
      required this.apparentAltitude,
      required this.separation,
      required this.saros});

  /// [Ecl] bits; 0 if the discs do not touch.
  final int kind;

  /// Share of the body's diameter that is covered (over 1 in totality).
  final double magnitude;

  /// The Moon's apparent diameter over the body's; infinite for a star.
  final double ratio;

  /// The magnitude as NASA's tables give it: [ratio] in a total or annular
  /// phase, else [magnitude].
  double get tabulatedMagnitude => kind & (Ecl.total | Ecl.annular) != 0 ? ratio : magnitude;

  /// Share of the disc's area that is covered, 0–1.
  final double obscuration;

  /// Diameter of the core shadow at the place: negative where it is total,
  /// positive where it is annular (as `swe_sol_eclipse_how`).
  final double coreShadowKm;

  /// Of the body: azimuth from the south, westwards; true and refracted
  /// altitude (degrees).
  final double azimuth, altitude, apparentAltitude;

  /// Between the centres (degrees).
  final double separation;

  /// Saros series and member of a solar eclipse.
  final Saros? saros;
}

/// Where on Earth an eclipse is central, or greatest, at one time.
final class EclipsePlace {
  const EclipsePlace(
      {required this.lon, required this.lat, required this.aspect, this.umbraNorth, this.umbraSouth, this.penumbraNorth, this.penumbraSouth});

  /// Degrees, east and north positive.
  final double lon, lat;
  final EclipseAspect aspect;

  /// The points at this moment on the northern and southern limits of the
  /// core shadow's path and of the penumbra; null where a limit is off the
  /// Earth or beyond the sunrise or sunset line.
  final ({double lon, double lat})? umbraNorth, umbraSouth, penumbraNorth, penumbraSouth;
}

/// A solar eclipse or an occultation as seen from one place (UT Julian days).
final class LocalEclipse {
  const LocalEclipse(
      {required this.kind,
      required this.maximum,
      required this.firstContact,
      this.secondContact,
      this.thirdContact,
      required this.fourthContact,
      this.rise,
      this.set,
      required this.aspect});

  final int kind;

  /// The greatest phase; if it is below the horizon, the rise or set that is
  /// nearest to it.
  final double maximum;
  final double firstContact, fourthContact;
  final double? secondContact, thirdContact;

  /// Rise or set of the body during the event.
  final double? rise, set;

  /// The view at [maximum].
  final EclipseAspect aspect;
}

/// A lunar eclipse (UT Julian days).
final class LunarEclipse {
  const LunarEclipse(
      {required this.kind,
      required this.maximum,
      required this.penumbralBegin,
      required this.penumbralEnd,
      this.partialBegin,
      this.partialEnd,
      this.totalBegin,
      this.totalEnd,
      this.moonrise,
      this.moonset,
      required this.aspect});

  final int kind;
  final double maximum, penumbralBegin, penumbralEnd;
  final double? partialBegin, partialEnd, totalBegin, totalEnd;

  /// During the eclipse; only for a place.
  final double? moonrise, moonset;
  final LunarEclipseAspect aspect;
}

/// A lunar eclipse at one time.
final class LunarEclipseAspect {
  const LunarEclipseAspect(
      {required this.kind,
      required this.umbralMagnitude,
      required this.penumbralMagnitude,
      required this.separation,
      required this.saros,
      this.azimuth,
      this.altitude,
      this.apparentAltitude});

  /// [Ecl.total], [Ecl.partial], [Ecl.penumbral], or 0.
  final int kind;

  /// Share of the Moon's diameter inside the shadow; negative outside it.
  final double umbralMagnitude, penumbralMagnitude;

  /// Moon's centre from the shadow's (degrees).
  final double separation;
  final Saros? saros;

  /// Of the Moon at the place asked for.
  final double? azimuth, altitude, apparentAltitude;
}

typedef _V = List<double>;
double _dot(_V a, _V b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
double _len(_V a) => math.sqrt(_dot(a, a));
_V _sub(_V a, _V b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
_V _add(_V a, _V b, [double k = 1]) => [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]];
_V _mul(_V a, double k) => [a[0] * k, a[1] * k, a[2] * k];
_V _cross(_V a, _V b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
_V _unit(_V a) => _mul(a, 1 / _len(a));
double _angle(_V a, _V b) => math.atan2(_len(_cross(a, b)), _dot(a, b));

/// Greatest reach of the Earth's ellipsoid in the direction [n], and the
/// surface point there.
double _reach(_V n) => math.sqrt(_ea * _ea * (n[0] * n[0] + n[1] * n[1]) + _eb * _eb * n[2] * n[2]);
_V _reachPoint(_V n) {
  final h = _reach(n);
  return [_ea * _ea * n[0] / h, _ea * _ea * n[1] / h, _eb * _eb * n[2] / h];
}

double _smallest(double Function(double) f, double lo, double hi, double tolerance) {
  const g = 0.6180339887498949;
  var a = lo, b = hi, x = b - g * (b - a), y = a + g * (b - a), fx = f(x), fy = f(y);
  while (b - a > tolerance) {
    if (fx < fy) {
      (b, y, fy) = (y, x, fx);
      x = b - g * (b - a);
      fx = f(x);
    } else {
      (a, x, fx) = (x, y, fy);
      y = a + g * (b - a);
      fy = f(y);
    }
  }
  return (a + b) / 2;
}

double _root(double Function(double) f, double lo, double hi) {
  final below = f(lo) < 0;
  var a = lo, b = hi;
  while ((b - a).abs() > 1e-9) {
    final m = (a + b) / 2;
    (f(m) < 0) == below ? a = m : b = m;
  }
  return (a + b) / 2;
}

/// The Moon's shadow at one moment, in km on the true equator of date.
final class _Shadow {
  _Shadow(this.moon, this.body, this.radius) {
    final g = _sub(moon, body), length = _len(g);
    axis = _mul(g, 1 / length);
    final z = _dot(moon, axis);
    foot = _add(moon, axis, -z);
    final s1 = (radius + eclipseMoonRadiusKm) / length, s2 = (radius - eclipseMoonRadiusKm) / length;
    final star = radius == 0;
    tanPen = star ? 0 : s1 / math.sqrt(1 - s1 * s1);
    tanUmb = star ? 0 : s2 / math.sqrt(1 - s2 * s2);
    pen0 = (star ? eclipseMoonRadiusKm : eclipseMoonRadiusKm / math.sqrt(1 - s1 * s1)) - z * tanPen;
    umb0 = (star ? eclipseMoonRadiusKm : eclipseMoonRadiusKm / math.sqrt(1 - s2 * s2)) + z * tanUmb;
  }

  final _V moon, body;
  final double radius;

  /// Direction of the shadow, and the point of its axis nearest the geocentre.
  late final _V axis, foot;

  /// Radii in the plane through the geocentre, and how they change along the
  /// axis: the penumbra widens, the umbra narrows (below 0: annular).
  late final double pen0, umb0, tanPen, tanUmb;

  double umbraAt(_V p) => umb0 - _dot(p, axis) * tanUmb;
  double penumbraAt(_V p) => pen0 + _dot(p, axis) * tanPen;

  late final (_V, _V) _plane = () {
    final d = _len(foot);
    final u = d > 1 ? _mul(foot, 1 / d) : _unit(_cross(axis, const [0, 0, 1]));
    return (u, _cross(axis, u));
  }();

  /// How far a cone around the axis, [r0] wide at the geocentre and widening
  /// by [slope], stays clear of the Earth (km; negative: it touches), and the
  /// surface point nearest to it. For each side a plane that touches the cone
  /// is held against the ellipsoid; the best one counts.
  (double, _V) clearance(double r0, double slope) {
    final (u, v) = _plane;
    final c = 1 / math.sqrt(1 + slope * slope), s = slope * c;
    _V normal(double q) {
      final cq = math.cos(q) * c, sq = math.sin(q) * c;
      return [for (var i = 0; i < 3; i++) u[i] * cq + v[i] * sq + axis[i] * s];
    }

    final f0 = _len(foot);
    double gap(double q) => (f0 * math.cos(q) - r0) * c - _reach(normal(q));
    final q = _smallest((q) => -gap(q), -0.6, 0.6, 1e-8);
    return (gap(q), _reachPoint(normal(q)));
  }

  /// Clearance of the axis, the penumbra and the core shadow.
  double get axisClear => clearance(0, 0).$1;
  double get penumbraClear => clearance(pen0, tanPen).$1;
  double get coreClear => math.min(clearance(umb0, -tanUmb).$1, clearance(-umb0, tanUmb).$1);

  /// Where the axis first meets the ground; null if it misses the Earth.
  _V? get centre => hit(foot);

  /// Where a line along the axis through [q] first meets the ground.
  _V? hit(_V q) {
    const k = _ea / _eb;
    final o = [q[0], q[1], q[2] * k], d = [axis[0], axis[1], axis[2] * k];
    final a = _dot(d, d), b = _dot(o, d), c = _dot(o, o) - _ea * _ea;
    final w = b * b - a * c;
    if (w < 0) return null;
    return _add(q, axis, (-b - math.sqrt(w)) / a);
  }

  /// The place of greatest eclipse.
  _V get greatest => centre ?? clearance(0, 0).$2;
}

/// A place on the ground turned into the sky's frame.
_V _groundPoint(GeoPos g, double gast) {
  final f = g.lat * _d2r, l = (g.lon + gast) * _d2r, h = g.alt / 1000;
  const e2 = 1 - _eb * _eb / (_ea * _ea);
  final n = _ea / math.sqrt(1 - e2 * math.sin(f) * math.sin(f));
  return [(n + h) * math.cos(f) * math.cos(l), (n + h) * math.cos(f) * math.sin(l), (n * (1 - e2) + h) * math.sin(f)];
}

({double lon, double lat}) _geographic(_V p, double gast) {
  final lon = (math.atan2(p[1], p[0]) / _d2r - gast + 540) % 360 - 180;
  final lat = math.atan2(p[2] * _ea * _ea / (_eb * _eb), math.sqrt(p[0] * p[0] + p[1] * p[1])) / _d2r;
  return (lon: lon, lat: lat);
}

/// Share of a disc of radius [r] covered by one of radius [m] at distance [d].
double _covered(double r, double m, double d) {
  if (d >= r + m) return 0;
  if (r == 0 || d <= m - r) return 1;
  if (d <= r - m) return m * m / (r * r);
  final a = 2 * math.acos(((d * d + r * r - m * m) / (2 * d * r)).clamp(-1.0, 1.0));
  final b = 2 * math.acos(((d * d + m * m - r * r) / (2 * d * m)).clamp(-1.0, 1.0));
  return (r * r * (a - math.sin(a)) + m * m * (b - math.sin(b))) / (_pi2 * r * r);
}

/// The Moon against one body or star.
final class _Pair {
  _Pair(this.e, this.id, this.star, int flags)
      : flags = flags & (SeFlag.truePos | SeFlag.noAberr | SeFlag.noGDefl),
        radius = star != null ? 0 : bodyRadiusKm(id) {
    if (star == null && (id == SeBody.moon || id == SeBody.earth || radius == 0)) {
      throw EphemerisException('the Moon cannot cover body $id');
    }
  }

  final Ephemeris e;
  final int id;
  final String? star;
  final int flags;
  final double radius;

  bool get isSun => star == null && id == SeBody.sun;

  _V _km(CalcResult r) {
    final v = r.values, d = star != null ? 1e13 : v[2] * _au;
    final b = v[1] * _d2r, l = v[0] * _d2r;
    return [d * math.cos(b) * math.cos(l), d * math.cos(b) * math.sin(l), d * math.sin(b)];
  }

  CalcResult _place(double tt, int f) => star == null ? e.calc(tt, id, flags | f) : e.fixstar(star!, tt, flags | f);

  _Shadow shadow(double t) {
    final tt = t + e.deltaT(t);
    final m = e.calc(tt, SeBody.moon, flags | SeFlag.equatorial).values;
    final b = m[1] * _d2r, l = m[0] * _d2r, d = m[2] * _au;
    return _Shadow([d * math.cos(b) * math.cos(l), d * math.cos(b) * math.sin(l), d * math.sin(b)],
        _km(_place(tt, SeFlag.equatorial)), radius);
  }

  /// The conjunction in longitude near [t] (UT), and the body's latitude less
  /// the Moon's.
  (double, double) conjunctionNear(double t) {
    var x = t;
    var lat = 0.0;
    for (var i = 0; i < 12; i++) {
      final tt = x + e.deltaT(x);
      final b = _place(tt, 0).values, m = e.calc(tt, SeBody.moon, flags).values;
      final gap = (b[0] - m[0] + 540) % 360 - 180;
      lat = b[1] - m[1];
      x += gap / (isSun ? 12.19 : 13.18);
      if (gap.abs() < 1e-3) break;
    }
    return (x, lat);
  }

  /// Conjunctions one after another from [start], in the direction of time
  /// asked for, that may be eclipses.
  Iterable<(double, bool)> candidates(double start, bool backward) sync* {
    final way = backward ? -1 : 1;
    // From just behind the start; the caller drops what lies there.
    final tt = start + e.deltaT(start);
    final gap = (_place(tt, 0).values[0] - e.calc(tt, SeBody.moon, flags).values[0] + 720) % 360;
    final rate = isSun ? 12.19 : 13.18;
    var t = start + gap / rate; // the next one
    if (!backward) t -= 360 / rate;
    double? last;
    while (true) {
      final (x, lat) = conjunctionNear(t);
      if (last == null || (x - last).abs() > 10) {
        yield (x, lat.abs() < 1.9);
        last = x;
      }
      t = x + way * 360 / rate;
    }
  }

  /// When the axis passes nearest the geocentre, near the conjunction [t].
  double greatest(double t) {
    double d2(double x) {
      final f = shadow(x).foot;
      return _dot(f, f);
    }

    const h = 1e-3;
    double slope(double x) => d2(x + h) - d2(x - h);
    var lo = t - 0.25, hi = t + 0.25;
    while (hi - lo > 1e-8) {
      final m = (lo + hi) / 2;
      slope(m) < 0 ? lo = m : hi = m;
    }
    return (lo + hi) / 2;
  }

  /// Start and end of the time around [mid] in which [clear] is negative.
  (double, double)? phase(double mid, double Function(_Shadow) clear) {
    double f(double t) => clear(shadow(t));
    var m = mid;
    if (f(m) >= 0) {
      m = _smallest(f, mid - 0.03, mid + 0.03, 1e-6);
      if (f(m) >= 0) return null;
    }
    double edge(double way) {
      var a = m, b = m + way * 0.02;
      while (f(b) < 0) {
        a = b;
        b += way * 0.02;
      }
      return _root(f, a, b);
    }

    return (edge(-1), edge(1));
  }

  GlobalEclipse? global(double conjunction) {
    final max = greatest(conjunction), s = shadow(max);
    final all = phase(max, (s) => s.penumbraClear);
    if (all == null) return null;
    final core = phase(max, (s) => s.coreClear), line = phase(max, (s) => s.axisClear);
    var kind = line != null ? Ecl.central : Ecl.nonCentral;
    double? turnTotal, turnAnnular;
    if (core == null) {
      kind |= Ecl.partial;
    } else if (line == null) {
      kind |= s.umbraAt(s.greatest) > 0 ? Ecl.total : Ecl.annular;
    } else {
      // Along the centre line: the umbra reaches deepest near noon.
      double width(double t) {
        final x = shadow(t);
        return x.umbraAt(x.greatest);
      }

      final best = _smallest((t) => -width(t), line.$1, line.$2, 1e-5);
      final atBegin = width(line.$1), atEnd = width(line.$2);
      if (width(best) <= 0) {
        kind |= Ecl.annular;
      } else if (atBegin >= 0 && atEnd >= 0) {
        kind |= Ecl.total;
      } else {
        kind |= Ecl.hybrid;
        if (atBegin < 0) turnTotal = _root(width, line.$1, best);
        if (atEnd < 0) turnAnnular = _root(width, best, line.$2);
      }
    }
    double ra(double t) {
      final x = shadow(t);
      return (math.atan2(x.moon[1], x.moon[0]) - math.atan2(x.body[1], x.body[0]) + 3 * math.pi) % _pi2 - math.pi;
    }

    return GlobalEclipse(
      kind: kind,
      maximum: max,
      gamma: _len(s.foot) / _ea * s.foot[2].sign,
      apparentNoon: _root(ra, max - 0.3, max + 0.3),
      begin: all.$1,
      end: all.$2,
      coreBegin: core?.$1,
      coreEnd: core?.$2,
      centreLineBegin: line?.$1,
      centreLineEnd: line?.$2,
      becomesTotal: turnTotal,
      becomesAnnular: turnAnnular,
    );
  }

  /// Angle between the centres and the two discs' radii, seen from [p] (rad).
  (double, double, double) view(_Shadow s, _V p) {
    final m = _sub(s.moon, p), b = _sub(s.body, p);
    return (_angle(m, b), radius == 0 ? 0 : math.asin(radius / _len(b)), math.asin(eclipseMoonRadiusKm / _len(m)));
  }

  /// The view from [p], which is [geo] in the sky's frame.
  EclipseAspect aspect(double t, _Shadow s, _V p, GeoPos geo, {double pressure = 1013.25, double temperature = 15}) {
    final (d, rb, rm) = view(s, p);
    final kind = d >= rb + rm
        ? 0
        : d <= rm - rb
            ? Ecl.total
            : d <= rb - rm
                ? Ecl.annular
                : Ecl.partial;
    final b = _sub(s.body, p), r = _len(b);
    final ra = math.atan2(b[1], b[0]) / _d2r, dec = math.asin(b[2] / r) / _d2r;
    final a = e.azalt(t, 1, geo, pressure, temperature, (ra, dec, 1));
    return EclipseAspect(
      kind: kind,
      magnitude: rb == 0 ? (d < rm ? 1 : 0) : math.max(0, (rb + rm - d) / (2 * rb)),
      ratio: rb == 0 ? double.infinity : rm / rb,
      obscuration: _covered(rb, rm, d),
      coreShadowKm: -2 * s.umbraAt(p),
      azimuth: a.$1,
      altitude: a.$2,
      apparentAltitude: a.$3,
      separation: d / _d2r,
      saros: isSun && kind != 0 ? sarosOfSolar(t + e.deltaT(t)) : null,
    );
  }

  /// A point on the limit of the path of the cone of [radiusAt], on the side
  /// of the pole ([north]) or away from it: on the cone's edge, where the
  /// edge moves along itself over the ground.
  ({double lon, double lat})? limit(double t, double Function(_Shadow, _V) radiusAt, bool north) {
    const h = 1e-4;
    final s = shadow(t), g = e.siderealTime(t) * 15;
    final s1 = shadow(t - h), s2 = shadow(t + h);
    final (g1, g2) = (e.siderealTime(t - h) * 15, e.siderealTime(t + h) * 15);
    final centre = s.greatest;
    // Directions across the axis: north and east.
    final east = _unit(_cross(s.axis, const [0, 0, -1])), up = _unit(_cross(s.axis, east));
    final pole = up[2] > 0 ? up : _mul(up, -1);
    _V? edge(double q) {
      var r = radiusAt(s, centre).abs();
      _V? p;
      for (var i = 0; i < 8; i++) {
        p = s.hit(_add(_add(s.foot, pole, r * math.cos(q)), east, r * math.sin(q)));
        if (p == null) return null;
        r = radiusAt(s, p).abs();
      }
      return p;
    }

    // How fast the edge comes nearer to a fixed place there.
    double? motion(double q) {
      final p = edge(q);
      if (p == null) return null;
      final w = _geographic(p, g);
      double out(_Shadow x, double gast) {
        final o = _groundPoint((lon: w.lon, lat: w.lat, alt: 0), gast);
        final along = _dot(o, x.axis);
        return _len(_sub(o, _add(x.foot, x.axis, along))) - radiusAt(x, o).abs();
      }

      return out(s2, g2) - out(s1, g1);
    }

    const n = 72;
    ({double lon, double lat})? best;
    double? before = motion(0);
    for (var i = 1; i <= n; i++) {
      final q0 = _pi2 * (i - 1) / n, q1 = _pi2 * i / n, now = motion(q1);
      if (before != null && now != null && (before < 0) != (now < 0)) {
        var a = q0, b = q1;
        for (var k = 0; k < 40; k++) {
          final m = (a + b) / 2;
          final f = motion(m);
          if (f == null) break;
          (f < 0) == (before < 0) ? a = m : b = m;
        }
        final p = edge((a + b) / 2);
        // The shadow runs roughly eastwards: its two limits lie to either side.
        if (p != null && (math.cos((a + b) / 2) > 0) == north) best = _geographic(p, g);
      }
      before = now;
    }
    return best;
  }

  EclipsePlace? where(double t) {
    final s = shadow(t);
    if (s.penumbraClear >= 0) return null;
    final p = s.greatest, w = _geographic(p, e.siderealTime(t) * 15);
    final geo = (lon: w.lon, lat: w.lat, alt: 0.0);
    final a = aspect(t, s, p, geo);
    final central = s.centre != null;
    final whole = EclipseAspect(
        kind: a.kind | (central ? Ecl.central : Ecl.nonCentral),
        magnitude: a.magnitude,
        ratio: a.ratio,
        obscuration: a.obscuration,
        coreShadowKm: a.coreShadowKm,
        azimuth: a.azimuth,
        altitude: a.altitude,
        apparentAltitude: a.apparentAltitude,
        separation: a.separation,
        saros: a.saros);
    double umbra(_Shadow s, _V p) => s.umbraAt(p);
    double penumbra(_Shadow s, _V p) => s.penumbraAt(p);
    return EclipsePlace(
      lon: w.lon,
      lat: w.lat,
      aspect: whole,
      umbraNorth: central ? limit(t, umbra, true) : null,
      umbraSouth: central ? limit(t, umbra, false) : null,
      penumbraNorth: limit(t, penumbra, true),
      penumbraSouth: limit(t, penumbra, false),
    );
  }

  LocalEclipse? local(double conjunction, GeoPos geo, {required double pressure, required double temperature}) {
    (double, double, double) look(double t) => view(shadow(t), _groundPoint(geo, e.siderealTime(t) * 15));
    double sep(double t) => look(t).$1;
    double outer(double t) {
      final (d, rb, rm) = look(t);
      return d - rb - rm;
    }

    double inner(double t) {
      final (d, rb, rm) = look(t);
      return d - (rm - rb).abs();
    }

    // The Moon's parallax moves the least distance by some hours at most.
    var best = conjunction, least = double.infinity;
    for (var i = -15; i <= 15; i++) {
      final t = conjunction + i / 72, d = sep(t);
      if (d < least) (best, least) = (t, d);
    }
    final max = _smallest(sep, best - 1 / 72, best + 1 / 72, 1e-7);
    if (outer(max) >= 0) return null;
    double edge(double Function(double) f, double way) {
      var a = max, b = max + way / 100;
      while (f(b) < 0) {
        a = b;
        b += way / 100;
      }
      return _root(f, a, b);
    }

    final first = edge(outer, -1), fourth = edge(outer, 1);
    final core = inner(max) < 0;
    final second = core ? edge(inner, -1) : null, third = core ? edge(inner, 1) : null;

    EclipseAspect at(double t) =>
        aspect(t, shadow(t), _groundPoint(geo, e.siderealTime(t) * 15), geo, pressure: pressure, temperature: temperature);
    // Up as long as its upper limb is.
    bool up(double t) {
      final s = shadow(t), p = _groundPoint(geo, e.siderealTime(t) * 15);
      return e.refrac(aspect(t, s, p, geo, pressure: pressure, temperature: temperature).altitude + view(s, p).$2 / _d2r, pressure,
              temperature, SeConst.trueToApp) >
          0;
    }

    double? turn(int event) {
      final t = e.riseTrans(first, id, flags, event, geo, pressure: pressure, temperature: temperature, star: star);
      return t != null && t < fourth ? t : null;
    }

    final rise = turn(SeConst.calcRise), set = turn(SeConst.calcSet);
    final upFirst = up(first), upFourth = up(fourth), upMax = up(max);
    if (!upFirst && !upFourth && !upMax && rise == null && set == null) return null;
    var shown = max;
    if (!upMax) {
      final edges = [?rise, ?set]..sort((a, b) => (a - max).abs().compareTo((b - max).abs()));
      if (edges.isEmpty) return null;
      shown = edges.first;
    }
    final view0 = at(shown);
    var kind = (second != null && inner(shown) < 0 ? view0.kind : Ecl.partial) | Ecl.visible;
    if (upMax) kind |= Ecl.maxVisible;
    if (upFirst) kind |= Ecl.partialBeginVisible;
    if (upFourth) kind |= Ecl.partialEndVisible;
    if (second != null && up(second)) kind |= Ecl.totalBeginVisible;
    if (third != null && up(third)) kind |= Ecl.totalEndVisible;
    if (!isSun) {
      bool day(double t) {
        final s = e.calc(t + e.deltaT(t), SeBody.sun, SeFlag.equatorial).values;
        return e.azalt(t, 1, geo, pressure, temperature, (s[0], s[1], 1)).$3 > 0;
      }

      if (day(first)) kind |= Ecl.beginInDaylight;
      if (day(fourth)) kind |= Ecl.endInDaylight;
    }
    return LocalEclipse(
        kind: kind,
        maximum: shown,
        firstContact: first,
        secondContact: second,
        thirdContact: third,
        fourthContact: fourth,
        rise: rise,
        set: set,
        aspect: view0);
  }
}

/// Conjunctions looked at before a search gives up: some 80 years, over four
/// turns of the Moon's nodes.
const int _tries = 1100;

extension EclipsesOf on Ephemeris {
  /// The next solar eclipse anywhere on Earth after UT [jdUt], or the last
  /// one before it with [backward] (`swe_sol_eclipse_when_glob`).
  ///
  /// [types]: [Ecl] bits to accept, of the kind (total, annular, partial,
  /// hybrid) and of central or not; 0 for any.
  GlobalEclipse solarEclipse(double jdUt, {int types = 0, bool backward = false, int flags = 0}) =>
      lunarOccultation(jdUt, SeBody.sun, types: types, backward: backward, flags: flags)!;

  /// The next occultation of [body] or [star] by the Moon anywhere on Earth
  /// (`swe_lun_occult_when_glob`). Null if there is none within some 80
  /// years, as for a star far from the ecliptic; with [oneTry], null if the
  /// next conjunction is not an occultation.
  GlobalEclipse? lunarOccultation(double jdUt, int body, {String? star, int types = 0, bool backward = false, bool oneTry = false, int flags = 0}) {
    const kinds = Ecl.total | Ecl.annular | Ecl.partial | Ecl.hybrid, places = Ecl.central | Ecl.nonCentral;
    bool wanted(int k) => (types & kinds == 0 || types & kinds & k != 0) && (types & places == 0 || types & places & k != 0);
    final pair = _Pair(this, body, star, flags);
    if (star != null && _starLatitude(star, jdUt).abs() > 8) return null;
    var tries = 0;
    for (final (t, near) in pair.candidates(jdUt, backward)) {
      final behind = backward ? t > jdUt + 0.5 : t < jdUt - 0.5;
      if (behind) continue;
      if (near) {
        final g = pair.global(t);
        if (g != null && (backward ? g.maximum < jdUt : g.maximum > jdUt) && wanted(g.kind)) return g;
      }
      if (oneTry && (backward ? t < jdUt : t > jdUt) || ++tries > _tries) return null;
    }
    return null;
  }

  /// Ecliptic latitude of a star.
  double _starLatitude(String star, double jd) => fixstar(star, jd, 0).latitude;

  /// Where the solar eclipse at UT [jdUt] is central or greatest, and the
  /// limits of its shadow there; null if there is none
  /// (`swe_sol_eclipse_where`).
  EclipsePlace? solarEclipseWhere(double jdUt, {int flags = 0}) => occultationWhere(jdUt, SeBody.sun, flags: flags);

  /// The same for the occultation of [body] or [star]
  /// (`swe_lun_occult_where`).
  EclipsePlace? occultationWhere(double jdUt, int body, {String? star, int flags = 0}) => _Pair(this, body, star, flags).where(jdUt);

  /// The solar eclipse at UT [jdUt] from the place [geo]
  /// (`swe_sol_eclipse_how`). Its kind is 0 if the discs do not touch.
  EclipseAspect solarEclipseAspect(double jdUt, GeoPos geo, {double pressure = 1013.25, double temperature = 15, int flags = 0}) =>
      occultationAspect(jdUt, SeBody.sun, geo, pressure: pressure, temperature: temperature, flags: flags);

  /// The same for an occultation.
  EclipseAspect occultationAspect(double jdUt, int body, GeoPos geo,
      {String? star, double pressure = 1013.25, double temperature = 15, int flags = 0}) {
    final p = _Pair(this, body, star, flags);
    return p.aspect(jdUt, p.shadow(jdUt), _groundPoint(geo, siderealTime(jdUt) * 15), geo, pressure: pressure, temperature: temperature);
  }

  /// The next solar eclipse seen from [geo] (`swe_sol_eclipse_when_loc`).
  LocalEclipse? solarEclipseAt(double jdUt, GeoPos geo,
          {bool backward = false, double pressure = 1013.25, double temperature = 15, int flags = 0}) =>
      occultationAt(jdUt, SeBody.sun, geo, backward: backward, pressure: pressure, temperature: temperature, flags: flags);

  /// The next occultation of [body] or [star] seen from [geo], by night or by
  /// day (`swe_lun_occult_when_loc`).
  LocalEclipse? occultationAt(double jdUt, int body, GeoPos geo,
      {String? star, bool backward = false, bool oneTry = false, double pressure = 1013.25, double temperature = 15, int flags = 0}) {
    final pair = _Pair(this, body, star, flags);
    if (star != null && _starLatitude(star, jdUt).abs() > 8) return null;
    var tries = 0;
    for (final (t, near) in pair.candidates(jdUt, backward)) {
      if (backward ? t > jdUt + 0.5 : t < jdUt - 0.5) continue;
      if (near) {
        final l = pair.local(t, geo, pressure: pressure, temperature: temperature);
        if (l != null && (backward ? l.maximum < jdUt : l.maximum > jdUt)) return l;
      }
      if (oneTry && (backward ? t < jdUt : t > jdUt) || ++tries > _tries) return null;
    }
    return null;
  }

  /// The Moon in the Earth's shadow: its distance from the shadow's centre,
  /// its radius, and the radii of umbra and penumbra (rad).
  ///
  /// The air widens the shadow: Danjon's rule adds 1% to the Moon's parallax.
  (double, double, double, double) _inShadow(double t, int flags) {
    final tt = t + deltaT(t), f = (flags & (SeFlag.truePos | SeFlag.noAberr | SeFlag.noGDefl)) | SeFlag.equatorial | SeFlag.xyz;
    final m = calc(tt, SeBody.moon, f).values.sublist(0, 3), s = calc(tt, SeBody.sun, f).values.sublist(0, 3);
    final dm = _len(m) * _au, ds = _len(s) * _au;
    final pm = math.asin(_ea / dm), ps = math.asin(_ea / ds), rs = math.asin(bodyRadiusKm(0) / ds);
    return (_angle(m, _mul(s, -1)), math.asin(eclipseMoonRadiusKm / dm), 1.01 * pm + ps - rs, 1.01 * pm + ps + rs);
  }

  /// The lunar eclipse at UT [jdUt] (`swe_lun_eclipse_how`), with the Moon's
  /// place in the sky if [geo] is given.
  LunarEclipseAspect lunarEclipseAspect(double jdUt, {GeoPos? geo, double pressure = 1013.25, double temperature = 15, int flags = 0}) {
    final (d, rm, umbra, penumbra) = _inShadow(jdUt, flags);
    final u = (umbra + rm - d) / (2 * rm), p = (penumbra + rm - d) / (2 * rm);
    (double, double, double)? a;
    if (geo != null) a = _moonOver(jdUt, geo, pressure, temperature, flags);
    return LunarEclipseAspect(
      kind: u >= 1 ? Ecl.total : u > 0 ? Ecl.partial : p > 0 ? Ecl.penumbral : 0,
      umbralMagnitude: u,
      penumbralMagnitude: p,
      separation: d / _d2r,
      saros: p > 0 ? sarosOfLunar(jdUt + deltaT(jdUt)) : null,
      azimuth: a?.$1,
      altitude: a?.$2,
      apparentAltitude: a?.$3,
    );
  }

  (double, double, double) _moonOver(double t, GeoPos geo, double pressure, double temperature, int flags) {
    final v = calc(t + deltaT(t), SeBody.moon, (flags & SeFlag.truePos) | SeFlag.equatorial | SeFlag.xyz).values;
    final p = _sub(_mul(v.sublist(0, 3), _au), _groundPoint(geo, siderealTime(t) * 15));
    return azalt(t, 1, geo, pressure, temperature, (math.atan2(p[1], p[0]) / _d2r, math.asin(p[2] / _len(p)) / _d2r, 1));
  }

  LunarEclipse? _lunarNear(double full, int flags) {
    double sep(double t) => _inShadow(t, flags).$1;
    final max = _smallest(sep, full - 0.2, full + 0.2, 1e-7);
    double out(double t, int cone, int limb) {
      final (d, rm, u, p) = _inShadow(t, flags);
      return d - (cone == 0 ? p : u) - limb * rm;
    }

    (double, double)? phase(int cone, int limb) {
      double f(double t) => out(t, cone, limb);
      if (f(max) >= 0) return null;
      return (_root(f, max - 0.2, max), _root(f, max, max + 0.2));
    }

    final pen = phase(0, 1);
    if (pen == null) return null;
    final part = phase(1, 1), total = phase(1, -1), a = lunarEclipseAspect(max, flags: flags);
    return LunarEclipse(
        kind: a.kind,
        maximum: max,
        penumbralBegin: pen.$1,
        penumbralEnd: pen.$2,
        partialBegin: part?.$1,
        partialEnd: part?.$2,
        totalBegin: total?.$1,
        totalEnd: total?.$2,
        aspect: a);
  }

  Iterable<LunarEclipse> _lunarFrom(double jdUt, bool backward, int flags) sync* {
    final tt = jdUt + deltaT(jdUt);
    double gap(double tt) => (calc(tt, 0, flags).values[0] + 180 - calc(tt, 1, flags).values[0] + 720) % 360;
    final way = backward ? -1 : 1;
    var t = jdUt + gap(tt) / 12.19;
    if (!backward) t -= 29.53;
    for (var n = 0; n < _tries; n++) {
      for (var i = 0; i < 12; i++) {
        final g = (gap(t + deltaT(t)) + 180) % 360 - 180;
        t += g / 12.19;
        if (g.abs() < 1e-3) break;
      }
      if (calc(t + deltaT(t), 1, flags).values[1].abs() < 1.9) {
        final l = _lunarNear(t, flags);
        if (l != null && (backward ? l.maximum < jdUt : l.maximum > jdUt)) yield l;
      }
      t += way * 29.53;
    }
  }

  /// The next lunar eclipse after UT [jdUt], or the last one before it with
  /// [backward] (`swe_lun_eclipse_when`). [types]: [Ecl.total],
  /// [Ecl.partial], [Ecl.penumbral], or 0 for any.
  LunarEclipse lunarEclipse(double jdUt, {int types = 0, bool backward = false, int flags = 0}) =>
      _lunarFrom(jdUt, backward, flags).firstWhere((l) => types == 0 || types & l.kind != 0);

  /// The next lunar eclipse of which some part is seen from [geo]
  /// (`swe_lun_eclipse_when_loc`).
  LunarEclipse lunarEclipseAt(double jdUt, GeoPos geo,
      {bool backward = false, double pressure = 1013.25, double temperature = 15, int flags = 0}) {
    for (final l in _lunarFrom(jdUt, backward, flags)) {
      bool up(double? t) =>
          t != null && refrac(_moonOver(t, geo, pressure, temperature, flags).$2 + 0.26, pressure, temperature, SeConst.trueToApp) > 0;
      double? turn(int event) {
        final t = riseTrans(l.penumbralBegin, SeBody.moon, flags & SeFlag.truePos, event, geo,
            pressure: pressure, temperature: temperature);
        return t != null && t < l.penumbralEnd ? t : null;
      }

      final rise = turn(SeConst.calcRise), set = turn(SeConst.calcSet);
      final seen = [
        (l.maximum, Ecl.maxVisible),
        (l.partialBegin, Ecl.partialBeginVisible),
        (l.totalBegin, Ecl.totalBeginVisible),
        (l.totalEnd, Ecl.totalEndVisible),
        (l.partialEnd, Ecl.partialEndVisible),
        (l.penumbralBegin, Ecl.penumbralBeginVisible),
        (l.penumbralEnd, Ecl.penumbralEndVisible),
      ];
      var bits = 0;
      for (final (t, bit) in seen) {
        if (up(t)) bits |= bit;
      }
      if (bits == 0 && rise == null && set == null) continue;
      var shown = l.maximum;
      if (bits & Ecl.maxVisible == 0) {
        final edges = [?rise, ?set]..sort((a, b) => (a - shown).abs().compareTo((b - shown).abs()));
        if (edges.isNotEmpty) shown = edges.first;
      }
      final a = lunarEclipseAspect(shown, geo: geo, pressure: pressure, temperature: temperature, flags: flags);
      return LunarEclipse(
          kind: a.kind | Ecl.visible | bits,
          maximum: shown,
          penumbralBegin: l.penumbralBegin,
          penumbralEnd: l.penumbralEnd,
          partialBegin: l.partialBegin,
          partialEnd: l.partialEnd,
          totalBegin: l.totalBegin,
          totalEnd: l.totalEnd,
          moonrise: rise,
          moonset: set,
          aspect: a);
    }
    throw const EphemerisException('no lunar eclipse found');
  }
}
