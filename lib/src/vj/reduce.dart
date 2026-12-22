// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Apparent places from the compact ephemeris: light time, light deflection,
/// aberration, precession (Vondrák 2011, with ICRS frame bias) and nutation
/// (IAU 2000A). Models from ERFA (see erfa.dart).
library;

import 'dart:math' as math;

import '../vje.dart';
import 'erfa.dart';

/// km per astronomical unit (IAU 2012).
const double auKm = 149597870.7;

/// Speed of light in AU per day.
const double cAuPerDay = 299792.458 * 86400 / auKm;

/// Bodies the reducer can place. Earth is the observer.
enum VjTarget { sun, moon, mercury, venus, mars, jupiter, saturn, uranus, neptune, pluto, earth }

/// Which corrections to apply.
final class Corrections {
  const Corrections({
    this.lightTime = true,
    this.deflection = true,
    this.aberration = true,
    this.nutation = true,
    this.frame = Frame.eclipticOfDate,
  });

  final bool lightTime, deflection, aberration, nutation;
  final Frame frame;
}

enum Frame {
  /// ICRS (J2000 equator, no precession or nutation).
  icrs,

  /// Equator and equinox of date.
  equatorOfDate,

  /// Ecliptic and equinox of date.
  eclipticOfDate,
}

/// Spherical place: longitude (or RA) and latitude (or Dec) in degrees,
/// distance in AU.
typedef Place = ({double lon, double lat, double dist});

/// Quantities shared by every body at one instant.
final class _Frame {
  _Frame(this.tdb, this.earthPos, this.earthVel, this.sun, this.pb, this.epsA, this.dpsi, this.deps);

  final double tdb;
  final Vec3 earthPos, earthVel, sun;
  final Mat3 pb;
  final double epsA, dpsi, deps;
}

final class Reducer {
  Reducer(this.store);

  final VjeStore store;
  final Map<double, _Frame> _frames = {};

  _Frame _frame(double jdTt) {
    final f = _frames[jdTt];
    if (f != null) return f;
    if (_frames.length > 16) _frames.clear();
    final tdb = jdTt + dtdbFast(jdTt) / 86400;
    final e = barycentric(VjTarget.earth, tdb);
    final epj = julianEpoch(jdTt);
    final (dpsi, deps) = nutation(jdTt);
    return _frames[jdTt] = _Frame(tdb, e.pos, e.vel, barycentric(VjTarget.sun, tdb).pos, ltpb(epj), ltpObliquity(epj), dpsi, deps);
  }

  static VjeBody _body(VjTarget t) => switch (t) {
        VjTarget.sun => VjeBody.sun,
        VjTarget.mercury => VjeBody.mercury,
        VjTarget.venus => VjeBody.venus,
        VjTarget.mars => VjeBody.mars,
        VjTarget.jupiter => VjeBody.jupiter,
        VjTarget.saturn => VjeBody.saturn,
        VjTarget.uranus => VjeBody.uranus,
        VjTarget.neptune => VjeBody.neptune,
        VjTarget.pluto => VjeBody.pluto,
        _ => throw ArgumentError(t),
      };

  /// Barycentric position (AU) and velocity (AU/day) at TDB [jd].
  ({Vec3 pos, Vec3 vel}) barycentric(VjTarget t, double jd) {
    if (t == VjTarget.earth || t == VjTarget.moon) {
      final emb = store.state(VjeBody.emb, jd), m = store.state(VjeBody.moon, jd);
      final k = 1 / (1 + store.emrat(jd));
      final earthPos = [for (var i = 0; i < 3; i++) (emb.pos[i] - m.pos[i] * k) / auKm];
      final earthVel = [for (var i = 0; i < 3; i++) (emb.vel[i] - m.vel[i] * k) / auKm];
      if (t == VjTarget.earth) return (pos: earthPos, vel: earthVel);
      return (
        pos: [for (var i = 0; i < 3; i++) earthPos[i] + m.pos[i] / auKm],
        vel: [for (var i = 0; i < 3; i++) earthVel[i] + m.vel[i] / auKm],
      );
    }
    final s = store.state(_body(t), jd);
    return (pos: [for (final v in s.pos) v / auKm], vel: [for (final v in s.vel) v / auKm]);
  }

  /// Geometric geocentric Moon (ICRS) at TT [jdTt]: position (AU) and the
  /// velocity (AU/day) of the same polynomials, exact where segments join.
  ({Vec3 pos, Vec3 vel}) geocentricMoon(double jdTt) {
    final m = store.state(VjeBody.moon, _frame(jdTt).tdb);
    return (pos: [for (final v in m.pos) v / auKm], vel: [for (final v in m.vel) v / auKm]);
  }

  /// Geocentric (or topocentric, with [observer]: ICRS offset from the
  /// geocentre in AU, and its velocity in AU/day) place of [t] at TT [jdTt].
  Place place(VjTarget t, double jdTt, Corrections c, {Vec3? observer, Vec3? observerVel}) {
    final v = vector(t, jdTt, c, observer: observer, observerVel: observerVel);
    final r = mod(v);
    final lon = math.atan2(v[1], v[0]) * 180 / math.pi;
    return (lon: lon < 0 ? lon + 360 : lon, lat: math.asin(v[2] / r) * 180 / math.pi, dist: r);
  }

  /// The apparent vector (AU) in the requested frame.
  Vec3 vector(VjTarget t, double jdTt, Corrections c, {Vec3? observer, Vec3? observerVel}) {
    final fr = _frame(jdTt);
    final tdb = fr.tdb;
    final obs = [for (var i = 0; i < 3; i++) fr.earthPos[i] + (observer?[i] ?? 0)];
    final obsVel = [for (var i = 0; i < 3; i++) fr.earthVel[i] + (observerVel?[i] ?? 0)];
    final sun = fr.sun;

    // Light time.
    var tau = 0.0;
    var p = barycentric(t, tdb).pos;
    var g = [for (var i = 0; i < 3; i++) p[i] - obs[i]];
    if (c.lightTime) {
      for (var k = 0; k < 3; k++) {
        tau = mod(g) / cAuPerDay;
        p = barycentric(t, tdb - tau).pos;
        g = [for (var i = 0; i < 3; i++) p[i] - obs[i]];
      }
    }
    final dist = mod(g);
    var u = unit(g);

    // Deflection by the Sun (not for the Sun itself).
    if (c.deflection && t != VjTarget.sun) {
      final sunAtEmit = c.lightTime ? barycentric(VjTarget.sun, tdb - tau).pos : sun;
      final q = unit([for (var i = 0; i < 3; i++) p[i] - sunAtEmit[i]]);
      final eh = [for (var i = 0; i < 3; i++) obs[i] - sun[i]];
      final em = mod(eh);
      u = unit(ld(1.0, u, q, unit(eh), em, 1e-6));
    }

    // Aberration.
    if (c.aberration) {
      final vv = [for (final x in obsVel) x / cAuPerDay];
      final s = mod([for (var i = 0; i < 3; i++) obs[i] - sun[i]]);
      u = ab(u, vv, s, math.sqrt(1 - dot(vv, vv)));
    }

    return _toFrame([for (final x in u) x * dist], jdTt, c);
  }

  /// Apparent vector (AU) of a star whose barycentric position at TT
  /// [jdTt] is [starBary]: annual parallax, deflection by the Sun
  /// (eraLdsun), aberration, frame. Light time is already in the catalogue.
  Vec3 starVector(Vec3 starBary, double jdTt, Corrections c, {Vec3? observer, Vec3? observerVel}) {
    final fr = _frame(jdTt);
    final obs = [for (var i = 0; i < 3; i++) fr.earthPos[i] + (observer?[i] ?? 0)];
    final obsVel = [for (var i = 0; i < 3; i++) fr.earthVel[i] + (observerVel?[i] ?? 0)];
    final sun = fr.sun;
    final g = [for (var i = 0; i < 3; i++) starBary[i] - obs[i]];
    final dist = mod(g);
    var u = unit(g);
    final eh = [for (var i = 0; i < 3; i++) obs[i] - sun[i]];
    if (c.deflection) u = unit(ldsun(u, unit(eh), mod(eh)));
    if (c.aberration) {
      final vv = [for (final x in obsVel) x / cAuPerDay];
      u = ab(u, vv, mod(eh), math.sqrt(1 - dot(vv, vv)));
    }
    return _toFrame([for (final x in u) x * dist], jdTt, c);
  }

  Vec3 _toFrame(Vec3 v, double jdTt, Corrections c) {
    var out = v;
    if (c.frame == Frame.icrs) return out;
    final fr = _frame(jdTt);
    out = mxv(fr.pb, out);
    final epsA = fr.epsA;
    var eps = epsA;
    if (c.nutation) {
      out = mxv(nutationMatrix(epsA, fr.dpsi, fr.deps), out);
      eps = epsA + fr.deps;
    }
    if (c.frame == Frame.eclipticOfDate) out = mxv(rx(eps), out);
    return out;
  }

  /// Nutation matrix, mean → true equator of date (eraNumat).
  static Mat3 nutationMatrix(double epsA, double dpsi, double deps) =>
      mxm(rx(-(epsA + deps)), mxm(rz(-dpsi), rx(epsA)));
}
