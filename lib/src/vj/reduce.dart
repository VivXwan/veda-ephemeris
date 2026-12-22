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
    this.bias = true,
  });

  final bool lightTime, deflection, aberration, nutation;
  final Frame frame;

  /// Whether the ICRS → J2000 frame bias is applied (up to 0.02″).
  final bool bias;
}

enum Frame {
  /// ICRS (J2000 equator, no precession or nutation).
  icrs,

  /// Equator and equinox of date.
  equatorOfDate,

  /// Ecliptic and equinox of date.
  eclipticOfDate,

  /// Mean equator and equinox of J2000.0.
  equatorJ2000,

  /// Mean ecliptic and equinox of J2000.0.
  eclipticJ2000,
}

/// Barycentric state (AU, AU/day) of a body as a function of TDB.
typedef StateAt = ({Vec3 pos, Vec3 vel}) Function(double jdTdb);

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
  /// Recent frames, by their source.
  final Map<int, Map<double, _Frame>> _frames = {};

  _Frame _frame(double jdTt) {
    final frames = _frames[store.sourceAt(jdTt)] ??= {};
    final f = frames[jdTt];
    if (f != null) return f;
    if (frames.length > 16) frames.clear();
    final tdb = jdTt + dtdbFast(jdTt) / 86400;
    final e = barycentric(VjTarget.earth, tdb);
    final epj = julianEpoch(jdTt);
    final (dpsi, deps) = nutation(jdTt);
    return frames[jdTt] = _Frame(tdb, e.pos, e.vel, barycentric(VjTarget.sun, tdb).pos, ltpb(epj), ltpObliquity(epj), dpsi, deps);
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

  /// Barycentric state (AU, AU/day) of a body from the packs of small bodies.
  ({Vec3 pos, Vec3 vel}) smallBody(VjeBody body, double jd) {
    final s = store.state(body, jd);
    return (pos: [for (final v in s.pos) v / auKm], vel: [for (final v in s.vel) v / auKm]);
  }

  /// Barycentric state (AU, AU/day) of the Earth–Moon barycentre.
  ({Vec3 pos, Vec3 vel}) earthMoonBarycentre(double jd) {
    final s = store.state(VjeBody.emb, jd);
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
  Vec3 vector(VjTarget t, double jdTt, Corrections c, {Vec3? observer, Vec3? observerVel}) =>
      vectorOf((jd) => barycentric(t, jd), jdTt, c, isSun: t == VjTarget.sun, observer: observer, observerVel: observerVel);

  /// The apparent vector (AU) of the body moving as [target], in the
  /// requested frame, seen from the geocentre plus [observer] (ICRS, AU), or
  /// from the body moving as [center].
  Vec3 vectorOf(StateAt target, double jdTt, Corrections c,
      {bool isSun = false, StateAt? center, Vec3? observer, Vec3? observerVel}) {
    final fr = _frame(jdTt);
    final tdb = fr.tdb;
    final from = center?.call(tdb);
    final obs = from?.pos ?? [for (var i = 0; i < 3; i++) fr.earthPos[i] + (observer?[i] ?? 0)];
    final obsVel = from?.vel ?? [for (var i = 0; i < 3; i++) fr.earthVel[i] + (observerVel?[i] ?? 0)];
    final sun = fr.sun;

    // Light time.
    var tau = 0.0;
    var p = target(tdb).pos;
    var g = [for (var i = 0; i < 3; i++) p[i] - obs[i]];
    if (c.lightTime) {
      for (var k = 0; k < 3; k++) {
        tau = mod(g) / cAuPerDay;
        p = target(tdb - tau).pos;
        g = [for (var i = 0; i < 3; i++) p[i] - obs[i]];
      }
    }
    return _corrected(g, p, tau, isSun, obs, obsVel, sun, tdb, jdTt, c);
  }

  /// Deflection, aberration and frame for a point at barycentric [p], seen
  /// from [obs] along [g] with light time [tau].
  Vec3 _corrected(Vec3 g, Vec3 p, double tau, bool isSun, Vec3 obs, Vec3 obsVel, Vec3 sun, double tdb, double jdTt,
      Corrections c) {
    final dist = mod(g);
    if (dist == 0) return [0.0, 0.0, 0.0];
    var u = unit(g);

    // Deflection by the Sun (not for the Sun itself).
    if (c.deflection && !isSun) {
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

    return toFrame([for (final x in u) x * dist], jdTt, c);
  }

  /// The vector to a point fixed at [bary] (barycentric, AU, ICRS) at TT
  /// [jdTt], as seen from the geocentre plus [observer]: no light time.
  Vec3 pointVector(Vec3 bary, double jdTt, Corrections c, {Vec3? observer, Vec3? observerVel}) {
    final fr = _frame(jdTt);
    final obs = [for (var i = 0; i < 3; i++) fr.earthPos[i] + (observer?[i] ?? 0)];
    final obsVel = [for (var i = 0; i < 3; i++) fr.earthVel[i] + (observerVel?[i] ?? 0)];
    final g = [for (var i = 0; i < 3; i++) bary[i] - obs[i]];
    return _corrected(g, bary, 0, false, obs, obsVel, fr.sun, fr.tdb, jdTt, c);
  }

  /// TDB for TT [jdTt].
  double tdbOf(double jdTt) => _frame(jdTt).tdb;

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
    return toFrame([for (final x in u) x * dist], jdTt, c);
  }

  /// Frame bias, ICRS → mean equator and equinox of J2000.0.
  static final Mat3 biasMatrix = mxm(ltpb(2000.0), _transpose(ltp(2000.0)));

  static Mat3 _transpose(Mat3 m) => [
        for (var i = 0; i < 3; i++) [m[0][i], m[1][i], m[2][i]],
      ];

  /// Mean obliquity of J2000.0 (IAU 2006), radians.
  static const double obliquityJ2000 = 84381.406 * das2r;

  /// An ICRS vector in the frame [c] asks for.
  Vec3 toFrame(Vec3 v, double jdTt, Corrections c) {
    var out = v;
    if (c.frame == Frame.icrs) return out;
    if (c.frame == Frame.equatorJ2000 || c.frame == Frame.eclipticJ2000) {
      if (c.bias) out = mxv(biasMatrix, out);
      return c.frame == Frame.eclipticJ2000 ? mxv(rx(obliquityJ2000), out) : out;
    }
    final fr = _frame(jdTt);
    out = mxv(c.bias ? fr.pb : ltp(julianEpoch(jdTt)), out);
    final epsA = fr.epsA;
    var eps = epsA;
    if (c.nutation) {
      out = mxv(nutationMatrix(epsA, fr.dpsi, fr.deps), out);
      eps = epsA + fr.deps;
    }
    if (c.frame == Frame.eclipticOfDate) out = mxv(rx(eps), out);
    return out;
  }

  /// The inverse of [toFrame].
  Vec3 fromFrame(Vec3 v, double jdTt, Corrections c) {
    final m = [
      for (var i = 0; i < 3; i++) toFrame([for (var k = 0; k < 3; k++) k == i ? 1.0 : 0.0], jdTt, c),
    ];
    return mxv(m, v);
  }

  /// Nutation matrix, mean → true equator of date (eraNumat).
  static Mat3 nutationMatrix(double epsA, double dpsi, double deps) =>
      mxm(rx(-(epsA + deps)), mxm(rz(-dpsi), rx(epsA)));
}
