// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Ports of routines from the ERFA library (the BSD-licensed derivative of
// the IAU SOFA library), translated to Dart. Each function names its ERFA
// original.
//
// ERFA: Copyright (C) 2013-2021, NumFOCUS Foundation. All rights reserved.
// Derived, with permission, from the IAU SOFA library. Redistribution and
// use permitted under the BSD 3-clause licence in third_party/erfa/LICENSE.
// This file is not SOFA software and is not endorsed by the IAU SOFA Board.

/// IAU/IERS models used by the pure-Dart ephemeris.
library;

import 'dart:math' as math;

import 'erfa_tables.dart';

const double das2r = math.pi / (180 * 3600);
const double dd2r = math.pi / 180;
const double d2pi = 2 * math.pi;
const double dj00 = 2451545.0;
const double djc = 36525.0;
const double djm = 365250.0;
const double turnas = 1296000.0;

/// Schwarzschild radius of the Sun (AU): 2 × GM☉ / c² (ERFA_SRS).
const double srs = 1.97412574336e-8;

typedef Vec3 = List<double>;
typedef Mat3 = List<List<double>>;

double dot(Vec3 a, Vec3 b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
Vec3 cross(Vec3 a, Vec3 b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
double mod(Vec3 a) => math.sqrt(dot(a, a));
Vec3 unit(Vec3 a) {
  final m = mod(a);
  return [a[0] / m, a[1] / m, a[2] / m];
}

Vec3 mxv(Mat3 m, Vec3 v) => [for (final r in m) r[0] * v[0] + r[1] * v[1] + r[2] * v[2]];
Mat3 mxm(Mat3 a, Mat3 b) => [
      for (var i = 0; i < 3; i++) [for (var j = 0; j < 3; j++) a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j]],
    ];

/// Rotation about x by [phi] (ERFA eraRx convention: the frame rotates).
Mat3 rx(double phi) {
  final s = math.sin(phi), c = math.cos(phi);
  return [
    [1.0, 0.0, 0.0],
    [0.0, c, s],
    [0.0, -s, c],
  ];
}

/// Rotation about z by [psi] (eraRz convention).
Mat3 rz(double psi) {
  final s = math.sin(psi), c = math.cos(psi);
  return [
    [c, s, 0.0],
    [-s, c, 0.0],
    [0.0, 0.0, 1.0],
  ];
}

double _fmod(double a, double b) => a - b * (a / b).truncateToDouble();

/// Normalise to [0, 2π) (eraAnp).
double anp(double a) {
  var w = _fmod(a, d2pi);
  if (w < 0) w += d2pi;
  return w;
}

// ----------------------------------------------------- fundamental arguments

/// Julian centuries of TT since J2000.
double centuries(double jdTt) => (jdTt - dj00) / djc;

double fal03(double t) =>
    _fmod(485868.249036 + t * (1717915923.2178 + t * (31.8792 + t * (0.051635 + t * (-0.00024470)))), turnas) * das2r;
double falp03(double t) =>
    _fmod(1287104.793048 + t * (129596581.0481 + t * (-0.5532 + t * (0.000136 + t * (-0.00001149)))), turnas) * das2r;
double faf03(double t) =>
    _fmod(335779.526232 + t * (1739527262.8478 + t * (-12.7512 + t * (-0.001037 + t * 0.00000417))), turnas) * das2r;
double fad03(double t) =>
    _fmod(1072260.703692 + t * (1602961601.2090 + t * (-6.3706 + t * (0.006593 + t * (-0.00003169)))), turnas) * das2r;
double faom03(double t) =>
    _fmod(450160.398036 + t * (-6962890.5431 + t * (7.4722 + t * (0.007702 + t * (-0.00005939)))), turnas) * das2r;
double fame03(double t) => _fmod(4.402608842 + 2608.7903141574 * t, d2pi);
double fave03(double t) => _fmod(3.176146697 + 1021.3285546211 * t, d2pi);
double fae03(double t) => _fmod(1.753470314 + 628.3075849991 * t, d2pi);
double fama03(double t) => _fmod(6.203480913 + 334.0612426700 * t, d2pi);
double faju03(double t) => _fmod(0.599546497 + 52.9690962641 * t, d2pi);
double fasa03(double t) => _fmod(0.874016757 + 21.3299104960 * t, d2pi);
double faur03(double t) => _fmod(5.481293872 + 7.4781598567 * t, d2pi);
double fapa03(double t) => (0.024381750 + 0.00000538691 * t) * t;

// ------------------------------------------------------------------ nutation

/// IAU 2000A nutation (eraNut00a): (Δψ, Δε) in radians at TT [jdTt].
(double, double) nut00a(double jdTt) {
  final t = centuries(jdTt);
  const u2r = das2r / 1e7;

  // Luni-solar.
  final el = fal03(t);
  final elp = _fmod(1287104.79305 + t * (129596581.0481 + t * (-0.5532 + t * (0.000136 + t * (-0.00001149)))), turnas) * das2r;
  final f = faf03(t);
  final d = _fmod(1072260.70369 + t * (1602961601.2090 + t * (-6.3706 + t * (0.006593 + t * (-0.00003169)))), turnas) * das2r;
  final om = faom03(t);
  var dp = 0.0, de = 0.0;
  const ls = nut00aLuniSolar;
  for (var i = ls.length ~/ 11 - 1; i >= 0; i--) {
    final o = i * 11;
    final arg = _fmod(ls[o] * el + ls[o + 1] * elp + ls[o + 2] * f + ls[o + 3] * d + ls[o + 4] * om, d2pi);
    final s = math.sin(arg), c = math.cos(arg);
    dp += (ls[o + 5] + ls[o + 6] * t) * s + ls[o + 7] * c;
    de += (ls[o + 8] + ls[o + 9] * t) * c + ls[o + 10] * s;
  }
  final dpsils = dp * u2r, depsls = de * u2r;

  // Planetary.
  final al = _fmod(2.35555598 + 8328.6914269554 * t, d2pi);
  final af = _fmod(1.627905234 + 8433.466158131 * t, d2pi);
  final ad = _fmod(5.198466741 + 7771.3771468121 * t, d2pi);
  final aom = _fmod(2.18243920 - 33.757045 * t, d2pi);
  final apa = fapa03(t);
  final alme = fame03(t), alve = fave03(t), alea = fae03(t), alma = fama03(t);
  final alju = faju03(t), alsa = fasa03(t), alur = faur03(t);
  final alne = _fmod(5.321159000 + 3.8127774000 * t, d2pi);
  dp = 0.0;
  de = 0.0;
  const pl = nut00aPlanetary;
  for (var i = pl.length ~/ 17 - 1; i >= 0; i--) {
    final o = i * 17;
    final arg = _fmod(
        pl[o] * al + pl[o + 1] * af + pl[o + 2] * ad + pl[o + 3] * aom + pl[o + 4] * alme + pl[o + 5] * alve +
            pl[o + 6] * alea + pl[o + 7] * alma + pl[o + 8] * alju + pl[o + 9] * alsa + pl[o + 10] * alur +
            pl[o + 11] * alne + pl[o + 12] * apa,
        d2pi);
    final s = math.sin(arg), c = math.cos(arg);
    dp += pl[o + 13] * s + pl[o + 14] * c;
    de += pl[o + 15] * s + pl[o + 16] * c;
  }
  return (dpsils + dp * u2r, depsls + de * u2r);
}

/// IAU 2000B nutation (eraNut00b): 77 luni-solar terms and fixed
/// planetary offsets; within 1 mas of IAU 2000A (1995–2050). (Δψ, Δε) rad.
(double, double) nut00b(double jdTt) {
  final t = centuries(jdTt);
  const u2r = das2r / 1e7;
  const dmas2r = das2r / 1000;
  final el = _fmod(485868.249036 + 1717915923.2178 * t, turnas) * das2r;
  final elp = _fmod(1287104.79305 + 129596581.0481 * t, turnas) * das2r;
  final f = _fmod(335779.526232 + 1739527262.8478 * t, turnas) * das2r;
  final d = _fmod(1072260.70369 + 1602961601.2090 * t, turnas) * das2r;
  final om = _fmod(450160.398036 + -6962890.5431 * t, turnas) * das2r;
  var dp = 0.0, de = 0.0;
  const x = nut00bLuniSolar;
  for (var i = x.length ~/ 11 - 1; i >= 0; i--) {
    final o = i * 11;
    final arg = _fmod(x[o] * el + x[o + 1] * elp + x[o + 2] * f + x[o + 3] * d + x[o + 4] * om, d2pi);
    final s = math.sin(arg), c = math.cos(arg);
    dp += (x[o + 5] + x[o + 6] * t) * s + x[o + 7] * c;
    de += (x[o + 8] + x[o + 9] * t) * c + x[o + 10] * s;
  }
  return (dp * u2r - 0.135 * dmas2r, de * u2r + 0.388 * dmas2r);
}

/// The nutation model in use (IAU 2000B by default; see [nutationModel]).
(double, double) nutation(double jdTt) => nutationModel == NutationModel.iau2000a ? nut00a(jdTt) : nut00b(jdTt);

enum NutationModel { iau2000a, iau2000b }

/// IAU 2000B: 1 mas of 2000A, 17 times faster; as used by Swiss Ephemeris.
NutationModel nutationModel = NutationModel.iau2000b;

/// Complementary terms of the equation of the equinoxes (eraEect00), rad.
double eect00(double jdTt) {
  final t = centuries(jdTt);
  final fa = [fal03(t), falp03(t), faf03(t), fad03(t), faom03(t), fave03(t), fae03(t), fapa03(t)];
  double sum(List<double> tab) {
    var s = 0.0;
    for (var i = tab.length ~/ 10 - 1; i >= 0; i--) {
      final o = i * 10;
      var a = 0.0;
      for (var j = 0; j < 8; j++) {
        a += tab[o + j] * fa[j];
      }
      s += tab[o + 8] * math.sin(a) + tab[o + 9] * math.cos(a);
    }
    return s;
  }

  return (sum(eect00T0) + sum(eect00T1) * t) * das2r;
}

// ------------------------------------------------------------- time scales

/// TDB − TT in seconds at the geocentre (eraDtdb with u = v = 0: the
/// Fairhead & Bretagnon series and the JPL-mass adjustment).
double dtdb(double jdTt) {
  final t = (jdTt - dj00) / djm;
  const fh = fairheadTdb;
  double band(int from, int to) {
    var w = 0.0;
    for (var j = to; j >= from; j--) {
      w += fh[3 * j] * math.sin(fh[3 * j + 1] * t + fh[3 * j + 2]);
    }
    return w;
  }

  final w0 = band(0, 473), w1 = band(474, 678), w2 = band(679, 763), w3 = band(764, 783), w4 = band(784, 786);
  final wf = t * (t * (t * (t * w4 + w3) + w2) + w1) + w0;
  final wj = 0.00065e-6 * math.sin(6069.776754 * t + 4.021194) +
      0.00033e-6 * math.sin(213.299095 * t + 5.543132) -
      0.00196e-6 * math.sin(6208.294251 * t + 5.696701) -
      0.00173e-6 * math.sin(74.781599 * t + 2.435900) +
      0.03638e-6 * t * t;
  return wf + wj;
}

/// TDB − TT (s), two-term approximation (Kaplan 2005, USNO Circular 179,
/// eq. 2.6): within ~30 µs of [dtdb], a few centimetres on the Moon.
double dtdbFast(double jdTt) {
  final g = (357.53 + 0.98560028 * (jdTt - dj00)) * dd2r;
  return 0.001657 * math.sin(g) + 0.000014 * math.sin(2 * g);
}

/// Earth rotation angle (eraEra00), radians, at UT1 [jdUt].
double era00(double jdUt) {
  final t = jdUt - dj00;
  final f = _fmod(jdUt, 1.0);
  return anp(d2pi * (f + 0.7790572732640 + 0.00273781191135448 * t));
}

/// Greenwich mean sidereal time, IAU 2006 (eraGmst06), radians.
double gmst06(double jdUt, double jdTt) {
  final t = centuries(jdTt);
  return anp(era00(jdUt) +
      (0.014506 + (4612.156534 + (1.3915817 + (-0.00000044 + (-0.000029956 + (-0.0000000368) * t) * t) * t) * t) * t) *
          das2r);
}

/// Equation of the origins (eraEors) from the NPB matrix [rnpb] and the
/// CIO locator [s]: ERA − EO is the apparent sidereal time.
double eors(Mat3 rnpb, double s) {
  final x = rnpb[2][0];
  final ax = x / (1.0 + rnpb[2][2]);
  final xs = 1.0 - ax * x, ys = -ax * rnpb[2][1], zs = -x;
  final p = rnpb[0][0] * xs + rnpb[0][1] * ys + rnpb[0][2] * zs;
  final q = rnpb[1][0] * xs + rnpb[1][1] * ys + rnpb[1][2] * zs;
  return (p != 0 || q != 0) ? s - math.atan2(q, p) : s;
}

/// CIO locator s, to ~1 mas: −XY/2 plus the leading polynomial of the IAU
/// 2006 series (IERS Conventions 2010, eq. 5.16 terms 94 and 3808.65 µas).
double cioLocator(Mat3 rnpb, double jdTt) {
  final t = centuries(jdTt);
  return -rnpb[2][0] * rnpb[2][1] / 2 + (94e-6 + 3808.65e-6 * t) * das2r;
}

// --------------------------------------------------- long-term precession

/// Equator pole vector, mean equator of the Julian epoch [epj], in the
/// J2000 frame (eraLtpequ; Vondrák, Capitaine & Wallace 2011).
Vec3 ltpequ(double epj) {
  const xypol = [
    [5453.282155, 0.4252841, -0.00037173, -0.000000152],
    [-73750.930350, -0.7675452, -0.00018725, 0.000000231],
  ];
  const xyper = [
    [256.75, -819.940624, 75004.344875, 81491.287984, 1558.515853],
    [708.15, -8444.676815, 624.033993, 787.163481, 7774.939698],
    [274.20, 2600.009459, 1251.136893, 1251.296102, -2219.534038],
    [241.45, 2755.175630, -1102.212834, -1257.950837, -2523.969396],
    [2309.00, -167.659835, -2660.664980, -2966.799730, 247.850422],
    [492.20, 871.855056, 699.291817, 639.744522, -846.485643],
    [396.10, 44.769698, 153.167220, 131.600209, -1393.124055],
    [288.90, -512.313065, -950.865637, -445.040117, 368.526116],
    [231.10, -819.415595, 499.754645, 584.522874, 749.045012],
    [1610.00, -538.071099, -145.188210, -89.756563, 444.704518],
    [620.00, -189.793622, 558.116553, 524.429630, 235.934465],
    [157.87, -402.922932, -23.923029, -13.549067, 374.049623],
    [220.30, 179.516345, -165.405086, -210.157124, -171.330180],
    [1200.00, -9.814756, 9.344131, -44.919798, -22.899655],
  ];
  final t = (epj - 2000.0) / 100.0;
  var x = 0.0, y = 0.0;
  final w0 = d2pi * t;
  for (final p in xyper) {
    final a = w0 / p[0];
    final s = math.sin(a), c = math.cos(a);
    x += c * p[1] + s * p[3];
    y += c * p[2] + s * p[4];
  }
  var w = 1.0;
  for (var i = 0; i < 4; i++) {
    x += xypol[0][i] * w;
    y += xypol[1][i] * w;
    w *= t;
  }
  x *= das2r;
  y *= das2r;
  final z = 1.0 - x * x - y * y;
  return [x, y, z < 0 ? 0.0 : math.sqrt(z)];
}

/// Ecliptic pole vector, mean ecliptic of the Julian epoch [epj], in the
/// J2000 frame (eraLtpecl; Vondrák, Capitaine & Wallace 2011).
Vec3 ltpecl(double epj) {
  const eps0 = 84381.406 * das2r;
  const pqpol = [
    [5851.607687, -0.1189000, -0.00028913, 0.000000101],
    [-1600.886300, 1.1689818, -0.00000020, -0.000000437],
  ];
  const pqper = [
    [708.15, -5486.751211, -684.661560, 667.666730, -5523.863691],
    [2309.00, -17.127623, 2446.283880, -2354.886252, -549.747450],
    [1620.00, -617.517403, 399.671049, -428.152441, -310.998056],
    [492.20, 413.442940, -356.652376, 376.202861, 421.535876],
    [1183.00, 78.614193, -186.387003, 184.778874, -36.776172],
    [622.00, -180.732815, -316.800070, 335.321713, -145.278396],
    [882.00, -87.676083, 198.296701, -185.138669, -34.744450],
    [547.00, 46.140315, 101.135679, -120.972830, 22.885731],
  ];
  final t = (epj - 2000.0) / 100.0;
  var p = 0.0, q = 0.0;
  final w0 = d2pi * t;
  for (final r in pqper) {
    final a = w0 / r[0];
    final s = math.sin(a), c = math.cos(a);
    p += c * r[1] + s * r[3];
    q += c * r[2] + s * r[4];
  }
  var w = 1.0;
  for (var i = 0; i < 4; i++) {
    p += pqpol[0][i] * w;
    q += pqpol[1][i] * w;
    w *= t;
  }
  p *= das2r;
  q *= das2r;
  var z = 1.0 - p * p - q * q;
  z = z < 0 ? 0.0 : math.sqrt(z);
  final s = math.sin(eps0), c = math.cos(eps0);
  return [p, -q * c - z * s, -q * s + z * c];
}

/// Long-term precession matrix, J2000 mean → mean of date (eraLtp).
Mat3 ltp(double epj) {
  final peqr = ltpequ(epj), pecl = ltpecl(epj);
  final eqx = unit(cross(peqr, pecl));
  final v = cross(peqr, eqx);
  return [eqx, v, peqr];
}

/// As [ltp], including the ICRS frame bias (eraLtpb): ICRS → mean of date.
Mat3 ltpb(double epj) {
  const dx = -0.016617 * das2r, de = -0.0068192 * das2r, dr = -0.0146 * das2r;
  final rp = ltp(epj);
  return [
    for (var i = 0; i < 3; i++)
      [
        rp[i][0] - rp[i][1] * dr + rp[i][2] * dx,
        rp[i][0] * dr + rp[i][1] + rp[i][2] * de,
        -rp[i][0] * dx - rp[i][1] * de + rp[i][2],
      ],
  ];
}

/// Mean obliquity of the long-term ecliptic: the angle between the equator
/// and ecliptic poles of [epj].
double ltpObliquity(double epj) {
  final a = ltpequ(epj), b = ltpecl(epj);
  return math.atan2(mod(cross(a, b)), dot(a, b));
}

/// Julian epoch of a TT Julian day.
double julianEpoch(double jdTt) => 2000.0 + (jdTt - dj00) / 365.25;

// ------------------------------------------------- aberration, deflection

/// Stellar aberration (eraAb). [pnat] natural direction (unit), [v]
/// observer barycentric velocity in units of c, [s] Sun–observer distance
/// (AU), [bm1] = √(1 − |v|²).
Vec3 ab(Vec3 pnat, Vec3 v, double s, double bm1) {
  final pdv = dot(pnat, v);
  final w1 = 1.0 + pdv / (1.0 + bm1);
  final w2 = srs / s;
  final p = [for (var i = 0; i < 3; i++) pnat[i] * bm1 + w1 * v[i] + w2 * (v[i] - pdv * pnat[i])];
  return unit(p);
}

/// Light deflection by one body (eraLd). [bm] mass (solar masses), [p]
/// direction observer → source, [q] direction body → source, [e] direction
/// body → observer, [em] distance body → observer (AU), [dlim] limiter.
Vec3 ld(double bm, Vec3 p, Vec3 q, Vec3 e, double em, double dlim) {
  final qpe = [q[0] + e[0], q[1] + e[1], q[2] + e[2]];
  final qdqpe = dot(q, qpe);
  final w = bm * srs / em / math.max(qdqpe, dlim);
  final peq = cross(p, cross(e, q));
  return [for (var i = 0; i < 3; i++) p[i] + w * peq[i]];
}

/// Deflection of starlight by the Sun (eraLdsun).
Vec3 ldsun(Vec3 p, Vec3 e, double em) {
  var em2 = em * em;
  if (em2 < 1.0) em2 = 1.0;
  return ld(1.0, p, p, e, em, 1e-6 / em2);
}

// ---------------------------------------------------------------- geodesy

/// Geocentric position (m) of a geodetic location on an ellipsoid
/// (eraGd2gce). [elong], [phi] radians, [height] metres.
Vec3 gd2gce(double a, double f, double elong, double phi, double height) {
  final sp = math.sin(phi), cp = math.cos(phi);
  final w = (1.0 - f) * (1.0 - f);
  final d = cp * cp + w * sp * sp;
  final ac = a / math.sqrt(d), as = w * ac;
  final r = (ac + height) * cp;
  return [r * math.cos(elong), r * math.sin(elong), (as + height) * sp];
}

/// WGS84 ellipsoid (eraEform 1).
const double wgs84A = 6378137.0, wgs84F = 1 / 298.257223563;
