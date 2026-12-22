// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// The pure-Dart ephemeris: JPL DE442/DE441 data (via `.vje` packs) and
/// IAU/IERS models (via ERFA ports), behind the engine's [Ephemeris]
/// interface. Where the interface follows Swiss Ephemeris conventions (flag
/// meanings, node definitions, sidereal output), the behaviour was fixed by
/// black-box comparison with its output, never from its source.
library;

import 'dart:math' as math;
import 'dart:typed_data';

import '../ephemeris.dart';
import '../horizon.dart' show findRiseTrans;
import '../spk.dart';
import '../vje.dart';
import 'ayanamsa_modes.dart';
import 'deltat.dart' as dt;
import 'erfa.dart';
import 'erfa.dart' as erfa show nutation;
import 'fictitious.dart';
import 'houses.dart';
import 'orbits.dart';
import 'reduce.dart';
import 'stars.dart';

/// Mean Earth–Moon distance in AU (shown as the mean node's distance).
const double meanMoonDistanceAu = 384400 / auKm;

/// Mean eccentricity of the lunar orbit.
const double meanLunarEccentricity = 0.054900489;

/// Mean inclination of the lunar orbit to the ecliptic (degrees).
const double meanLunarInclination = 5.1453964;

/// Distance of the mean lunar apogee in AU: a(1 + e).
const double meanApogeeDistanceAu = meanMoonDistanceAu * (1 + meanLunarEccentricity);

class VjEphemeris implements Ephemeris {
  VjEphemeris(this.store, {this.deltaTModel, this.stars});

  /// From raw asset bytes: the `.vje` packs and `stars.csv` (the app reads
  /// them from its bundle or from downloaded packs; this library never
  /// touches files).
  ///
  /// [formulas]: whether approximate formulas may stand in for packs.
  factory VjEphemeris.fromBytes(
      {required Iterable<Uint8List> packs, String? starsCsv, FormulaUse formulas = FormulaUse.never}) {
    final store = VjeStore(formulas: formulas);
    for (final p in packs) {
      store.add(VjePack(p));
    }
    return VjEphemeris(store, stars: starsCsv == null ? null : StarCatalogue.parse(starsCsv));
  }

  /// Without any data: everything by formula, approximate.
  factory VjEphemeris.fromFormulas({String? starsCsv}) =>
      VjEphemeris.fromBytes(packs: const [], starsCsv: starsCsv, formulas: FormulaUse.always);

  /// Whether places at TT [jdEt] come from formulas and are approximate:
  /// planets to about 1″, the Moon to a few, and what follows from them.
  bool isApproximate(double jdEt) => store.around(jdEt, () => store.usesFormulas(jdEt));

  /// [f] at [jdEt], with one source for all of it.
  T _at<T>(double jdEt, T Function() f) {
    if (!store.covers(jdEt)) throw VjeRangeError(jdEt);
    return store.around(jdEt, f);
  }

  CalcResult _mark(double jdEt, CalcResult r) =>
      store.usesFormulas(jdEt) ? CalcResult(r.values, r.returnFlags | SeFlag.approximate) : r;

  /// The fixed-star catalogue (assets/stars/stars.csv).
  final StarCatalogue? stars;

  final VjeStore store;
  late final Reducer _reducer = Reducer(store);

  /// Offset of NAIF numbers in body numbers: comets and spacecraft.
  static const int naifOffset = 100000000;

  /// Optional ΔT override (days) for a UT Julian day; tests use SE's.
  final double Function(double jdUt)? deltaTModel;
  GeoPos? _topo;

  @override
  String get description => 'Veda Ephemeris (JPL DE442/DE441, IAU 2000A, Vondrák 2011)';

  // ---------------------------------------------------------------- calendar

  @override
  double julday(int year, int month, int day, double hour, {bool gregorian = true}) {
    var y = year, m = month;
    if (m <= 2) {
      y -= 1;
      m += 12;
    }
    var b = 0.0;
    if (gregorian) {
      final a = (y / 100).floorToDouble();
      b = 2 - a + (a / 4).floorToDouble();
    }
    return (365.25 * (y + 4716)).floorToDouble() + (30.6001 * (m + 1)).floorToDouble() + day + b - 1524.5 + hour / 24;
  }

  @override
  CalendarDate revjul(double jd, {bool gregorian = true}) {
    final z = (jd + 0.5).floorToDouble();
    final f = jd + 0.5 - z;
    var a = z;
    if (gregorian) {
      final alpha = ((z - 1867216.25) / 36524.25).floorToDouble();
      a = z + 1 + alpha - (alpha / 4).floorToDouble();
    }
    final b = a + 1524;
    final c = ((b - 122.1) / 365.25).floorToDouble();
    final d = (365.25 * c).floorToDouble();
    final e = ((b - d) / 30.6001).floorToDouble();
    final dayF = b - d - (30.6001 * e).floorToDouble() + f;
    final month = e < 14 ? e - 1 : e - 13;
    final year = month > 2 ? c - 4716 : c - 4715;
    final day = dayF.floor();
    return (year: year.toInt(), month: month.toInt(), day: day, hour: (dayF - day) * 24);
  }

  /// ΔT in days: [deltaTModel] if given, else SMH 2016 + observations.
  @override
  double deltaT(double jdUt) =>
      _fixedDeltaT ??
      deltaTModel?.call(jdUt) ??
      dt.deltaTDays(jdUt) + dt.tidalCorrection(jdUt, _tidal - Ephemeris.publishedTidalAcceleration) / 86400;

  double? _fixedDeltaT;
  double _tidal = Ephemeris.publishedTidalAcceleration;

  @override
  double get tidalAcceleration => _tidal;

  @override
  void setTidalAcceleration(double? value) {
    _tidal = value ?? Ephemeris.publishedTidalAcceleration;
    _forgetDeltaT();
  }

  @override
  void setDeltaT(double? days) {
    _fixedDeltaT = days;
    _forgetDeltaT();
  }

  void _forgetDeltaT() {
    _stOffsets.clear();
    _anchorJd = null;
  }

  @override
  double siderealTime(double jdUt, {bool mean = false}) {
    final (gast, eps) = _gastAndEps(jdUt);
    if (!mean) return gast / 15;
    final tt = jdUt + deltaT(jdUt);
    return norm360(gast - (nutation(tt).$1 * math.cos(ltpObliquity(julianEpoch(tt))) + eect00(tt)) / dd2r) / 15;
  }

  // ------------------------------------------------------------- positions

  @override
  void setTopo(GeoPos pos) {
    _topo = pos;
    _anchorJd = null;
  }

  static const int _supportedFlags = SeFlag.swieph | SeFlag.helctr | SeFlag.truePos | SeFlag.j2000 | SeFlag.noNut |
      SeFlag.speed | SeFlag.noGDefl | SeFlag.noAberr | SeFlag.equatorial | SeFlag.xyz | SeFlag.radians |
      SeFlag.baryctr | SeFlag.topoctr | SeFlag.sidereal | SeFlag.icrs;

  static void _checkFlags(int flags) {
    final unsupported = flags & ~_supportedFlags;
    if (unsupported != 0) throw EphemerisException('unsupported flags 0x${unsupported.toRadixString(16)}');
    if (flags & SeFlag.helctr != 0 && flags & SeFlag.baryctr != 0) {
      throw const EphemerisException('a place cannot be both heliocentric and barycentric');
    }
  }

  static bool _isLunarPoint(int body) => (body >= 10 && body <= 13) || body == 21 || body == 22;

  @override
  CalcResult calc(double jdEt, int body, int flags) {
    _checkFlags(flags);
    if (body == SeBody.eclNut) return CalcResult(_eclNut(jdEt), flags);
    // The osculating points depend on the Moon's velocity, which steps very
    // slightly where data segments join: a wider step keeps that out.
    final h = switch (body) { 1 => 0.0005, 11 || 13 => 0.05, _ => 0.005 };
    return _at(jdEt, () => _mark(jdEt, _result((jd) => _position(jd, body, flags), jdEt, flags, h)));
  }

  @override
  CalcResult calcFrom(double jdEt, int body, int center, int flags) {
    _checkFlags(flags);
    const other = SeFlag.helctr | SeFlag.baryctr | SeFlag.topoctr;
    if (flags & other != 0) throw const EphemerisException('calcFrom takes no other centre in its flags');
    if (_isLunarPoint(body) || _isLunarPoint(center)) throw const EphemerisException('calcFrom takes physical bodies');
    if (center == SeBody.earth) return calc(jdEt, body, flags);
    final from = _stateOf(center);
    return _at(
        jdEt,
        () => _mark(jdEt,
            _result((jd) => _position(jd, body, flags, center: from), jdEt, flags, body == 1 || center == 1 ? 0.0005 : 0.005)));
  }

  /// Obliquity and nutation (degrees).
  static List<double> _eclNut(double jd) {
    final eps = ltpObliquity(julianEpoch(jd));
    final (dpsi, deps) = nutation(jd);
    return [(eps + deps) / dd2r, eps / dd2r, dpsi / dd2r, deps / dd2r, 0, 0];
  }

  /// Six values from a place (degrees, AU) as a function of time: speeds by
  /// central differences over ±[h] days, in the form [flags] ask for.
  static CalcResult _result((double, double, double) Function(double jd) at, double jd, int flags, double h) {
    final xyz = flags & SeFlag.xyz != 0;
    final k = flags & SeFlag.radians != 0 && !xyz ? dd2r : 1.0;
    List<double> form((double, double, double) p) {
      if (!xyz) return [p.$1, p.$2, p.$3];
      final l = p.$1 * dd2r, b = p.$2 * dd2r;
      return [p.$3 * math.cos(b) * math.cos(l), p.$3 * math.cos(b) * math.sin(l), p.$3 * math.sin(b)];
    }

    final p0 = form(at(jd));
    if (flags & SeFlag.speed == 0) return CalcResult([p0[0] * k, p0[1] * k, p0[2], 0, 0, 0], flags);
    final pm = form(at(jd - h)), pp = form(at(jd + h));
    double wrap(double d) => xyz ? d : (d > 180 ? d - 360 : (d < -180 ? d + 360 : d));
    return CalcResult([
      p0[0] * k,
      p0[1] * k,
      p0[2],
      wrap(pp[0] - pm[0]) / (2 * h) * k,
      (pp[1] - pm[1]) / (2 * h) * k,
      (pp[2] - pm[2]) / (2 * h),
    ], flags);
  }

  static VjTarget _target(int body) => switch (body) {
        0 => VjTarget.sun,
        1 => VjTarget.moon,
        2 => VjTarget.mercury,
        3 => VjTarget.venus,
        4 => VjTarget.mars,
        5 => VjTarget.jupiter,
        6 => VjTarget.saturn,
        7 => VjTarget.uranus,
        8 => VjTarget.neptune,
        9 => VjTarget.pluto,
        14 => VjTarget.earth,
        _ => throw EphemerisException('unsupported body $body'),
      };

  final List<SpkKernel> _kernels = [];

  /// Adds the bodies of a JPL kernel: numbered asteroids answer to 10000 +
  /// number, planetary moons and planet centres to 9000 + their NAIF number
  /// (9501 Io, 9599 Jupiter's own centre), as in the Swiss Ephemeris; any
  /// other NAIF body n of a kernel to [naifOffset] + n.
  void addKernel(SpkKernel kernel) => _kernels.add(kernel);

  /// Adds or replaces a fictitious body; [body] is 40–999.
  void defineFictitious(int body, FictitiousOrbit orbit) {
    if (body < 40 || body > 999) throw ArgumentError.value(body, 'body', 'fictitious bodies are numbered 40 to 999');
    _fictitious[body] = orbit;
  }

  final Map<int, FictitiousOrbit> _fictitious = {...fictitiousOrbits};

  /// Asteroid numbers of the bodies that have numbers of their own.
  static const Map<int, int> _ownNumbers = {10001: 17, 10002: 18, 10003: 19, 10004: 20, 12060: 15, 15145: 16, 144340: 9};

  static const List<VjeBody> _smallBodies = [
    VjeBody.chiron, VjeBody.pholus, VjeBody.ceres, VjeBody.pallas, VjeBody.juno, VjeBody.vesta, //
  ];

  /// The barycentric motion (AU, AU/day) of a NAIF body in the kernels.
  ({Vec3 pos, Vec3 vel}) _kernelState(List<int> names, double tdb) {
    for (final k in _kernels.reversed) {
      for (final n in names) {
        final s = k.find(n, tdb);
        if (s == null) continue;
        final r = k.state(s, tdb), c = _naifState(s.center, tdb);
        return (
          pos: [for (var i = 0; i < 3; i++) r.pos[i] / auKm + c.pos[i]],
          vel: [for (var i = 0; i < 3; i++) r.vel[i] / auKm + c.vel[i]],
        );
      }
    }
    throw EphemerisException('no kernel has body ${names.first} at JD $tdb (TDB)');
  }

  ({Vec3 pos, Vec3 vel}) _naifState(int naif, double tdb) => switch (naif) {
        0 => _atBarycentre(tdb),
        10 => _reducer.barycentric(VjTarget.sun, tdb),
        3 => _reducer.earthMoonBarycentre(tdb),
        399 => _reducer.barycentric(VjTarget.earth, tdb),
        1 => _reducer.barycentric(VjTarget.mercury, tdb),
        2 => _reducer.barycentric(VjTarget.venus, tdb),
        >= 4 && <= 9 => _reducer.barycentric(_target(naif), tdb),
        _ => _kernelState([naif], tdb),
      };

  /// The barycentric motion of a physical or fictitious body.
  StateAt _stateOf(int number) {
    final body = _ownNumbers[number] ?? number;
    if (body >= 15 && body <= 20) return (tdb) => _reducer.smallBody(_smallBodies[body - 15], tdb);
    if (body >= naifOffset) return (tdb) => _kernelState([body - naifOffset], tdb);
    if (body > 10000) return (tdb) => _kernelState([20000000 + body - 10000, 2000000 + body - 10000], tdb);
    if (body > 9000 && body < 10000) return (tdb) => _kernelState([body - 9000], tdb);
    final orbit = _fictitious[body];
    if (orbit != null) {
      final about = orbit.geocentric ? VjTarget.earth : VjTarget.sun;
      return (tdb) {
        final c = _reducer.barycentric(about, tdb), p = orbit.position(tdb);
        const h = 0.01;
        final a = orbit.position(tdb - h), b = orbit.position(tdb + h);
        return (
          pos: [for (var i = 0; i < 3; i++) p[i] + c.pos[i]],
          vel: [for (var i = 0; i < 3; i++) (b[i] - a[i]) / (2 * h) + c.vel[i]],
        );
      };
    }
    final t = _target(body);
    return (tdb) => _reducer.barycentric(t, tdb);
  }

  static ({Vec3 pos, Vec3 vel}) _atBarycentre(double _) => (pos: const [0.0, 0.0, 0.0], vel: const [0.0, 0.0, 0.0]);

  /// The corrections and output frame [flags] ask for (ignoring the
  /// sidereal zodiac, which starts from the mean equinox).
  static Corrections _corrections(int flags, {bool sunCentred = false}) {
    final geometric = flags & SeFlag.truePos != 0;
    final equatorial = flags & SeFlag.equatorial != 0;
    return Corrections(
      lightTime: !geometric,
      deflection: !geometric && !sunCentred && flags & SeFlag.noGDefl == 0,
      aberration: !geometric && !sunCentred && flags & SeFlag.noAberr == 0,
      nutation: flags & (SeFlag.noNut | SeFlag.sidereal | SeFlag.j2000) == 0,
      frame: flags & SeFlag.j2000 != 0
          ? (equatorial ? Frame.equatorJ2000 : Frame.eclipticJ2000)
          : (equatorial ? Frame.equatorOfDate : Frame.eclipticOfDate),
      bias: flags & SeFlag.icrs == 0,
    );
  }

  static (double, double, double) _polar(Vec3 v) {
    final r = mod(v);
    if (r == 0) return (0, 0, 0);
    return (norm360(math.atan2(v[1], v[0]) / dd2r), math.asin((v[2] / r).clamp(-1.0, 1.0)) / dd2r, r);
  }

  /// (lon or RA, lat or dec, distance) in degrees and AU.
  (double, double, double) _position(double jd, int body, int flags, {StateAt? center}) {
    final sidereal = flags & SeFlag.sidereal != 0;
    final offEarth = flags & (SeFlag.helctr | SeFlag.baryctr) != 0;
    final (double, double, double) p;
    if (_isLunarPoint(body)) {
      if (offEarth) return (0, 0, 0);
      p = _lunarPointPlace(jd, body, flags);
    } else {
      final c = _corrections(flags, sunCentred: offEarth);
      final (obs, obsVel) = flags & SeFlag.topoctr != 0 && !offEarth && center == null ? _observer(jd) : (null, null);
      if (body == SeBody.earth && !offEarth && center == null) return (0, 0, 0);
      p = _polar(_reducer.vectorOf(_stateOf(body), jd, c,
          isSun: body == SeBody.sun,
          center: center ??
              (flags & SeFlag.helctr != 0
                  ? _stateOf(SeBody.sun)
                  : (flags & SeFlag.baryctr != 0 ? _atBarycentre : null)),
          observer: obs,
          observerVel: obsVel));
      if (p.$3 == 0) return p;
    }
    return sidereal ? _toSidereal(jd, p, flags) : p;
  }

  /// A place in the frame of [flags] (mean equinox) → the sidereal zodiac.
  (double, double, double) _toSidereal(double jd, (double, double, double) p, int flags) {
    final equatorial = flags & SeFlag.equatorial != 0, j2000 = flags & SeFlag.j2000 != 0;
    if (_projected) {
      final c = _corrections(flags);
      final icrs = _reducer.fromFrame(_vec(p), jd, c);
      if (equatorial) return _ssy ? p : _onEpochEquator(icrs);
      return _onPlane(jd, icrs);
    }
    // Equatorial output ignores the sidereal zodiac (mean equator of date).
    if (equatorial) return p;
    if (j2000) {
      // Longitudes from the J2000 equinox: take off the precession since.
      return (norm360(p.$1 - getAyanamsa(jd) + precessionOnEclipticOf(dj00, jd)), p.$2, p.$3);
    }
    return (norm360(p.$1 - getAyanamsa(jd)), p.$2, p.$3);
  }

  static Vec3 _vec((double, double, double) p) {
    final l = p.$1 * dd2r, b = p.$2 * dd2r;
    return [p.$3 * math.cos(b) * math.cos(l), p.$3 * math.cos(b) * math.sin(l), p.$3 * math.sin(b)];
  }

  /// A lunar node or apsis in the frame of [flags].
  (double, double, double) _lunarPointPlace(double jd, int body, int flags) {
    final c = _corrections(flags);
    final geometric = flags & SeFlag.truePos != 0;
    // Mean ecliptic of date.
    final (double, double, double) n;
    if (body == 10) {
      n = _node(jd, false, false);
    } else if (body == 12) {
      n = _meanApogee(jd, false);
    } else if (body == 21 || body == 22) {
      final a = naturalApsis(jd, apogee: body == 21);
      n = (norm360(a.lon), a.lat, a.dist / auKm);
    } else {
      // Osculating points of the orbit seen now: one light time back.
      final t = geometric ? jd : jd - meanMoonDistanceAu / cAuPerDay;
      final o = _lunarOrbit(t);
      n = _polar(body == 11 ? o.ascendingNode : o.apoapsis);
    }
    if (flags & (SeFlag.j2000 | SeFlag.icrs) == 0) {
      final dpsi = c.nutation ? nutation(jd).$1 / dd2r : 0.0;
      final p = (norm360(n.$1 + dpsi), n.$2, n.$3);
      return flags & SeFlag.equatorial != 0 ? _eclipticToEquatorial(jd, p, c.nutation) : p;
    }
    return _polar(_reducer.toFrame(_eclipticOfDateToIcrs(jd, n), jd, c));
  }

  /// The Moon's osculating orbit about the Earth, on the mean ecliptic of
  /// date.
  KeplerOrbit _lunarOrbit(double jd) {
    final moon = _reducer.geocentricMoon(jd), m = _icrsToEclipticOfDate(jd);
    return KeplerOrbit.fromState(mxv(m, moon.pos), mxv(m, moon.vel), gmEarthMoon);
  }

  static Mat3 _icrsToEclipticOfDate(double jd) {
    final epj = julianEpoch(jd);
    return mxm(rx(ltpObliquity(epj)), ltpb(epj));
  }

  // -------------------------------------------------------------- orbits

  /// Heliocentric (or barycentric) state in the frame of [m] (from ICRS);
  /// for the Earth, of the Earth–Moon barycentre.
  ({Vec3 pos, Vec3 vel}) _orbitState(double jd, int body, Mat3 m, {bool barycentric = false}) {
    final tdb = _reducer.tdbOf(jd);
    final s = body == SeBody.earth ? _reducer.earthMoonBarycentre(tdb) : _stateOf(body)(tdb);
    final o = barycentric ? _atBarycentre(tdb) : _reducer.barycentric(VjTarget.sun, tdb);
    return (
      pos: mxv(m, [for (var i = 0; i < 3; i++) s.pos[i] - o.pos[i]]),
      vel: mxv(m, [for (var i = 0; i < 3; i++) s.vel[i] - o.vel[i]]),
    );
  }

  /// Whether the barycentric method applies: orbits beyond Jupiter's.
  bool _beyondJupiter(double jd, int body) {
    if (body >= 2 && body <= 5 || body == SeBody.earth) return false;
    if (body >= 6 && body <= 9) return true;
    final s = _orbitState(jd, body, _icrsToEclipticOfDate(jd));
    return KeplerOrbit.fromState(s.pos, s.vel, gmSun).a > 5.5;
  }

  /// The orbit [method] asks for, on the mean ecliptic of date, and whether
  /// it is about the barycentre.
  (KeplerOrbit, bool) _orbitOfDate(double jd, int body, int method) {
    final kind = method & 0xff;
    if (kind & NodeMethod.mean != 0 || kind == 0) {
      final m = meanOrbit(body, jd);
      if (m != null) return (m, false);
    }
    final bary = kind & NodeMethod.osculatingBarycentric != 0 && _beyondJupiter(jd, body);
    final s = _orbitState(jd, body, _icrsToEclipticOfDate(jd), barycentric: bary);
    return (KeplerOrbit.fromState(s.pos, s.vel, gmSun + gmSystem(body)), bary);
  }

  @override
  NodesApsides nodesApsides(double jdEt, int body, int flags, {int method = NodeMethod.mean}) {
    _checkFlags(flags);
    if (_isLunarPoint(body)) throw EphemerisException('body $body has no orbit');
    return _at(jdEt, () {
      final r = _nodesApsides(jdEt, body, flags, method);
      return (
        ascending: _mark(jdEt, r.ascending),
        descending: _mark(jdEt, r.descending),
        perihelion: _mark(jdEt, r.perihelion),
        aphelion: _mark(jdEt, r.aphelion)
      );
    });
  }

  NodesApsides _nodesApsides(double jdEt, int body, int flags, int method) {
    if (body == SeBody.sun && flags & (SeFlag.helctr | SeFlag.baryctr) != 0) {
      return nodesApsides(jdEt, SeBody.earth, flags, method: method);
    }
    final focus = method & NodeMethod.secondFocus != 0;
    CalcResult at(Vec3? Function(KeplerOrbit) point) => _result((jd) {
          final (lunar, orbit, bary) = switch (body) {
            SeBody.moon => (true, _moonOrbit(jd, method), false),
            SeBody.sun => () {
                final (o, _) = _orbitOfDate(jd, SeBody.earth, method);
                return (false, o, false);
              }(),
            _ => () {
                final (o, b) = _orbitOfDate(jd, body, method);
                return (false, o, b);
              }(),
          };
          final p = point(orbit);
          return p == null ? (0.0, 0.0, 0.0) : _orbitPointPlace(jd, p, flags, lunar: lunar, solar: body == SeBody.sun, bary: bary);
        }, jdEt, flags, body == SeBody.moon ? 0.05 : 0.5);
    final noNode = body == SeBody.sun || body == SeBody.earth;
    return (
      ascending: at((o) => noNode ? null : o.ascendingNode),
      descending: at((o) => noNode ? null : o.descendingNode),
      perihelion: at((o) => o.periapsis),
      aphelion: at((o) => focus ? o.secondFocus : o.apoapsis),
    );
  }

  KeplerOrbit _moonOrbit(double jd, int method) {
    if (method & (NodeMethod.osculating | NodeMethod.osculatingBarycentric) != 0) return _lunarOrbit(jd);
    return _meanLunarOrbit(jd);
  }

  /// Where an orbit point [p] (mean ecliptic of date, relative to the
  /// orbit's centre) is seen, in the frame of [flags].
  (double, double, double) _orbitPointPlace(double jd, Vec3 p, int flags,
      {required bool lunar, required bool solar, required bool bary}) {
    final icrs = _eclipticOfDateToIcrs(jd, _polar(p));
    final offEarth = flags & (SeFlag.helctr | SeFlag.baryctr) != 0;
    final c = _corrections(flags, sunCentred: offEarth || lunar || solar);
    final tdb = _reducer.tdbOf(jd);
    final sun = _reducer.barycentric(VjTarget.sun, tdb).pos, earth = _reducer.barycentric(VjTarget.earth, tdb).pos;
    // Barycentric place of the point: the "solar orbit" is the Earth's,
    // seen from its other end.
    final Vec3 b = [
      for (var i = 0; i < 3; i++)
        lunar
            ? earth[i] + icrs[i]
            : (solar ? earth[i] - icrs[i] : (bary ? icrs[i] : sun[i] + icrs[i])),
    ];
    final (obs, obsVel) = flags & SeFlag.topoctr != 0 && !offEarth ? _observer(jd) : (null, null);
    final Vec3 v;
    if (offEarth) {
      final from = flags & SeFlag.helctr != 0 ? sun : const [0.0, 0.0, 0.0];
      v = _reducer.toFrame([for (var i = 0; i < 3; i++) b[i] - from[i]], jd, c);
    } else {
      v = _reducer.pointVector(b, jd, c, observer: obs, observerVel: obsVel);
    }
    final q = _polar(v);
    return flags & SeFlag.sidereal != 0 ? _toSidereal(jd, q, flags) : q;
  }

  static final Mat3 _icrsToEclipticJ2000 = mxm(rx(Reducer.obliquityJ2000), Reducer.biasMatrix);

  @override
  OrbitalElements orbitalElements(double jdEt, int body, int flags, {bool innerMasses = false}) {
    if (_isLunarPoint(body) || body == SeBody.sun) throw EphemerisException('body $body has no orbital elements');
    return _at(jdEt, () => _orbitalElements(jdEt, body, flags, innerMasses));
  }

  OrbitalElements _orbitalElements(double jdEt, int body, int flags, bool innerMasses) {
    final KeplerOrbit o;
    final double gm;
    if (body == SeBody.moon) {
      final s = _reducer.geocentricMoon(jdEt);
      gm = gmEarthMoon;
      o = KeplerOrbit.fromState(mxv(_icrsToEclipticJ2000, s.pos), mxv(_icrsToEclipticJ2000, s.vel), gm);
    } else {
      final bary = flags & SeFlag.baryctr != 0 && (body == SeBody.jupiter || _beyondJupiter(jdEt, body));
      final s = _orbitState(jdEt, body, _icrsToEclipticJ2000, barycentric: bary);
      var g = gmSun + gmSystem(body);
      if (innerMasses) {
        final r = KeplerOrbit.fromState(s.pos, s.vel, g).a;
        for (final p in const [2, 3, 14, 4, 5, 6, 7, 8]) {
          if (p != body && meanOrbit(p, jdEt)!.a < r) g += gmSystem(p);
        }
      }
      gm = g;
      o = KeplerOrbit.fromState(s.pos, s.vel, gm);
    }
    double deg(double x) => norm360(x / dd2r);
    final e = o.e, nu = o.trueAnomaly;
    final double ecc, mean; // eccentric and mean anomaly
    if (e < 1) {
      ecc = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2));
      mean = ecc - e * math.sin(ecc);
    } else {
      final th = math.sqrt((e - 1) / (e + 1)) * math.tan(nu / 2);
      ecc = math.log((1 + th) / (1 - th));
      mean = e * (math.exp(ecc) - math.exp(-ecc)) / 2 - ecc;
    }
    final n = math.sqrt(gm / (o.a.abs() * o.a.abs() * o.a.abs())) / dd2r; // degrees per day
    // Tropical: against the equinox, which moves by the general precession.
    const precession = 5028.796195 / 3600 / 36525, year = 365.242189;
    final nTrop = n + precession;
    final nEarth = math.sqrt((gmSun + gmSystem(14)) / _cube(1.000001018)) / dd2r;
    final m0 = deg(mean);
    return OrbitalElements(
      semiMajorAxis: o.a,
      eccentricity: e,
      inclination: o.i / dd2r,
      ascendingNode: deg(o.node),
      argumentOfPeriapsis: deg(o.argPeri),
      longitudeOfPeriapsis: deg(o.node + o.argPeri),
      meanAnomaly: m0,
      trueAnomaly: deg(nu),
      eccentricAnomaly: e < 1 ? deg(ecc) : ecc / dd2r,
      meanLongitude: norm360(m0 + deg(o.node + o.argPeri)),
      siderealPeriod: 360 / n / year,
      meanDailyMotion: n,
      tropicalPeriod: 360 / nTrop / year,
      synodicPeriod: body == SeBody.earth ? 0 : 360 / (nEarth - n),
      periapsisPassage: jdEt - (e < 1 ? m0 : mean / dd2r) / n,
      periapsisDistance: o.a * (1 - e),
      apoapsisDistance: e < 1 ? o.a * (1 + e) : double.infinity,
    );
  }

  static double _cube(double x) => x * x * x;

  @override
  ({double max, double min, double now}) distanceRange(double jdEt, int body, int flags) {
    _checkFlags(flags);
    final helio = flags & SeFlag.helctr != 0;
    if (body == SeBody.earth && !helio) return (max: 0, min: 0, now: 0);
    final keep = body == SeBody.sun || body == SeBody.moon ? 0 : flags & (SeFlag.helctr | SeFlag.baryctr);
    final now = calc(jdEt, body, SeFlag.truePos | keep).distance;
    if (body == SeBody.moon || body == SeBody.sun || body == SeBody.earth) {
      final e = orbitalElements(jdEt, body == SeBody.moon ? body : SeBody.earth, 0);
      return (max: e.apoapsisDistance, min: e.periapsisDistance, now: now);
    }
    KeplerOrbit orbit(int b) {
      final s = _orbitState(jdEt, b, _icrsToEclipticJ2000, barycentric: flags & SeFlag.baryctr != 0 && _beyondJupiter(jdEt, b));
      return KeplerOrbit.fromState(s.pos, s.vel, gmSun + gmSystem(b));
    }

    final o = orbit(body);
    if (helio || flags & SeFlag.baryctr != 0) return (max: o.a * (1 + o.e), min: o.a * (1 - o.e), now: now);
    final earth = orbit(SeBody.earth);
    double d(double x, double y) {
      final p = o.point(x), q = earth.point(y);
      return mod([for (var i = 0; i < 3; i++) p[i] - q[i]]);
    }

    /// The least of s·d over both anomalies: a grid, then each good cell
    /// narrowed by a shrinking pattern search.
    double extreme(double s) {
      const n = 48;
      final grid = <(double, double, double)>[
        for (var i = 0; i < n; i++)
          for (var j = 0; j < n; j++) (s * d(i * d2pi / n, j * d2pi / n), i * d2pi / n, j * d2pi / n),
      ]..sort((a, b) => a.$1.compareTo(b.$1));
      var best = double.infinity;
      for (final (v0, x0, y0) in grid.take(12)) {
        var v = v0, x = x0, y = y0, h = d2pi / n;
        while (h > 1e-9) {
          var moved = false;
          for (final (dx, dy) in const [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)]) {
            final w = s * d(x + dx * h, y + dy * h);
            if (w < v) {
              v = w;
              x += dx * h;
              y += dy * h;
              moved = true;
            }
          }
          if (!moved) h /= 2;
        }
        if (v < best) best = v;
      }
      return s * best;
    }

    return (max: extreme(-1), min: extreme(1), now: now);
  }

  // ------------------------------------------------ solar-system plane

  /// The invariable plane in the J2000 mean ecliptic frame: ascending node
  /// 107°34′56″, inclination 1°34′43.3″ (Souami & Souchay 2012).
  static final Mat3 _icrsToSsy = mxm(
      rx((1 + 34 / 60 + 43.3 / 3600) * dd2r),
      mxm(rz((107 + 34 / 60 + 56 / 3600) * dd2r), mxm(rx(84381.406 * das2r), ltpb(2000.0))));

  static double _ssyLongitude(Vec3 icrs) {
    final v = mxv(_icrsToSsy, icrs);
    return norm360(math.atan2(v[1], v[0]) / dd2r);
  }

  /// Whether sidereal places are projected on a fixed plane.
  bool get _projected => _ssy || _epochEcliptic;

  (double, double, double) _onPlane(double jd, Vec3 icrs) {
    if (!_ssy) return _onEpochEcliptic(icrs);
    final p = _onSsyPlane(icrs);
    return _anchor == null ? p : (norm360(p.$1 - _anchorShift(jd)), p.$2, p.$3);
  }

  /// (lon, lat, dist) on the mean ecliptic and equinox of the mode's epoch.
  (double, double, double) _onEpochEcliptic(Vec3 icrs) {
    final (t0, a0) = _epochZero;
    final epj = julianEpoch(t0);
    final v = mxv(rx(ltpObliquity(epj)), mxv(ltpb(epj), icrs));
    final r = mod(v);
    return (norm360(math.atan2(v[1], v[0]) / dd2r - a0), math.asin(v[2] / r) / dd2r, r);
  }

  /// (RA, dec, dist) on the mean equator and equinox of the mode's epoch.
  (double, double, double) _onEpochEquator(Vec3 icrs) => _polar(mxv(ltpb(julianEpoch(_epochZero.$1)), icrs));

  /// The mode's epoch (TT) and its ayanamsa there.
  (double, double) get _epochZero => _sidMode == 14
      ? (aldebaranEpoch, _aldebaran0 ??= _aldebaranAyanamsa())
      : (_epochMode!.t0, _epochMode!.ayanamsa0);

  /// (lon, lat, dist) on the plane, measured from the mode's zero point:
  /// the vernal point of the mode's epoch on the plane, plus its ayanamsa
  /// there (fixed by black-box comparison with SE's output).
  (double, double, double) _onSsyPlane(Vec3 icrs) {
    final zero = _ssyZero ??= () {
      final (t0, a0) = _epochZero;
      return _ssyLongitude(_eclipticToIcrs(t0, 1, 0, false)) + a0;
    }();
    final v = mxv(_icrsToSsy, icrs);
    final r = mod(v);
    return (norm360(math.atan2(v[1], v[0]) / dd2r - zero), math.asin(v[2] / r) / dd2r, r);
  }

  /// ICRS unit vector (× [dist]) of an ecliptic-of-date direction (mean
  /// ecliptic, or true when [withNutation]).
  static Vec3 _eclipticToIcrs(double jd, double dist, double lonDeg, bool withNutation, [double latDeg = 0]) {
    final epj = julianEpoch(jd);
    final epsA = ltpObliquity(epj);
    var m = ltpb(epj);
    var eps = epsA;
    if (withNutation) {
      final (dpsi, deps) = nutation(jd);
      m = mxm(Reducer.nutationMatrix(epsA, dpsi, deps), m);
      eps = epsA + deps;
    }
    m = mxm(rx(eps), m);
    final l = lonDeg * dd2r, b = latDeg * dd2r;
    final v = [dist * math.cos(b) * math.cos(l), dist * math.cos(b) * math.sin(l), dist * math.sin(b)];
    return [for (var i = 0; i < 3; i++) m[0][i] * v[0] + m[1][i] * v[1] + m[2][i] * v[2]];
  }

  /// A (mean-ecliptic-of-date) place as an ICRS vector.
  static Vec3 _eclipticOfDateToIcrs(double jd, (double, double, double) p) =>
      _eclipticToIcrs(jd, p.$3, p.$1, false, p.$2);

  /// Mean node: ELP2000-85 mean elements (Chapront-Touzé & Chapront 1988, as
  /// given by Meeus 1998); true node: osculating, from the inertial
  /// geocentric Moon state in the mean ecliptic of date. Both + Δψ when
  /// nutation applies.
  (double, double, double) _node(double jd, bool trueNode, bool withNutation) {
    final dpsi = withNutation ? nutation(jd).$1 * 180 / math.pi : 0.0;
    if (!trueNode) {
      final t = (jd - dj00) / djc;
      final om = 125.0445479 - 1934.1362891 * t + 0.0020754 * t * t + t * t * t / 467441 - t * t * t * t / 60616000;
      return (norm360(om + dpsi), 0.0, meanMoonDistanceAu);
    }
    final n = _polar(_lunarOrbit(jd).ascendingNode);
    return (norm360(n.$1 + dpsi), 0.0, n.$3);
  }

  /// The Moon's mean orbit on the mean ecliptic of date (same elements as
  /// the mean node and the mean apogee).
  static KeplerOrbit _meanLunarOrbit(double jd) {
    final t = (jd - dj00) / djc, t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    final lp = 218.3164477 + 481267.88123421 * t - 0.0015786 * t2 + t3 / 538841 - t4 / 65194000;
    final mp = 134.9633964 + 477198.8675055 * t + 0.0087414 * t2 + t3 / 69699 - t4 / 14712000;
    final om = 125.0445479 - 1934.1362891 * t + 0.0020754 * t2 + t3 / 467441 - t4 / 60616000;
    return KeplerOrbit(
        a: meanMoonDistanceAu,
        e: meanLunarEccentricity,
        i: meanLunarInclination * dd2r,
        node: om * dd2r,
        argPeri: (lp - mp - om) * dd2r);
  }

  /// Mean lunar apogee (Lilith, body 12): the apogee of the mean lunar orbit,
  /// from the ELP2000-85 mean elements (Chapront-Touzé & Chapront 1988, as
  /// given by Meeus 1998): perigee longitude L′ − M′, plus 180°, on the orbit
  /// inclined [meanLunarInclination] to the ecliptic at the mean node, then
  /// projected onto the ecliptic. Distance: the mean apogee distance a(1 + e).
  /// + Δψ when nutation applies.
  static (double, double, double) _meanApogee(double jd, bool withNutation) {
    final t = (jd - dj00) / djc, t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    final lp = 218.3164477 + 481267.88123421 * t - 0.0015786 * t2 + t3 / 538841 - t4 / 65194000;
    final mp = 134.9633964 + 477198.8675055 * t + 0.0087414 * t2 + t3 / 69699 - t4 / 14712000;
    final om = 125.0445479 - 1934.1362891 * t + 0.0020754 * t2 + t3 / 467441 - t4 / 60616000;
    final u = (lp - mp + 180 - om) * dd2r, i = meanLunarInclination * dd2r;
    final lon = om + math.atan2(math.sin(u) * math.cos(i), math.cos(u)) / dd2r;
    final dpsi = withNutation ? nutation(jd).$1 / dd2r : 0.0;
    return (norm360(lon + dpsi), math.asin(math.sin(u) * math.sin(i)) / dd2r, meanApogeeDistanceAu);
  }

  Star _findStar(String star) {
    final cat = stars;
    if (cat == null) throw const EphemerisException('no star catalogue loaded');
    return cat.find(star) ?? (throw EphemerisException('star "$star" not found'));
  }

  @override
  Star findStar(String star) => _findStar(star);

  /// The star's place as an ICRS vector, with the corrections [flags] ask for.
  Vec3 _starIcrs(Star s, double jd, int flags) {
    final geometric = flags & SeFlag.truePos != 0;
    final (obs, obsVel) = flags & SeFlag.topoctr != 0 ? _observer(jd) : (null, null);
    return _reducer.starVector(
        s.barycentric(jd),
        jd,
        Corrections(
            lightTime: false,
            deflection: !geometric && flags & SeFlag.noGDefl == 0,
            aberration: !geometric && flags & SeFlag.noAberr == 0,
            frame: Frame.icrs),
        observer: obs,
        observerVel: obsVel);
  }

  @override
  CalcResult fixstar(String star, double jdEt, int flags) {
    _checkFlags(flags);
    final s = _findStar(star);
    return _at(jdEt, () => _mark(jdEt, _result((jd) => _starPlace(s, jd, flags), jdEt, flags, 1)));
  }

  (double, double, double) _starPlace(Star s, double jd, int flags) {
    final offEarth = flags & (SeFlag.helctr | SeFlag.baryctr) != 0;
    final (obs, obsVel) = flags & SeFlag.topoctr != 0 && !offEarth ? _observer(jd) : (null, null);
    final c = _corrections(flags, sunCentred: offEarth);
    final Vec3 v;
    if (offEarth) {
      final from = flags & SeFlag.helctr != 0
          ? _reducer.barycentric(VjTarget.sun, _reducer.tdbOf(jd)).pos
          : const [0.0, 0.0, 0.0];
      final b = s.barycentric(jd);
      v = _reducer.toFrame([for (var i = 0; i < 3; i++) b[i] - from[i]], jd, c);
    } else {
      v = _reducer.starVector(s.barycentric(jd), jd, c, observer: obs, observerVel: obsVel);
    }
    final p = _polar(v);
    return flags & SeFlag.sidereal != 0 ? _toSidereal(jd, p, flags) : p;
  }

  /// Ecliptic of date → equator of date (true when [nutation]).
  static (double, double, double) _eclipticToEquatorial(double jd, (double, double, double) p, bool withNutation) {
    final epj = julianEpoch(jd);
    final eps = ltpObliquity(epj) + (withNutation ? nutation(jd).$2 : 0.0);
    final l = p.$1 * dd2r, b = p.$2 * dd2r;
    final v = mxv(rx(-eps), [math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]);
    final ra = math.atan2(v[1], v[0]) / dd2r;
    return (norm360(ra), math.asin(v[2]) / dd2r, p.$3);
  }

  /// Topocentric observer offset (ICRS, AU) and velocity (AU/day) at TT [jd].
  (Vec3, Vec3) _observer(double jd) {
    final g = _topo;
    if (g == null) throw const EphemerisException('topocentric position not set');
    final ut = jd - deltaT(jd);
    final r = gd2gce(wgs84A, wgs84F, g.lon * dd2r, g.lat * dd2r, g.alt);
    final epj = julianEpoch(jd);
    final epsA = ltpObliquity(epj);
    final (dpsi, deps) = nutation(jd);
    final npb = mxm(Reducer.nutationMatrix(epsA, dpsi, deps), ltpb(epj));
    final gast = _gastAndEps(ut).$1 * dd2r;
    const omega = d2pi * 1.00273781191135448; // rad per UT day
    final rTod = mxv(rz(-gast), [for (final x in r) x / (auKm * 1000)]);
    final vTod = [-omega * rTod[1], omega * rTod[0], 0.0];
    Vec3 back(Vec3 v) => [for (var i = 0; i < 3; i++) npb[0][i] * v[0] + npb[1][i] * v[1] + npb[2][i] * v[2]];
    return (back(rTod), back(vTod));
  }

  // ----------------------------------------------------- later sub-steps

  int _sidMode = 0;
  double? _aldebaran0;

  /// The user-defined mode's epoch and value ([userSidMode]).
  EpochAyanamsa? _userMode;

  /// Solar-system (invariable) plane option bit (SE_SIDBIT_SSY_PLANE).
  static const int ssyPlaneBit = 0x200;

  /// User-defined mode option bit (SE_SIDBIT_USER_UT): `t0` is UT, not TT.
  static const int userUtBit = 0x400;
  bool _ssy = false;
  double? _ssyZero;

  /// Whether places are given on the ecliptic of the mode's epoch.
  bool _epochEcliptic = false;

  /// Whether a mode starts from an epoch, so that the plane options act on
  /// it. As in Swiss Ephemeris the others ignore them: the star-anchored and
  /// galactic modes have no epoch, and the J2000 kind keeps its epoch's
  /// ecliptic.
  static bool _hasEpoch(int base) => epochModes.containsKey(base) || base == 14 || base == userSidMode;

  static bool _known(int base) =>
      _hasEpoch(base) ||
      starModes.containsKey(base) ||
      galacticCentreModes.containsKey(base) ||
      galacticNodeModes.containsKey(base) ||
      base == dhruvaMode;

  @override
  void setSidMode(int mode, {double t0 = 0, double ayanT0 = 0}) {
    final bits = mode & ~0xff, base = mode & 0xff;
    const plane = ssyPlaneBit | SeConst.sidbitEclT0 | SeConst.sidbitEclDate | SeConst.sidbitNoPrecOffset;
    final allowedBits = base == userSidMode ? plane | userUtBit : plane;
    if (bits & ~allowedBits != 0) {
      throw EphemerisException('sidereal option bits 0x${(bits & ~allowedBits).toRadixString(16)} are not supported');
    }
    if (!_known(base)) {
      throw EphemerisException('sidereal mode $base is not supported');
    }
    final own = epochEclipticModes.contains(base);
    final ssy = bits & ssyPlaneBit != 0 && _hasEpoch(base) && !own;
    _epochEcliptic = !ssy && (own ? bits & SeConst.sidbitEclDate == 0 : bits & SeConst.sidbitEclT0 != 0 && _hasEpoch(base));
    if (base == userSidMode) {
      _userMode = EpochAyanamsa(bits & userUtBit != 0 ? t0 + deltaT(t0) : t0, ayanT0);
    }
    _ssyZero = null;
    _sidMode = base;
    _ssy = ssy;
    final star = starModes[base];
    _anchor = star == null ? null : (star: star.star, target: star.target, flags: SeFlag.swieph);
    _anchorJd = null;
  }

  /// The star held in place by the sidereal mode, if it is of that kind.
  ({String star, double target, int flags})? _anchor;

  /// The last [_anchorShift] and its moment.
  double? _anchorJd;
  double _anchorLast = 0;

  static const int _anchorFlags =
      SeFlag.swieph | SeFlag.truePos | SeFlag.noNut | SeFlag.speed | SeFlag.noGDefl | SeFlag.noAberr | SeFlag.topoctr;

  @override
  void setStarSidMode(String star, double target, {int flags = SeFlag.swieph, bool ssyPlane = false}) {
    final unsupported = flags & ~_anchorFlags;
    if (unsupported != 0) throw EphemerisException('unsupported flags 0x${unsupported.toRadixString(16)}');
    final a = (star: star, target: target, flags: (flags | SeFlag.noNut) & ~SeFlag.speed);
    if (a == _anchor && ssyPlane == _ssy && _sidMode == 0) return;
    _ssyZero = null;
    _sidMode = 0;
    _ssy = ssyPlane;
    _epochEcliptic = false;
    _anchor = a;
    _anchorJd = null;
  }

  /// What the star asks for at [jd]: the ayanamsa itself, or on the
  /// solar-system plane the shift from the Fagan/Bradley zero point.
  double _anchorShift(double jd) {
    if (_anchorJd == jd) return _anchorLast;
    final a = _anchor!;
    final double lon;
    if (_ssy) {
      lon = _at(jd, () => _onSsyPlane(_starIcrs(_findStar(a.star), jd, a.flags)).$1);
    } else {
      lon = fixstar(a.star, jd, a.flags | SeFlag.noNut).longitude;
    }
    _anchorJd = jd;
    return _anchorLast = lon - a.target;
  }

  /// The epoch-defined mode in use (the user's for [userSidMode]), or null.
  EpochAyanamsa? get _epochMode => _sidMode == userSidMode ? _userMode : epochModes[_sidMode];

  @override
  double getAyanamsa(double jdEt, {bool nutation = false}) {
    if (nutation) return norm360(getAyanamsa(jdEt) + erfa.nutation(jdEt).$1 / dd2r);
    if (_anchor != null) {
      final shift = _anchorShift(jdEt);
      return norm360(_ssy ? _epochMode!.at(jdEt) + shift : shift);
    }
    final m = _epochMode;
    if (m != null) return norm360(m.at(jdEt));
    if (_sidMode == 14) {
      final a0 = _aldebaran0 ??= _aldebaranAyanamsa();
      return norm360(a0 + precessionOnEclipticOf(aldebaranEpoch, jdEt));
    }
    final node = galacticNodeModes[_sidMode];
    if (node != null) {
      // Where the ecliptic of date crosses the galactic equator, in Sagittarius.
      final ra = node.$1 * dd2r, dec = node.$2 * dd2r;
      final p = mxv(_icrsToEclipticOfDate(jdEt), [math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)]);
      return norm360(math.atan2(p[0], -p[1]) / dd2r - node.$3);
    }
    // Sgr A*, apparent (aberration, deflection), on the mean ecliptic of date.
    const gc = Star(0, 'Galactic Center', '', '', sgrARa, sgrADec, sgrAPmRa, sgrAPmDec, 0.125, 0, 0);
    final dhruva = _sidMode == dhruvaMode;
    final v = _reducer.starVector(gc.barycentric(jdEt - (dj00 - hipparcosEpoch)), jdEt,
        Corrections(lightTime: false, nutation: false, frame: dhruva ? Frame.equatorOfDate : Frame.eclipticOfDate));
    if (dhruva) {
      // The ecliptic point on its hour circle.
      return norm360(math.atan2(v[1], v[0] * math.cos(ltpObliquity(julianEpoch(jdEt)))) / dd2r - midMula);
    }
    return norm360(math.atan2(v[1], v[0]) / dd2r - galacticCentreModes[_sidMode]!);
  }

  /// Mode 14's value at its epoch: Aldebaran's geometric barycentric mean
  /// longitude at 1 Jan 100 BCE, minus 45°.
  double _aldebaranAyanamsa() {
    final a = stars?.find(',alTau');
    if (a == null) throw const EphemerisException('the star catalogue is needed for this ayanamsa');
    final epj = julianEpoch(aldebaranEpoch);
    final v = mxv(rx(ltpObliquity(epj)), mxv(ltpb(epj), a.barycentric(aldebaranEpoch)));
    return math.atan2(v[1], v[0]) / dd2r - 45;
  }

  // -------------------------------------------------- earth rotation, sky

  /// Apparent sidereal time at Greenwich (degrees) and the true obliquity
  /// (degrees) at UT [jdUt].
  ///
  /// 1850–2050: IAU 2006 GMST (eraGmst06) + equation of the equinoxes.
  /// Outside, where that polynomial degrades: ERA − equation of the origins
  /// from the Vondrák precession and the nutation used for positions,
  /// shifted by a constant at 1850 / 2050 so the two join without a jump
  /// (the scheme the Swiss Ephemeris manual §6.1 describes for itself).
  (double, double) _gastAndEps(double jdUt) {
    final tt = jdUt + deltaT(jdUt);
    final epsA = ltpObliquity(julianEpoch(tt));
    final (dpsi, deps) = nutation(tt);
    final double gast;
    if (jdUt >= _st1850 && jdUt < _st2050) {
      gast = _gastIau2006(jdUt, tt, epsA, dpsi);
    } else {
      final edge = jdUt < _st1850 ? _st1850 : _st2050;
      final offset = _stOffsets.putIfAbsent(edge, () {
        final ett = edge + deltaT(edge);
        final e = ltpObliquity(julianEpoch(ett));
        final (dp, de) = nutation(ett);
        return _gastIau2006(edge, ett, e, dp) - _gastLongTerm(edge, ett, e, dp, de);
      });
      gast = _gastLongTerm(jdUt, tt, epsA, dpsi, deps) + offset;
    }
    return (norm360(gast / dd2r), (epsA + deps) / dd2r);
  }

  static const double _st1850 = 2396758.5, _st2050 = 2469807.5; // 1 Jan, 0h UT
  final Map<double, double> _stOffsets = {};

  static double _gastIau2006(double ut, double tt, double epsA, double dpsi) =>
      gmst06(ut, tt) + dpsi * math.cos(epsA) + eect00(tt);

  static double _gastLongTerm(double ut, double tt, double epsA, double dpsi, double deps) {
    final npb = mxm(Reducer.nutationMatrix(epsA, dpsi, deps), ltpb(julianEpoch(tt)));
    return era00(ut) - eors(npb, cioLocator(npb, tt));
  }

  /// Degrees the ARMC turns in a day.
  static const double _armcPerDay = 360.985647366;

  static bool _isSunshine(String hsys) => hsys == 'I' || hsys == 'i';

  @override
  HousesResult houses(double jdUt, double lat, double lonEast, String hsys, {int flags = 0}) {
    const allowed = SeFlag.swieph | SeFlag.sidereal | SeFlag.noNut | SeFlag.speed | SeFlag.radians;
    if (flags & ~allowed != 0) {
      throw EphemerisException('unsupported house flags 0x${(flags & ~allowed).toRadixString(16)}');
    }
    double sunDec(double t) => calc(t + deltaT(t), SeBody.sun, SeFlag.equatorial).latitude;
    ({List<double> cusps, List<double> ascmc}) at(double t) {
      final dec = _isSunshine(hsys) ? sunDec(t) : null;
      return flags & (SeFlag.sidereal | SeFlag.noNut) == 0
          ? _tropicalHouses(t, lat, lonEast, hsys, dec)
          : _housesOnPlane(t, lat, lonEast, hsys, dec, sidereal: flags & SeFlag.sidereal != 0, noNut: flags & SeFlag.noNut != 0);
    }

    final h = at(jdUt);
    final k = flags & SeFlag.radians != 0 ? dd2r : 1.0;
    List<double> scaled(List<double> x) => k == 1 ? x : [for (final v in x) v * k];
    if (flags & SeFlag.speed == 0) return HousesResult(scaled(h.cusps), scaled(h.ascmc));
    const dt = 1 / 86400;
    final a = at(jdUt - dt), b = at(jdUt + dt);
    return HousesResult(scaled(h.cusps), scaled(h.ascmc),
        cuspSpeeds: scaled(_rates(a.cusps, b.cusps, 2 * dt)), ascmcSpeeds: scaled(_rates(a.ascmc, b.ascmc, 2 * dt)));
  }

  static List<double> _rates(List<double> a, List<double> b, double days) =>
      [for (var i = 0; i < a.length; i++) ((b[i] - a[i] + 540) % 360 - 180) / days];

  ({List<double> cusps, List<double> ascmc}) _tropicalHouses(double jdUt, double lat, double lonEast, String hsys, double? dec) {
    final (gast, eps) = _gastAndEps(jdUt);
    return computeHouses(norm360(gast + lonEast), lat, eps, hsys, sunDec: dec);
  }

  /// Houses on the zodiac's own plane: the mean ecliptic of date, the
  /// ecliptic of the sidereal mode's epoch, or the solar system's plane. The
  /// plane stands to the equator as an "ecliptic" with its own obliquity and
  /// equinox; longitudes are then counted from the mode's zero point.
  ({List<double> cusps, List<double> ascmc}) _housesOnPlane(double jdUt, double lat, double lonEast, String hsys, double? dec,
      {required bool sidereal, required bool noNut}) {
    final tt = jdUt + deltaT(jdUt);
    final double armc, eps, zero;
    final (gast, trueEps) = _gastAndEps(jdUt);
    if (sidereal && _projected) {
      // The plane's axes in the true equator-of-date frame.
      final epj = julianEpoch(tt), epsA = ltpObliquity(epj);
      final (dpsi, deps) = nutation(tt);
      final npb = mxm(Reducer.nutationMatrix(epsA, dpsi, deps), ltpb(epj));
      final Mat3 plane;
      if (_ssy) {
        plane = _icrsToSsy;
      } else {
        final e0 = julianEpoch(_epochZero.$1);
        plane = mxm(rx(ltpObliquity(e0)), ltpb(e0));
      }
      final pole = mxv(npb, plane[2]);
      final node = [-pole[1], pole[0], 0.0]; // the plane's rising node on the equator
      final nodeRa = math.atan2(node[1], node[0]) / dd2r;
      eps = math.atan2(math.sqrt(pole[0] * pole[0] + pole[1] * pole[1]), pole[2]) / dd2r;
      armc = norm360(gast + lonEast - nodeRa);
      // The node's longitude in the zodiac.
      final n = unit(node);
      final icrs = [for (var i = 0; i < 3; i++) npb[0][i] * n[0] + npb[1][i] * n[1] + npb[2][i] * n[2]];
      zero = -_onPlane(tt, icrs).$1;
    } else {
      armc = norm360((noNut ? siderealTime(jdUt, mean: true) * 15 : gast) + lonEast);
      eps = noNut ? ltpObliquity(julianEpoch(tt)) / dd2r : trueEps;
      zero = (sidereal ? getAyanamsa(tt) : 0.0) + (noNut ? 0 : nutation(tt).$1 / dd2r);
    }
    double shift(double x) => norm360(x - zero);
    final whole = sidereal && (hsys == 'W' || hsys == 'N');
    final h = computeHouses(armc, lat, eps, whole ? 'E' : hsys, sunDec: dec);
    final asc = shift(h.ascmc[0]);
    final first = hsys == 'N' ? 0.0 : (asc / 30).floorToDouble() * 30;
    return (
      cusps: [
        0,
        for (var i = 1; i < h.cusps.length; i++) whole ? norm360(first + 30 * (i - 1)) : shift(h.cusps[i]),
      ],
      ascmc: [
        for (var i = 0; i < h.ascmc.length; i++)
          i == 2 ? (noNut ? armc : norm360(gast + lonEast)) : (i > 7 ? 0.0 : shift(h.ascmc[i])),
      ],
    );
  }

  @override
  HousesResult housesArmc(double armc, double lat, double eps, String hsys, {double? sunDeclination, bool speeds = false}) {
    ({List<double> cusps, List<double> ascmc}) at(double x) => computeHouses(norm360(x), lat, eps, hsys, sunDec: sunDeclination);
    final h = at(armc);
    if (!speeds) return HousesResult(h.cusps, h.ascmc);
    const dt = 1 / 86400;
    final a = at(armc - _armcPerDay * dt), b = at(armc + _armcPerDay * dt);
    return HousesResult(h.cusps, h.ascmc, cuspSpeeds: _rates(a.cusps, b.cusps, 2 * dt), ascmcSpeeds: _rates(a.ascmc, b.ascmc, 2 * dt));
  }

  @override
  double housePos(double jdUt, double lat, double lonEast, String hsys, double bodyLon, double bodyLat) {
    final (gast, eps) = _gastAndEps(jdUt);
    return computeHousePos(norm360(gast + lonEast), lat, eps, hsys, bodyLon, bodyLat,
        sunDec: _isSunshine(hsys) ? calc(jdUt + deltaT(jdUt), SeBody.sun, SeFlag.equatorial).latitude : null);
  }

  /// Standard refraction (degrees) for a true altitude: Saemundsson (1986);
  /// for an apparent altitude: Bennett (1982); both scaled for pressure
  /// (hPa) and temperature (°C).
  @override
  double refrac(double altitude, double pressure, double temperature, int calcFlag) {
    final scale = (pressure / 1010) * (283 / (273 + temperature));
    // Below the horizon (apparent altitude ≤ 0) no refraction is applied,
    // as in Swiss Ephemeris.
    if (calcFlag == SeConst.trueToApp) {
      if (altitude < -1.9) return altitude;
      final app = altitude + 1.02 / math.tan((altitude + 10.3 / (altitude + 5.11)) * dd2r) / 60 * scale;
      return app < 0 ? altitude : app;
    }
    if (altitude <= 0) return altitude;
    return altitude - 1 / math.tan((altitude + 7.31 / (altitude + 4.4)) * dd2r) / 60 * scale;
  }

  /// Ecliptic (true, of date) or equatorial → horizon. Azimuth from the
  /// south, increasing towards the west.
  @override
  (double, double, double) azalt(double jdUt, int calcFlag, GeoPos geo, double pressure, double temperature,
      (double, double, double) pos) {
    final (gast, eps) = _gastAndEps(jdUt);
    var ra = pos.$1, dec = pos.$2;
    if (calcFlag == SeConst.ecl2hor) (ra, dec) = _eclToEqu(pos.$1, pos.$2, eps);
    final ha = (gast + geo.lon - ra) * dd2r, d = dec * dd2r, f = geo.lat * dd2r;
    final x = math.cos(ha) * math.cos(d) * math.sin(f) - math.sin(d) * math.cos(f);
    final y = math.sin(ha) * math.cos(d);
    final z = math.cos(ha) * math.cos(d) * math.cos(f) + math.sin(d) * math.sin(f);
    final az = norm360(math.atan2(y, x) / dd2r);
    final alt = math.asin(z) / dd2r;
    return (az, alt, refrac(alt, pressure, temperature, SeConst.trueToApp));
  }

  /// Horizon → ecliptic (true, of date) or equatorial.
  @override
  (double, double) azaltRev(double jdUt, int calcFlag, GeoPos geo, (double, double) azAlt) {
    final (gast, eps) = _gastAndEps(jdUt);
    final az = azAlt.$1 * dd2r, alt = azAlt.$2 * dd2r, f = geo.lat * dd2r;
    final x = math.cos(az) * math.cos(alt), y = math.sin(az) * math.cos(alt), z = math.sin(alt);
    // Rotate horizon (x south, y west, z zenith) to hour angle / declination.
    final xh = x * math.sin(f) + z * math.cos(f);
    final zh = -x * math.cos(f) + z * math.sin(f);
    final ha = math.atan2(y, xh) / dd2r;
    final dec = math.asin(zh.clamp(-1.0, 1.0)) / dd2r;
    final ra = norm360(gast + geo.lon - ha);
    if (calcFlag != SeConst.hor2ecl) return (ra, dec);
    return _equToEcl(ra, dec, eps);
  }

  static (double, double) _eclToEqu(double lon, double lat, double eps) {
    final l = lon * dd2r, b = lat * dd2r, e = eps * dd2r;
    final x = math.cos(b) * math.cos(l), y = math.cos(b) * math.sin(l), z = math.sin(b);
    final y2 = y * math.cos(e) - z * math.sin(e), z2 = y * math.sin(e) + z * math.cos(e);
    return (norm360(math.atan2(y2, x) / dd2r), math.asin(z2) / dd2r);
  }

  static (double, double) _equToEcl(double ra, double dec, double eps) {
    final a = ra * dd2r, d = dec * dd2r, e = eps * dd2r;
    final x = math.cos(d) * math.cos(a), y = math.cos(d) * math.sin(a), z = math.sin(d);
    final y2 = y * math.cos(e) + z * math.sin(e), z2 = -y * math.sin(e) + z * math.cos(e);
    return (norm360(math.atan2(y2, x) / dd2r), math.asin(z2) / dd2r);
  }

  @override
  double? riseTrans(double jdUt, int body, int epheFlags, int rsmi, GeoPos geo,
          {double? pressure, double temperature = 20, String? star, double horizon = 0}) =>
      findRiseTrans(this, jdUt, body, epheFlags, rsmi, geo,
          pressure: pressure, temperature: temperature, star: star, horizon: horizon);
}

double norm360(double x) {
  final r = x % 360.0;
  return r >= 360.0 ? r - 360.0 : r;
}
