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
import '../vje.dart';
import 'ayanamsa_modes.dart';
import 'deltat.dart' as dt;
import 'erfa.dart';
import 'erfa.dart' as erfa show nutation;
import 'houses.dart';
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
  factory VjEphemeris.fromBytes({required Iterable<Uint8List> packs, String? starsCsv}) {
    final store = VjeStore();
    for (final p in packs) {
      store.add(VjePack(p));
    }
    return VjEphemeris(store, stars: starsCsv == null ? null : StarCatalogue.parse(starsCsv));
  }

  /// The fixed-star catalogue (assets/stars/stars.csv).
  final StarCatalogue? stars;

  final VjeStore store;
  late final Reducer _reducer = Reducer(store);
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
  double deltaT(double jdUt) => (deltaTModel ?? dt.deltaTDays)(jdUt);

  // ------------------------------------------------------------- positions

  @override
  void setTopo(GeoPos pos) {
    _topo = pos;
    _anchorJd = null;
  }

  static const int _supportedFlags = SeFlag.swieph | SeFlag.truePos | SeFlag.noNut | SeFlag.speed |
      SeFlag.noGDefl | SeFlag.noAberr | SeFlag.equatorial | SeFlag.topoctr | SeFlag.sidereal;

  @override
  CalcResult calc(double jdEt, int body, int flags) {
    final unsupported = flags & ~_supportedFlags;
    if (unsupported != 0) throw EphemerisException('unsupported flags 0x${unsupported.toRadixString(16)}');
    if (!store.covers(jdEt)) throw VjeRangeError(jdEt);
    final p0 = _position(jdEt, body, flags);
    if (flags & SeFlag.speed == 0) return CalcResult([p0.$1, p0.$2, p0.$3, 0, 0, 0], flags);
    // The true node depends on the Moon's velocity, which steps very slightly
    // where data segments join: a wider step keeps that out of its speed.
    final h = switch (body) { 1 => 0.0005, 11 => 0.05, _ => 0.005 };
    final pm = _position(jdEt - h, body, flags), pp = _position(jdEt + h, body, flags);
    double wrap(double d) => d > 180 ? d - 360 : (d < -180 ? d + 360 : d);
    return CalcResult([
      p0.$1,
      p0.$2,
      p0.$3,
      wrap(pp.$1 - pm.$1) / (2 * h),
      (pp.$2 - pm.$2) / (2 * h),
      (pp.$3 - pm.$3) / (2 * h),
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
        _ => throw EphemerisException('unsupported body $body'),
      };

  /// (lon or RA, lat or dec, distance) in degrees and AU.
  (double, double, double) _position(double jd, int body, int flags) {
    final sidereal = flags & SeFlag.sidereal != 0;
    final equatorial = flags & SeFlag.equatorial != 0;
    // Sidereal output is measured from the mean equinox (no nutation).
    final nutation = flags & SeFlag.noNut == 0 && !sidereal;
    final (double, double, double) p;
    if (body == 10 || body == 11 || body == 12) {
      final n = body == 12 ? _meanApogee(jd, nutation) : _node(jd, body == 11, nutation);
      p = equatorial ? _eclipticToEquatorial(jd, n, nutation) : n;
    } else {
      final geometric = flags & SeFlag.truePos != 0;
      final c = Corrections(
        lightTime: !geometric,
        deflection: !geometric && flags & SeFlag.noGDefl == 0,
        aberration: !geometric && flags & SeFlag.noAberr == 0,
        nutation: nutation,
        frame: equatorial ? Frame.equatorOfDate : Frame.eclipticOfDate,
      );
      final (obs, obsVel) = flags & SeFlag.topoctr != 0 ? _observer(jd) : (null, null);
      final pl = _reducer.place(_target(body), jd, c, observer: obs, observerVel: obsVel);
      p = (pl.lon, pl.lat, pl.dist);
    }
    // Equatorial output ignores the sidereal zodiac (mean equator of date).
    if (!sidereal || equatorial) return p;
    if (_projected) return _onPlane(jd, _eclipticOfDateToIcrs(jd, p));
    return (norm360(p.$1 - getAyanamsa(jd)), p.$2, p.$3);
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
  bool get _projected => _ssy || epochEclipticModes.contains(_sidMode);

  (double, double, double) _onPlane(double jd, Vec3 icrs) {
    if (!_ssy) return _onEpochEcliptic(icrs);
    final p = _onSsyPlane(icrs);
    return _anchor == null ? p : (norm360(p.$1 - _anchorShift(jd)), p.$2, p.$3);
  }

  /// (lon, lat, dist) on the mean ecliptic and equinox of the mode's epoch.
  (double, double, double) _onEpochEcliptic(Vec3 icrs) {
    final m = epochModes[_sidMode]!, epj = julianEpoch(m.t0);
    final v = mxv(rx(ltpObliquity(epj)), mxv(ltpb(epj), icrs));
    final r = mod(v);
    return (norm360(math.atan2(v[1], v[0]) / dd2r - m.ayanamsa0), math.asin(v[2] / r) / dd2r, r);
  }

  /// (lon, lat, dist) on the plane, measured from the mode's zero point:
  /// the vernal point of the mode's epoch on the plane, plus its ayanamsa
  /// there (fixed by black-box comparison with SE's output).
  (double, double, double) _onSsyPlane(Vec3 icrs) {
    final zero = _ssyZero ??= () {
      final (t0, a0) = switch (_sidMode) {
        14 => (aldebaranEpoch, _aldebaran0 ??= _aldebaranAyanamsa()),
        _ => (_epochMode!.t0, _epochMode!.ayanamsa0),
      };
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
    final moon = _reducer.geocentricMoon(jd);
    final epj = julianEpoch(jd);
    final m = mxm(rx(ltpObliquity(epj)), ltpb(epj));
    final hh = cross(mxv(m, moon.pos), mxv(m, moon.vel));
    return (norm360(math.atan2(hh[0], -hh[1]) * 180 / math.pi + dpsi), 0.0, mod(moon.pos));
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
    final unsupported = flags & ~_supportedFlags;
    if (unsupported != 0) throw EphemerisException('unsupported flags 0x${unsupported.toRadixString(16)}');
    final s = _findStar(star);
    if (!store.covers(jdEt)) throw VjeRangeError(jdEt);
    (double, double, double) at(double jd) {
      final sidereal = flags & SeFlag.sidereal != 0;
      final geometric = flags & SeFlag.truePos != 0;
      final c = Corrections(
        lightTime: false,
        deflection: !geometric && flags & SeFlag.noGDefl == 0,
        aberration: !geometric && flags & SeFlag.noAberr == 0,
        nutation: flags & SeFlag.noNut == 0 && !sidereal,
        frame: flags & SeFlag.equatorial != 0 ? Frame.equatorOfDate : Frame.eclipticOfDate,
      );
      final (obs, obsVel) = flags & SeFlag.topoctr != 0 ? _observer(jd) : (null, null);
      final equatorial = flags & SeFlag.equatorial != 0;
      if (sidereal && _projected && !equatorial) {
        return _onPlane(jd, _starIcrs(s, jd, flags));
      }
      final v = _reducer.starVector(s.barycentric(jd), jd, c, observer: obs, observerVel: obsVel);
      final r = mod(v);
      var lon = norm360(math.atan2(v[1], v[0]) / dd2r);
      if (sidereal && !equatorial) lon = norm360(lon - getAyanamsa(jd));
      return (lon, math.asin(v[2] / r) / dd2r, r);
    }

    final p0 = at(jdEt);
    if (flags & SeFlag.speed == 0) return CalcResult([p0.$1, p0.$2, p0.$3, 0, 0, 0], flags);
    const h = 1.0;
    final pm = at(jdEt - h), pp = at(jdEt + h);
    double wrap(double d) => d > 180 ? d - 360 : (d < -180 ? d + 360 : d);
    return CalcResult(
        [p0.$1, p0.$2, p0.$3, wrap(pp.$1 - pm.$1) / (2 * h), (pp.$2 - pm.$2) / (2 * h), (pp.$3 - pm.$3) / (2 * h)], flags);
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

  /// Modes on which [ssyPlaneBit] acts. As in Swiss Ephemeris the others
  /// ignore it: J2000, J1900 and B1950 keep their epoch's ecliptic, and the
  /// star-anchored and Galactic Centre modes have no epoch to start from.
  static const Set<int> _ssyModes = {0, 1, 2, 3, 4, 5, 6, 7, 8, 14, 15, 16, 255};

  @override
  void setSidMode(int mode, {double t0 = 0, double ayanT0 = 0}) {
    final bits = mode & ~0xff, base = mode & 0xff;
    final allowedBits = base == userSidMode ? ssyPlaneBit | userUtBit : ssyPlaneBit;
    if (bits & ~allowedBits != 0) {
      throw EphemerisException('sidereal option bits 0x${(bits & ~allowedBits).toRadixString(16)} are not supported');
    }
    if (!epochModes.containsKey(base) && !starModes.containsKey(base) && base != 14 && base != 17 && base != userSidMode) {
      throw EphemerisException('sidereal mode $base is not supported');
    }
    final ssy = bits & ssyPlaneBit != 0 && _ssyModes.contains(base);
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
      if (!store.covers(jd)) throw VjeRangeError(jd);
      lon = _onSsyPlane(_starIcrs(_findStar(a.star), jd, a.flags)).$1;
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
    // 17: Sgr A* at 0° Sagittarius, apparent (aberration, deflection) on the
    // mean ecliptic of date.
    const gc = Star(0, 'Galactic Center', '', '', sgrARa, sgrADec, sgrAPmRa, sgrAPmDec, 0.125, 0, 0);
    final v = _reducer.starVector(gc.barycentric(jdEt - (dj00 - hipparcosEpoch)), jdEt,
        const Corrections(lightTime: false, nutation: false));
    return norm360(math.atan2(v[1], v[0]) / dd2r - 240);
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

  @override
  HousesResult houses(double jdUt, double lat, double lonEast, String hsys) {
    final (gast, eps) = _gastAndEps(jdUt);
    final h = computeHouses(norm360(gast + lonEast), lat, eps, hsys);
    return HousesResult(h.cusps, h.ascmc);
  }

  @override
  double housePos(double jdUt, double lat, double lonEast, String hsys, double bodyLon, double bodyLat) {
    final (gast, eps) = _gastAndEps(jdUt);
    return computeHousePos(norm360(gast + lonEast), lat, eps, hsys, bodyLon, bodyLat);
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

  /// Rise, set or meridian transit after [jdUt] (UT). The body's apparent
  /// or true place follows [epheFlags] (TRUEPOS honoured). Returns null when
  /// the body does not rise or set within two days.
  @override
  double? riseTrans(double jdUt, int body, int epheFlags, int rsmi, GeoPos geo,
      {double pressure = 1013.25, double temperature = 20}) {
    final event = rsmi & 0xf;
    final flags = (epheFlags & ~SeFlag.speed) | SeFlag.equatorial;
    if (flags & SeFlag.topoctr != 0) setTopo(geo);
    // Altitude (or hour-angle function for transits) at UT t.
    double hourAngle(double t) {
      final (gast, _) = _gastAndEps(t);
      final p = calc(t + deltaT(t), body, flags).values;
      return (gast + geo.lon - p[0] + 540) % 360 - 180; // (−180, 180]
    }

    double altitude(double t) {
      final (gast, _) = _gastAndEps(t);
      final p = calc(t + deltaT(t), body, flags).values;
      final ha = (gast + geo.lon - p[0]) * dd2r, d = p[1] * dd2r, f = geo.lat * dd2r;
      var alt = math.asin(math.sin(f) * math.sin(d) + math.cos(f) * math.cos(d) * math.cos(ha)) / dd2r;
      // Seen from the observer: horizontal parallax (WGS84 equatorial radius).
      if (flags & SeFlag.topoctr == 0) {
        alt -= math.asin(wgs84A / 1000 / (p[2] * auKm)) / dd2r * math.cos(alt * dd2r);
      }
      if (rsmi & SeConst.bitDiscCenter == 0) {
        // Upper limb: the body's angular radius (Sun 696,000 km, Moon 1,737.4 km).
        final radiusKm = body == 1 ? 1737.4 : 696000.0;
        alt += math.asin(radiusKm / (p[2] * auKm)) / dd2r;
      }
      return alt;
    }

    final double target;
    final double Function(double) f;
    if (event == SeConst.calcMTransit || event == SeConst.calcITransit) {
      final off = event == SeConst.calcMTransit ? 0.0 : 180.0;
      f = (t) => (hourAngle(t) - off + 540) % 360 - 180;
      target = 0;
    } else if (rsmi & SeConst.bitNoRefraction != 0) {
      f = altitude;
      target = 0;
    } else {
      // The apparent (refracted) altitude reaches the horizon.
      f = (t) => refrac(altitude(t), pressure, temperature, SeConst.trueToApp);
      target = 0;
    }
    final rising = event == SeConst.calcRise;
    final transit = event == SeConst.calcMTransit || event == SeConst.calcITransit;
    const step = 1 / 48;
    var a = jdUt, fa = f(a) - target;
    for (var i = 0; i < 96 * 2; i++) {
      final b = a + step;
      final fb = f(b) - target;
      final crosses = transit
          ? (fa < 0 && fb >= 0 && (fb - fa).abs() < 90)
          : (rising ? (fa < 0 && fb >= 0) : (fa > 0 && fb <= 0));
      if (crosses) {
        var lo = a, hi = b, flo = fa;
        while (hi - lo > 1e-9) {
          final m = (lo + hi) / 2;
          final fm = f(m) - target;
          if ((fm < 0) == (flo < 0)) {
            lo = m;
            flo = fm;
          } else {
            hi = m;
          }
        }
        return (lo + hi) / 2;
      }
      a = b;
      fa = fb;
    }
    return null;
  }
}

double norm360(double x) {
  final r = x % 360.0;
  return r >= 360.0 ? r - 360.0 : r;
}
