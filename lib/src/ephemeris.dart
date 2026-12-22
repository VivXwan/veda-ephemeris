// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// The astronomy interface.
///
/// Its calls mirror the widely used Swiss Ephemeris C API (`swe_calc`,
/// `swe_fixstar2`, `swe_houses`, `swe_rise_trans`, …) so that code written
/// against that API maps one to one; the flag values below are that API's
/// public constants. [VjEphemeris] is the pure-Dart implementation.
library;

import 'vj/stars.dart' show Star;

/// Flag and constant values (the Swiss Ephemeris API's public constants).
abstract final class SeFlag {
  static const int swieph = 2;

  /// In [CalcResult.returnFlags] only: the place comes from formulas and is
  /// approximate (see `FormulaUse`). The bit of Swiss Ephemeris' Moshier mode.
  static const int approximate = 4;

  /// Seen from the Sun.
  static const int helctr = 8;
  static const int truePos = 0x10;

  /// Mean equator / ecliptic of J2000.0 instead of the date's.
  static const int j2000 = 0x20;
  static const int noNut = 0x40;
  static const int speed = 0x100;
  static const int noGDefl = 0x200;
  static const int noAberr = 0x400;

  /// Light time only: [noGDefl] | [noAberr].
  static const int astrometric = 0x600;
  static const int equatorial = 0x800;

  /// x, y, z (AU) instead of longitude, latitude, distance.
  static const int xyz = 0x1000;

  /// Angles in radians instead of degrees.
  static const int radians = 0x2000;

  /// Seen from the solar system's barycentre.
  static const int baryctr = 0x4000;
  static const int topoctr = 0x8000;
  static const int sidereal = 0x10000;

  /// Without the bias between the ICRS and the J2000 frame.
  static const int icrs = 0x20000;
}

/// Body numbers of `calc`.
abstract final class SeBody {
  /// Obliquity and nutation instead of a body: `values` = [true obliquity,
  /// mean obliquity, nutation in longitude, nutation in obliquity, 0, 0].
  static const int eclNut = -1;
  static const int sun = 0;
  static const int moon = 1;
  static const int mercury = 2;
  static const int venus = 3;
  static const int mars = 4;
  static const int jupiter = 5;
  static const int saturn = 6;
  static const int uranus = 7;
  static const int neptune = 8;
  static const int pluto = 9;
  static const int meanNode = 10;
  static const int trueNode = 11;

  /// Mean lunar apogee (mean Lilith).
  static const int meanApogee = 12;

  /// Osculating lunar apogee ("true" Lilith).
  static const int osculatingApogee = 13;
  static const int earth = 14;

  /// Interpolated ("natural") lunar apogee and perigee.
  static const int naturalApogee = 21;
  static const int naturalPerigee = 22;
}

/// Which nodes and apsides [Ephemeris.nodesApsides] gives.
abstract final class NodeMethod {
  /// Mean ones for the Moon and Mercury to Neptune, osculating otherwise.
  static const int mean = 1;
  static const int osculating = 2;

  /// Osculating, from the motion about the solar system's barycentre for
  /// bodies beyond Jupiter. With [mean], mean ones where they exist.
  static const int osculatingBarycentric = 4;

  /// The orbit's empty focus instead of the aphelion (combine by `|`).
  static const int secondFocus = 256;
}

/// The nodes and apsides of an orbit, each as [Ephemeris.calc] gives a body.
typedef NodesApsides = ({CalcResult ascending, CalcResult descending, CalcResult perihelion, CalcResult aphelion});

/// Osculating (Kepler) elements on the mean ecliptic of J2000.0; angles in
/// degrees, distances in AU.
final class OrbitalElements {
  const OrbitalElements({
    required this.semiMajorAxis,
    required this.eccentricity,
    required this.inclination,
    required this.ascendingNode,
    required this.argumentOfPeriapsis,
    required this.longitudeOfPeriapsis,
    required this.meanAnomaly,
    required this.trueAnomaly,
    required this.eccentricAnomaly,
    required this.meanLongitude,
    required this.siderealPeriod,
    required this.meanDailyMotion,
    required this.tropicalPeriod,
    required this.synodicPeriod,
    required this.periapsisPassage,
    required this.periapsisDistance,
    required this.apoapsisDistance,
  });

  final double semiMajorAxis, eccentricity, inclination, ascendingNode, argumentOfPeriapsis, longitudeOfPeriapsis;
  final double meanAnomaly, trueAnomaly, eccentricAnomaly, meanLongitude;

  /// Sidereal and tropical periods in tropical years.
  final double siderealPeriod, tropicalPeriod;

  /// Degrees per day.
  final double meanDailyMotion;

  /// Days; negative for a body faster than the Earth.
  final double synodicPeriod;

  /// Moment (TT Julian day) of the periapsis passage nearest before.
  final double periapsisPassage;
  final double periapsisDistance, apoapsisDistance;
}

abstract final class SeConst {
  static const int calcRise = 1;
  static const int calcSet = 2;
  static const int calcMTransit = 4;
  static const int calcITransit = 8;
  static const int bitDiscCenter = 0x100;
  static const int bitNoRefraction = 0x200;

  /// The geocentric place with its ecliptic latitude set to 0.
  static const int bitGeoctrNoEclLat = 0x80;
  static const int bitCivilTwilight = 0x400;
  static const int bitNauticTwilight = 0x800;
  static const int bitAstroTwilight = 0x1000;

  /// The lower limb instead of the upper.
  static const int bitDiscBottom = 0x2000;

  /// The disc at its mean size whatever the distance.
  static const int bitFixedDiscSize = 0x4000;

  /// Rising as Indian astronomy defines it.
  static const int bitHinduRising = bitDiscCenter | bitNoRefraction | bitGeoctrNoEclLat;
  static const int ecl2hor = 0;
  static const int hor2ecl = 0;
  static const int trueToApp = 0;
  static const int appToTrue = 1;
  static const int sidmFagan = 0;
  static const int sidmLahiri = 1;
  static const int sidmJ2000 = 18;
  static const int sidmJ1900 = 19;
  static const int sidmB1950 = 20;
  static const int sidmTrueCitra = 27;
  static const int sidmTrueRevati = 28;
  static const int sidmTruePushya = 29;
  static const int sidmTrueMula = 35;
  static const int sidmUser = 255;

  /// Coordinates on the ecliptic of the mode's epoch instead of the date's.
  static const int sidbitEclT0 = 0x100;

  /// Coordinates on the ecliptic of date, for the modes (18–20, 34) that
  /// otherwise use their epoch's.
  static const int sidbitEclDate = 0x800;
  static const int sidbitSsyPlane = 0x200;
  static const int sidbitUserUt = 0x400;

  /// The value at the epoch as published, without the small offset Swiss
  /// Ephemeris adds by default for the change of precession models. This
  /// package always works so: accepted, without effect.
  static const int sidbitNoPrecOffset = 0x1000;
  static const int sunBody = 0;
}

/// Six values from `swe_calc` / `swe_fixstar2`: longitude (or right
/// ascension), latitude (or declination), distance and their speeds.
final class CalcResult {
  const CalcResult(this.values, this.returnFlags);

  final List<double> values;
  final int returnFlags;

  double get longitude => values[0];
  double get latitude => values[1];
  double get distance => values[2];
  double get longitudeSpeed => values[3];
  double get latitudeSpeed => values[4];
  double get distanceSpeed => values[5];
}

final class HousesResult {
  const HousesResult(this.cusps, this.ascmc, {this.cuspSpeeds, this.ascmcSpeeds});

  /// cusps[1..12] (Gauquelin sectors: [1..36]); cusps[0] is unused (Swiss
  /// Ephemeris convention).
  final List<double> cusps;

  /// ascmc[0] ascendant, [1] MC, [2] ARMC, [3] vertex, [4] equatorial
  /// ascendant, [5] co-ascendant (Koch), [6] co-ascendant (Munkasey), [7]
  /// polar ascendant (Munkasey).
  final List<double> ascmc;

  /// Degrees per day, laid out as [cusps] and [ascmc]; null unless asked for.
  final List<double>? cuspSpeeds, ascmcSpeeds;
}

/// A calendar date with fractional hours (UT or local, as passed in).
typedef CalendarDate = ({int year, int month, int day, double hour});

/// Thrown when an ephemeris call fails.
final class EphemerisException implements Exception {
  const EphemerisException(this.message);

  final String message;

  @override
  String toString() => 'EphemerisException: $message';
}

/// Geographic position: east-positive longitude, latitude, altitude in metres.
typedef GeoPos = ({double lon, double lat, double alt});

abstract interface class Ephemeris {
  /// Human-readable description, e.g. "Swiss Ephemeris 2.10.03".
  String get description;

  double julday(int year, int month, int day, double hour, {bool gregorian = true});

  CalendarDate revjul(double jd, {bool gregorian = true});

  /// ΔT in days for a UT Julian day.
  double deltaT(double jdUt);

  /// Sets ΔT to a fixed number of days for every date, or back to the model
  /// with null (`swe_set_delta_t_userdef`).
  void setDeltaT(double? days);

  /// The Moon's tidal acceleration (″/century²) that ΔT before 1955 is to
  /// agree with (`swe_set_tid_acc`); null for the value the observations were
  /// reduced with, [publishedTidalAcceleration]. No effect on a ΔT that was
  /// set or supplied.
  void setTidalAcceleration(double? value);

  /// The value in use (`swe_get_tid_acc`).
  double get tidalAcceleration;

  /// Of Stephenson, Morrison & Hohenkerk (2016).
  static const double publishedTidalAcceleration = -25.82;

  /// Sidereal time at Greenwich in hours at UT [jdUt] (`swe_sidtime`):
  /// apparent, or mean without the nutation's share if [mean].
  double siderealTime(double jdUt, {bool mean = false});

  /// `swe_calc`. Throws if the ephemeris files are missing (no silent
  /// fallback to a less precise model).
  CalcResult calc(double jdEt, int body, int flags);

  /// `swe_calc_pctr`: [body] as seen from the body [center].
  CalcResult calcFrom(double jdEt, int body, int center, int flags);

  /// `swe_nod_aps`: the nodes and apsides of [body]'s orbit, by
  /// [NodeMethod]. For the Sun, the apsides of its apparent orbit.
  NodesApsides nodesApsides(double jdEt, int body, int flags, {int method = NodeMethod.mean});

  /// `swe_get_orbital_elements`. About the Sun (the Moon: about the Earth);
  /// with `baryctr`, about the solar system's barycentre from Jupiter
  /// outwards. With [innerMasses] (the Astronomical Almanac's way,
  /// `SEFLG_ORBEL_AA`), the planets inside the orbit are added to the Sun.
  OrbitalElements orbitalElements(double jdEt, int body, int flags, {bool innerMasses = false});

  /// `swe_orbit_max_min_true_distance`: the greatest and least distance the
  /// osculating orbits allow, and the present one: from the Earth, or with
  /// `helctr` from the Sun.
  ({double max, double min, double now}) distanceRange(double jdEt, int body, int flags);

  /// The catalogue entry of a star, by name or designation.
  Star findStar(String star);

  /// `swe_fixstar2`, e.g. star `,alVir`.
  CalcResult fixstar(String star, double jdEt, int flags);

  void setSidMode(int mode, {double t0 = 0, double ayanT0 = 0});

  /// Sidereal mode that holds [star] (a catalogue name, e.g. `,alVir`) at
  /// the sidereal longitude [target].
  ///
  /// [flags] say which place of the star is held: `truePos`, `noAberr`,
  /// `noGDefl` and `topoctr` as for [fixstar] (nutation never counts). Give
  /// the flags used for the bodies to treat star and bodies alike; with none
  /// it is the apparent place, as in the True Citra family of modes.
  ///
  /// With [ssyPlane], star and bodies are both projected on the solar
  /// system's invariable plane; [getAyanamsa] is then the Fagan/Bradley
  /// value plus the star's distance from [target] in that mode.
  void setStarSidMode(String star, double target, {int flags = SeFlag.swieph, bool ssyPlane = false});

  /// The ayanamsa of the sidereal mode in use: the mean value, as sidereal
  /// positions use it, or with [nutation] the value from the true equinox
  /// (`swe_get_ayanamsa_ex`).
  double getAyanamsa(double jdEt, {bool nutation = false});

  void setTopo(GeoPos pos);

  /// `swe_houses`, `swe_houses_ex2`. [lonEast] is east-positive.
  ///
  /// [flags]: `sidereal` for the zodiac of the sidereal mode in use (on its
  /// own plane, if the mode has one), `noNut` for the mean equinox, `speed`
  /// for the speeds, `radians`. The Sunshine systems place the Sun
  /// themselves. Systems: see [houseSystemName].
  HousesResult houses(double jdUt, double lat, double lonEast, String hsys, {int flags = 0});

  /// `swe_houses_armc_ex2`: from the sidereal time at the place [armc], and
  /// the obliquity [eps] (degrees). [sunDeclination] is needed by the
  /// Sunshine systems (I, i).
  HousesResult housesArmc(double armc, double lat, double eps, String hsys, {double? sunDeclination, bool speeds = false});

  /// `swe_house_pos`: where a point (tropical ecliptic longitude and
  /// latitude of date) stands in the houses, 1 ≤ p < 13; 4.5 is the middle
  /// of house 4 (Gauquelin sectors: 1 ≤ p < 37). Throws [ArgumentError] where
  /// the system has no answer: a point that never rises or sets, in Koch or
  /// Polich-Page (and some others in Koch at high latitudes).
  double housePos(double jdUt, double lat, double lonEast, String hsys, double bodyLon, double bodyLat);

  /// The next rise, set or meridian transit after UT [jdUt], as a UT Julian
  /// day; null when there is none within two days (a circumpolar body).
  ///
  /// The body is [body], or the catalogue star [star]. [rsmi] is one of the
  /// `SeConst.calc…` events with any `SeConst.bit…` options. [pressure] (hPa)
  /// defaults to the standard pressure at the observer's height;
  /// [temperature] is in °C. [horizon] is the apparent height of the local
  /// horizon where the body rises or sets, in degrees (negative for the dip
  /// of a sea horizon seen from a height).
  double? riseTrans(double jdUt, int body, int epheFlags, int rsmi, GeoPos geo,
      {double? pressure, double temperature = 20, String? star, double horizon = 0});

  /// `swe_azalt`: returns (azimuth, true altitude, apparent altitude).
  (double, double, double) azalt(double jdUt, int calcFlag, GeoPos geo, double pressure,
      double temperature, (double, double, double) pos);

  /// `swe_azalt_rev`: returns (longitude, latitude) or (RA, dec).
  (double, double) azaltRev(double jdUt, int calcFlag, GeoPos geo, (double, double) azAlt);

  double refrac(double altitude, double pressure, double temperature, int calcFlag);
}
