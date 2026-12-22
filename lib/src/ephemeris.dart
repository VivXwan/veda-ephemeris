// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// The astronomy interface.
///
/// Its calls mirror the widely used Swiss Ephemeris C API (`swe_calc`,
/// `swe_fixstar2`, `swe_houses`, `swe_rise_trans`, …) so that code written
/// against that API maps one to one; the flag values below are that API's
/// public constants. [VjEphemeris] is the pure-Dart implementation.
library;

/// Flag and constant values (the Swiss Ephemeris API's public constants).
abstract final class SeFlag {
  static const int swieph = 2;
  static const int truePos = 0x10;
  static const int noNut = 0x40;
  static const int speed = 0x100;
  static const int noGDefl = 0x200;
  static const int noAberr = 0x400;
  static const int equatorial = 0x800;
  static const int topoctr = 0x8000;
  static const int sidereal = 0x10000;
}

abstract final class SeConst {
  static const int calcRise = 1;
  static const int calcSet = 2;
  static const int calcMTransit = 4;
  static const int calcITransit = 8;
  static const int bitDiscCenter = 0x100;
  static const int bitNoRefraction = 0x200;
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
  static const int sidbitSsyPlane = 0x200;
  static const int sidbitUserUt = 0x400;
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
  const HousesResult(this.cusps, this.ascmc);

  /// cusps[1..12]; cusps[0] is unused (Swiss Ephemeris convention).
  final List<double> cusps;

  /// ascmc[0] ascendant, [1] MC, [2] ARMC, [3] vertex, …
  final List<double> ascmc;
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

  /// `swe_calc`. Throws if the ephemeris files are missing (no silent
  /// fallback to a less precise model).
  CalcResult calc(double jdEt, int body, int flags);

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

  /// `swe_houses` (tropical). [geo] longitude is east-positive.
  HousesResult houses(double jdUt, double lat, double lonEast, String hsys);

  /// `swe_house_pos`: where a point (tropical ecliptic longitude and
  /// latitude of date) stands in the houses, 1 ≤ p < 13; 4.5 is the middle
  /// of house 4. Throws [ArgumentError] where the system has no answer: a
  /// point that never rises or sets, in Placidus, Koch or Polich-Page (and
  /// some others in Koch at high latitudes).
  double housePos(double jdUt, double lat, double lonEast, String hsys, double bodyLon, double bodyLat);

  /// `swe_rise_trans`. Returns null when the body does not rise or set
  /// (circumpolar).
  double? riseTrans(double jdUt, int body, int epheFlags, int rsmi, GeoPos geo,
      {double pressure = 1013.25, double temperature = 20});

  /// `swe_azalt`: returns (azimuth, true altitude, apparent altitude).
  (double, double, double) azalt(double jdUt, int calcFlag, GeoPos geo, double pressure,
      double temperature, (double, double, double) pos);

  /// `swe_azalt_rev`: returns (longitude, latitude) or (RA, dec).
  (double, double) azaltRev(double jdUt, int calcFlag, GeoPos geo, (double, double) azAlt);

  double refrac(double altitude, double pressure, double temperature, int calcFlag);
}
