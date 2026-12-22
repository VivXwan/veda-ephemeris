// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Civil time: UTC with its leap seconds, time zones, the equation of time,
/// local mean and local apparent time.
library;

import 'ephemeris.dart';

/// A calendar date with a clock time. [second] reaches 60 and more only
/// inside a leap second.
typedef CivilTime = ({int year, int month, int day, int hour, int minute, double second});

/// Days (as yyyymmdd) at the end of which a leap second was inserted (IERS
/// Bulletin C). UTC stood 10 s behind TAI from 1972-01-01.
const List<int> _leapDays = [
  19720630, 19721231, 19731231, 19741231, 19751231, 19761231, 19771231, 19781231, 19791231, 19810630, 19820630,
  19830630, 19850630, 19871231, 19891231, 19901231, 19920630, 19930630, 19940630, 19951231, 19970630, 19981231,
  20051231, 20081231, 20120630, 20150630, 20161231, //
];

final List<int> _addedLeapDays = [];

/// Adds a leap second announced after this package was published: the date at
/// whose end it comes.
void addLeapSecond(int year, int month, int day) {
  final d = year * 10000 + month * 100 + day;
  if (d <= (_addedLeapDays.isEmpty ? _leapDays.last : _addedLeapDays.last)) {
    throw ArgumentError('leap seconds are added in order, after the last known one');
  }
  _addedLeapDays.add(d);
}

/// 1972-01-01 0h: from here UTC runs in SI seconds with leap seconds.
const double _utcStart = 2441317.5;

/// The day of the week of a Julian day: 0 = Monday … 6 = Sunday.
int dayOfWeek(double jd) => (jd + 0.5).floor() % 7;

/// Splits an angle or a number of hours into sign, whole units, minutes and
/// seconds, rounded to [decimals] of a second (carried upwards, so that 60
/// never appears).
({int sign, int units, int minutes, double seconds}) splitSexagesimal(double x, {int decimals = 0}) {
  var p = 1;
  for (var i = 0; i < decimals; i++) {
    p *= 10;
  }
  final n = (x.abs() * 3600 * p).round();
  final s = n ~/ p;
  return (sign: x < 0 ? -1 : 1, units: s ~/ 3600, minutes: s ~/ 60 % 60, seconds: n % (60 * p) / p);
}

extension CivilTimeOf on Ephemeris {
  /// Whether a date exists in the calendar.
  bool isValidDate(int year, int month, int day, {bool gregorian = true}) {
    final d = revjul(julday(year, month, day, 12, gregorian: gregorian), gregorian: gregorian);
    return month >= 1 && month <= 12 && d.year == year && d.month == month && d.day == day;
  }

  /// TAI − UTC in seconds on the UTC day that begins at [jd0] (0h), from 1972.
  int _taiMinusUtc(double jd0) {
    final c = revjul(jd0 + 0.25);
    final d = c.year * 10000 + c.month * 100 + c.day;
    return 10 + _leapDays.where((x) => x < d).length + _addedLeapDays.where((x) => x < d).length;
  }

  bool _hasLeapSecond(double jd0) => _taiMinusUtc(jd0 + 1) > _taiMinusUtc(jd0);

  /// Whether the UTC day at [jd0] is one of leap-second UTC. Before 1972, and
  /// in a future where the known leap seconds leave UTC more than a second
  /// from UT1, "UTC" is read as UT1.
  bool _isUtc(double jd0) =>
      jd0 >= _utcStart && (deltaT(jd0) * 86400 - _taiMinusUtc(jd0) - 32.184).abs() <= 1;

  /// TT and UT1 (Julian days) of a UTC date and time (`swe_utc_to_jd`).
  ({double tt, double ut1}) utcToJd(int year, int month, int day, int hour, int minute, double second,
      {bool gregorian = true}) {
    if (!isValidDate(year, month, day, gregorian: gregorian)) {
      throw EphemerisException('no such date: $year-$month-$day');
    }
    if (hour < 0 || hour > 23 || minute < 0 || minute > 59 || second < 0 || second >= 61) {
      throw EphemerisException('no such time: $hour:$minute:$second');
    }
    final jd0 = julday(year, month, day, 0, gregorian: gregorian);
    final utc = _isUtc(jd0);
    if (second >= 60 && !(utc && hour == 23 && minute == 59 && _hasLeapSecond(jd0))) {
      throw EphemerisException('no leap second at $year-$month-$day $hour:$minute');
    }
    final s = hour * 3600 + minute * 60 + second;
    if (!utc) {
      final ut = jd0 + s / 86400;
      return (tt: ut + deltaT(ut), ut1: ut);
    }
    final tt = jd0 + (s + _taiMinusUtc(jd0) + 32.184) / 86400;
    return (tt: tt, ut1: ttToUt(tt));
  }

  /// UT1 of a TT Julian day.
  double ttToUt(double jdTt) {
    var ut = jdTt - deltaT(jdTt);
    for (var i = 0; i < 3; i++) {
      ut = jdTt - deltaT(ut);
    }
    return ut;
  }

  /// UTC of a TT Julian day (`swe_jdet_to_utc`).
  CivilTime ttToUtc(double jdTt, {bool gregorian = true}) => _utc(jdTt, ttToUt(jdTt), gregorian);

  /// UTC of a UT1 Julian day (`swe_jdut1_to_utc`).
  CivilTime ut1ToUtc(double jdUt1, {bool gregorian = true}) => _utc(jdUt1 + deltaT(jdUt1), jdUt1, gregorian);

  CivilTime _utc(double tt, double ut, bool gregorian) {
    var jd0 = (ut + 0.5).floorToDouble() - 0.5;
    if (!_isUtc(jd0)) return _clock(jd0, (ut - jd0) * 86400, 0, gregorian);
    // The UTC day may differ from the UT1 day by one within a second of 0h.
    double seconds(double day) => (tt - day) * 86400 - _taiMinusUtc(day) - 32.184;
    if (seconds(jd0) < 0) {
      jd0 -= 1;
    } else if (seconds(jd0) >= 86400 + (_hasLeapSecond(jd0) ? 1 : 0)) {
      jd0 += 1;
    }
    return _clock(jd0, seconds(jd0), _hasLeapSecond(jd0) ? 1 : 0, gregorian);
  }

  CivilTime _clock(double jd0, double s, int leap, bool gregorian) {
    final d = revjul(jd0 + 0.25, gregorian: gregorian);
    final m = (s / 60).floor().clamp(0, 1439);
    assert(s < 86400 + leap + 1e-3);
    return (year: d.year, month: d.month, day: d.day, hour: m ~/ 60, minute: m % 60, second: s - m * 60);
  }

  /// Takes a zone's clock time to UTC, [zone] in hours east of Greenwich
  /// (`swe_utc_time_zone`); with −[zone], UTC to the zone's time.
  CivilTime utcTimeZone(CivilTime t, double zone, {bool gregorian = true}) {
    // Whole seconds of the clock stay out of floating point; the second
    // itself (60 in a leap second) is only carried if the zone has seconds.
    final zs = (zone * 3600).round();
    var second = t.second;
    var minutes = t.hour * 60 + t.minute - zs ~/ 60;
    final rest = zs.remainder(60);
    if (rest != 0) {
      second -= rest;
      minutes += (second / 60).floor();
      second -= 60 * (second / 60).floor();
    }
    final d = revjul(julday(t.year, t.month, t.day, 6, gregorian: gregorian) + (minutes / 1440).floor(), gregorian: gregorian);
    final m = minutes % 1440;
    return (year: d.year, month: d.month, day: d.day, hour: m ~/ 60, minute: m % 60, second: second);
  }

  /// Equation of time in days: local apparent minus local mean time at UT
  /// [jdUt] (`swe_time_equ`).
  double equationOfTime(double jdUt) {
    final ra = calc(jdUt + deltaT(jdUt), SeBody.sun, SeFlag.equatorial).longitude;
    final apparent = siderealTime(jdUt) * 15 - ra + 180; // the Sun's hour angle + 12h
    final mean = (jdUt + 0.5) % 1 * 360;
    return ((apparent - mean + 540) % 360 - 180) / 360;
  }

  /// Local apparent time (a Julian day) of the local mean time [jdLmt] at
  /// [lonEast] (`swe_lmt_to_lat`).
  double localMeanToApparent(double jdLmt, double lonEast) => jdLmt + equationOfTime(jdLmt - lonEast / 360);

  /// Local mean time of the local apparent time [jdLat] at [lonEast]
  /// (`swe_lat_to_lmt`).
  double localApparentToMean(double jdLat, double lonEast) {
    var lmt = jdLat;
    for (var i = 0; i < 4; i++) {
      lmt = jdLat - equationOfTime(lmt - lonEast / 360);
    }
    return lmt;
  }
}
