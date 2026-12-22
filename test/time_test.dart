// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// UTC, time zones, the equation of time, sidereal time. Fixed values marked
// SE are Swiss Ephemeris 2.10.03 output.
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  setUpAll(() => e = VjEphemeris(bundledStore()));

  test('UTC to TT and UT1, in and out of a leap second (SE)', () {
    final a = e.utcToJd(1999, 7, 4, 12, 30, 15);
    expect(a.tt, closeTo(2451364.021749815, 1e-9));
    expect(a.ut1, closeTo(2451364.0210129498, 1e-7));
    final b = e.utcToJd(2016, 12, 31, 23, 59, 60.5);
    expect(b.tt, closeTo(2457754.5007949541, 1e-9));
    // One second on, across the leap second.
    final c = e.utcToJd(2017, 1, 1, 0, 0, 0.5);
    expect((c.tt - b.tt) * 86400, closeTo(1, 1e-4));
  });

  test('TT and UT1 back to UTC', () {
    final leap = e.ttToUtc(e.utcToJd(2016, 12, 31, 23, 59, 60.5).tt);
    expect((leap.year, leap.month, leap.day, leap.hour, leap.minute), (2016, 12, 31, 23, 59));
    expect(leap.second, closeTo(60.5, 1e-4));
    for (final (y, m, d) in [(1700, 3, 1), (1955, 1, 1), (1972, 1, 1), (1999, 12, 31), (2023, 6, 15), (2400, 2, 29)]) {
      final j = e.utcToJd(y, m, d, 23, 59, 30);
      for (final t in [e.ttToUtc(j.tt), e.ut1ToUtc(j.ut1)]) {
        expect((t.year, t.month, t.day, t.hour, t.minute), (y, m, d, 23, 59));
        expect(t.second, closeTo(30, 1e-3));
      }
    }
  });

  test('dates and times that do not exist are refused', () {
    expect(e.isValidDate(1900, 2, 29), isFalse);
    expect(e.isValidDate(1900, 2, 29, gregorian: false), isTrue);
    expect(() => e.utcToJd(2023, 2, 30, 0, 0, 0), throwsA(isA<EphemerisException>()));
    expect(() => e.utcToJd(2023, 6, 30, 23, 59, 60), throwsA(isA<EphemerisException>()));
  });

  test('time zones', () {
    final t = e.utcTimeZone((year: 2024, month: 3, day: 1, hour: 2, minute: 15, second: 7.25), 5.5);
    expect(t, (year: 2024, month: 2, day: 29, hour: 20, minute: 45, second: 7.25));
    expect(e.utcTimeZone(t, -5.5), (year: 2024, month: 3, day: 1, hour: 2, minute: 15, second: 7.25));
    // The leap second as clocks in India showed it.
    final l = e.utcTimeZone((year: 2016, month: 12, day: 31, hour: 23, minute: 59, second: 60.5), -5.5);
    expect(l, (year: 2017, month: 1, day: 1, hour: 5, minute: 29, second: 60.5));
  });

  test('equation of time and sidereal time (SE)', () {
    expect(e.equationOfTime(2451545), closeTo(-0.0022814253921, 1e-7));
    expect(e.siderealTime(2451545), closeTo(18.697138162535, 1e-7));
    final lat = e.localMeanToApparent(2451545.2, 80);
    expect(e.localApparentToMean(lat, 80), closeTo(2451545.2, 1e-9));
  });

  test('a ΔT of one\u2019s own', () {
    final model = e.deltaT(2451545);
    e.setDeltaT(0.01);
    expect(e.deltaT(2451545), 0.01);
    e.setDeltaT(null);
    expect(e.deltaT(2451545), model);
  });

  test('days of the week and sexagesimal parts', () {
    expect(dayOfWeek(e.julday(2024, 1, 1, 0)), 0); // a Monday
    expect(dayOfWeek(e.julday(2000, 1, 1, 23)), 5); // a Saturday
    expect(splitSexagesimal(-12.9999999), (sign: -1, units: 13, minutes: 0, seconds: 0.0));
    expect(splitSexagesimal(1.5 + 0.25 / 3600, decimals: 2), (sign: 1, units: 1, minutes: 30, seconds: 0.25));
  });
}
