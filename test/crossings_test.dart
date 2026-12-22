// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const j2000 = 2451545.0;
  const f = SeFlag.swieph;

  setUpAll(() => e = VjEphemeris(bundledStore()));

  double off(double a, double b) {
    final d = (a - b) % 360;
    return d > 180 ? 360 - d : d;
  }

  test('AngleSearch.next: forward, backward, across 0°', () {
    double q(double t) => (350 + t) % 360; // 1° a day
    expect(AngleSearch.next(q, 5, 0, stepDays: 3), closeTo(15, 1e-6));
    expect(AngleSearch.next(q, 5, 100, stepDays: 3, backward: true), closeTo(15, 1e-6));
    expect(AngleSearch.next(q, 350, 0, stepDays: 3), 0); // already there
    expect(AngleSearch.next(q, 5, 0, stepDays: 3, toleranceDays: 1e-30), closeTo(15, 1e-9));
    expect(() => AngleSearch.next((_) => 10, 5, 0, stepDays: 1), throwsA(isA<CrossingNotFound>()));
    expect(() => AngleSearch.next(q, 5, 0, stepDays: 0), throwsArgumentError);
  });

  test('AngleSearch.all: every target, nothing at the opposite point', () {
    double q(double t) => (350 + t) % 360;
    final r = AngleSearch.all(q, [0, 30, 185], 0, 100, stepDays: 1);
    expect(r.map((x) => x.$2), [0, 30]);
    expect(r[0].$1, closeTo(10, 1e-5));
    expect(r[1].$1, closeTo(40, 1e-5));
  });

  test('the Sun: equinox of March 2000, 07:35 UT', () {
    final t = e.crossing(0, 0, j2000, f);
    final c = e.revjul(t - e.deltaT(t));
    expect((c.year, c.month, c.day), (2000, 3, 20));
    expect(c.hour, closeTo(7 + 35 / 60, 1 / 60));
    expect(e.crossing(0, 0, t + 5, f, backward: true), closeTo(t, 2e-8));
  });

  test('the Moon and planets land on the longitude, tropical and sidereal', () {
    e.setSidMode(SeConst.sidmLahiri);
    for (final fl in [f, f | SeFlag.sidereal, f | SeFlag.truePos]) {
      for (final body in [1, 2, 4, 5]) {
        final t = e.crossing(body, 123.4, j2000, fl);
        expect(t, greaterThan(j2000));
        expect(off(e.calc(t, body, fl).longitude, 123.4), lessThan(0.01 / 3600), reason: '$body $fl');
      }
    }
  });

  test("the Moon's node crossings alternate", () {
    final a = e.moonNodeCrossing(j2000, f);
    final b = e.moonNodeCrossing(a.jdEt + 0.1, f);
    expect(a.ascending, isNot(b.ascending));
    expect(b.jdEt - a.jdEt, inInclusiveRange(12, 16));
    expect(e.calc(a.jdEt, 1, f).latitude.abs(), lessThan(0.01 / 3600));
    expect(e.calc(a.jdEt + 0.1, 1, f).latitude > 0, a.ascending);
    final back = e.moonNodeCrossing(b.jdEt - 0.1, f, backward: true);
    expect(back.jdEt, closeTo(a.jdEt, 2e-8));
    expect(back.ascending, a.ascending);
    expect(off(a.longitude, e.calc(a.jdEt, 11, f).longitude + (a.ascending ? 0 : 180)), lessThan(0.01));
  });
}
