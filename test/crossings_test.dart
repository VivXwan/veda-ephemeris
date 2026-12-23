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

  test('a target met twice around a turn, inside one step', () {
    // Goes up to 100.2 at t = 20 and back.
    double q(double t) => 100.2 - 0.05 * (t - 20) * (t - 20);
    for (final step in [3.0, 7.0, 10.0]) {
      final r = AngleSearch.all(q, [100], 0, 60, stepDays: step);
      expect(r.map((x) => x.$1), [closeTo(18, 1e-5), closeTo(22, 1e-5)], reason: 'step $step');
      expect(AngleSearch.next(q, 100, 0, stepDays: step), closeTo(18, 1e-6));
      expect(AngleSearch.next(q, 100, 60, stepDays: step, backward: true), closeTo(22, 1e-6));
      expect(AngleSearch.next(q, 100, 19, stepDays: step), closeTo(22, 1e-6));
      expect(AngleSearch.nextOf(q, [90, 100.1], 19, stepDays: step).$2, 100.1);
      expect(AngleSearch.next(q, 100, 0, stepDays: step, maxDays: 18.1), closeTo(18, 1e-6));
      expect(() => AngleSearch.next(q, 100, 0, stepDays: step, maxDays: 17.9), throwsA(isA<CrossingNotFound>()));
    }
  });

  test('all: in time order inside a step too; skipping changes nothing', () {
    double q(double t) => (10 * t) % 360;
    expect(AngleSearch.all(q, [80, 30, 50], 0, 10, stepDays: 10).map((x) => x.$2), [30, 50, 80]);
    final marks = [for (var k = 0; k < 12; k++) 30.0 * k];
    double m(double t) => e.calc(t, 1, f).longitude;
    final slow = AngleSearch.all(m, marks, j2000, j2000 + 400, stepDays: 0.25, toleranceDays: 1e-8);
    final fast = AngleSearch.all(m, marks, j2000, j2000 + 400, stepDays: 1, toleranceDays: 1e-8, maxSpeed: 19);
    expect(fast.length, slow.length);
    for (var i = 0; i < slow.length; i++) {
      expect(fast[i].$1, closeTo(slow[i].$1, 3e-8));
      expect(fast[i].$2, slow[i].$2);
    }
    expect(AngleSearch.all(m, [], j2000, j2000 + 1, stepDays: 1), isEmpty);
  });

  /// Zero crossings of [v] on a fixed grid, by halving.
  List<(double, bool)> scan(double Function(double) v, double from, double to, double step) {
    final out = <(double, bool)>[];
    var a = from, va = v(a);
    while (a < to) {
      final b = a + step > to ? to : a + step, vb = v(b);
      if ((va < 0) != (vb < 0)) {
        var lo = a, hi = b;
        while (hi - lo > 1e-8) {
          final mid = (lo + hi) / 2;
          if (mid == lo || mid == hi) break;
          if ((v(mid) < 0) == (va < 0)) {
            lo = mid;
          } else {
            hi = mid;
          }
        }
        out.add(((lo + hi) / 2, vb < 0));
      }
      a = b;
      va = vb;
    }
    return out;
  }

  test('stations against a dense scan, every body that turns', () {
    e.setSidMode(SeConst.sidmLahiri);
    for (final (body, years, grid) in [
      for (var b = 2; b <= 9; b++) (b, 40, 0.5), //
      (11, 3, 0.002), (13, 3, 0.02),
    ]) {
      for (final fl in [f, f | SeFlag.sidereal, f | SeFlag.equatorial]) {
        final to = j2000 + years * 365.25;
        final want = scan((t) => e.calc(t, body, fl | SeFlag.speed).longitudeSpeed, j2000, to, grid);
        final got = e.stations(body, j2000, to, fl);
        expect(got.length, want.length, reason: 'body $body flags $fl');
        for (var i = 0; i < want.length; i++) {
          // The sign of a speed next to zero is sure to about 0.4 s.
          expect(got[i].jdEt, closeTo(want[i].$1, 1e-5), reason: 'body $body');
          expect(got[i].retrograde, want[i].$2);
        }
        // One at a time, forward and backward, gives the same list.
        final mid = want.length ~/ 2;
        final next = e.station(body, want[mid - 1].$1 + 0.01, fl);
        final last = e.station(body, want[mid + 1].$1 - 0.01, fl, backward: true);
        expect(next.jdEt, closeTo(want[mid].$1, 1e-5));
        expect(last.jdEt, closeTo(want[mid].$1, 1e-5));
        expect(next.retrograde, want[mid].$2);
        expect(last.retrograde, want[mid].$2);
      }
    }
  }, timeout: const Timeout(Duration(minutes: 3)));

  test('the true node: twenty years of stations, some minutes apart, all real', () {
    const to = j2000 + 20 * 365.25;
    const sid = f | SeFlag.sidereal;
    e.setSidMode(SeConst.sidmLahiri);
    double v(double t) => e.calc(t, 11, sid | SeFlag.speed).longitudeSpeed;
    final got = e.stations(11, j2000, to, sid), rough = scan(v, j2000, to, 0.02);
    for (final (t, _) in rough) {
      expect(got.any((s) => (s.jdEt - t).abs() < 1e-5), isTrue, reason: '$t');
    }
    expect(got.length, greaterThan(rough.length));
    for (var i = 1; i < got.length; i++) {
      expect(got[i].retrograde, isNot(got[i - 1].retrograde));
      expect(v((got[i - 1].jdEt + got[i].jdEt) / 2) < 0, got[i - 1].retrograde);
    }
  });

  test('crossings against a dense scan: none missed around stations', () {
    final marks = [for (var k = 0; k < 72; k++) 5.0 * k];
    for (final (body, years, grid) in [
      (0, 10, 1.0), (1, 2, 0.1), //
      for (var b = 2; b <= 9; b++) (b, 40, 0.5),
      (10, 40, 1.0), (11, 40, 0.05), (12, 10, 1.0), (13, 3, 0.02),
    ]) {
      final to = j2000 + years * 365.25;
      double lon(double t) => e.calc(t, body, f).longitude;
      // The scan splits its steps at the stations, found on their own grid.
      final turns = scan((t) => e.calc(t, body, f | SeFlag.speed).longitudeSpeed, j2000, to, grid);
      final knots = [
        for (var t = j2000; t < to; t += grid) t, to, for (final x in turns) x.$1, //
      ]..sort();
      var count = 0;
      final q = [for (final t in knots) lon(t)];
      for (final m in marks) {
        for (var i = 1; i < q.length; i++) {
          final a = angleDifference(q[i - 1], m), b = angleDifference(q[i], m);
          if ((a < 0) != (b < 0) && (a - b).abs() < 90) count++;
        }
      }
      final got = e.crossings(body, marks, j2000, to, f);
      expect(got.length, count, reason: 'body $body');
      for (var i = 0; i < got.length; i++) {
        expect(off(lon(got[i].jdEt), got[i].longitude), lessThan(1e-6));
        if (i > 0) expect(got[i].jdEt, greaterThanOrEqualTo(got[i - 1].jdEt));
      }
    }
  }, timeout: const Timeout(Duration(minutes: 3)));

  test('crossing right before and after a station', () {
    for (final body in [2, 3, 4, 5, 6, 7, 8, 9]) {
      for (final s in e.stations(body, j2000, j2000 + 800, f)) {
        // A place a hair short of the turning point.
        final x = norm360(s.longitude + (s.retrograde ? -1e-6 : 1e-6));
        final a = e.crossing(body, x, s.jdEt - 20, f), b = e.crossing(body, x, a + 1e-4, f);
        expect(a, lessThan(s.jdEt));
        expect(b, inExclusiveRange(s.jdEt, s.jdEt + 5), reason: 'body $body');
        expect(e.crossing(body, x, s.jdEt + 20, f, backward: true), closeTo(b, 1e-5));
        expect(e.crossing(body, x, b - 1e-4, f, backward: true), closeTo(a, 1e-5));
      }
    }
  });

  test('stations of Mercury in 2024 (published dates), and what never turns', () {
    final from = e.julday(2024, 1, 5, 0), to = e.julday(2024, 12, 31, 0);
    String day(double jdUt) {
      final c = e.revjul(jdUt);
      return '${c.month}-${c.day}';
    }

    final r = e.stationsUt(2, from, to, f);
    expect([for (final s in r) (day(s.jdUt), s.retrograde)], [
      ('4-1', true), ('4-25', false), ('8-5', true), ('8-28', false), ('11-26', true), ('12-15', false), //
    ]);
    expect(e.stationUt(2, from, f).jdUt, closeTo(r.first.jdUt, 1e-6));
    expect(e.crossingsUt(0, [0, 180], from, to, f).map((c) => day(c.jdUt)), ['3-20', '9-22']);
    for (final b in [0, 1, 10, 12]) {
      expect(() => e.station(b, j2000, f), throwsA(isA<CrossingNotFound>()), reason: 'body $b');
    }
  });

  test('from a place on the Earth: Mars turns with the day, the Moon is on time', () {
    e.setTopo((lon: 78.0, lat: 20.0, alt: 0.0));
    const topo = f | SeFlag.topoctr;
    final t = e.crossing(1, 200, j2000, topo);
    expect(off(e.calc(t, 1, topo).longitude, 200), lessThan(1e-6));
    expect((t - e.crossing(1, 200, j2000, f)).abs(), lessThan(0.15));
    final want = scan((x) => e.calc(x, 4, topo | SeFlag.speed).longitudeSpeed, j2000 + 400, j2000 + 700, 0.01);
    expect(e.stations(4, j2000 + 400, j2000 + 700, topo).length, want.length);
    final m = e.crossings(4, [for (var k = 0; k < 360; k++) 1.0 * k], j2000 + 400, j2000 + 700, topo);
    for (final c in m) {
      expect(off(e.calc(c.jdEt, 4, topo).longitude, c.longitude), lessThan(1e-6));
    }
  });
}
