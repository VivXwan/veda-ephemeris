// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Calls in Universal Time, crossings seen from the Sun, coordinate turns.
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const ut = 2451545.25;
  setUp(() => e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync())));

  test('UT calls are the TT calls at UT + ΔT', () {
    final tt = ut + e.deltaT(ut);
    expect(e.calcUt(ut, 1, SeFlag.speed).values, e.calc(tt, 1, SeFlag.speed).values);
    expect(e.calcFromUt(ut, 4, 5, 0).values, e.calcFrom(tt, 4, 5, 0).values);
    expect(e.fixstarUt('Spica', ut, 0).values, e.fixstar('Spica', tt, 0).values);
    expect(e.nodesApsidesUt(ut, 4, 0).ascending.values, e.nodesApsides(tt, 4, 0).ascending.values);
    expect(e.orbitalElementsUt(ut, 4, 0).semiMajorAxis, e.orbitalElements(tt, 4, 0).semiMajorAxis);
    expect(e.distanceRangeUt(ut, 4, 0), e.distanceRange(tt, 4, 0));
    expect(e.phenomenaUt(ut, 4, 0).elongation, e.phenomena(tt, 4, 0).elongation);
    e.setSidMode(1);
    expect(e.getAyanamsaUt(ut), e.getAyanamsa(tt));
  });

  test('crossings in UT', () {
    final t = e.crossingUt(0, 0, ut, 0);
    expect(angleDifference(e.calcUt(t, 0, 0).longitude, 0), closeTo(0, 1e-6));
    final n = e.moonNodeCrossingUt(ut, 0);
    expect(e.calcUt(n.jdUt, 1, 0).latitude, closeTo(0, 1e-5));
    final h = e.helioCrossingUt(4, 100, ut, 0);
    expect(e.calcUt(h, 4, SeFlag.helctr).longitude, closeTo(100, 1e-6));
  });

  test('crossings seen from the Sun', () {
    for (final b in [2, 3, 4, 5, 6, 7, 8, 14, 15, 17]) {
      for (final x in [0.0, 123.4]) {
        final next = e.helioCrossing(b, x, 2451545, 0), last = e.helioCrossing(b, x, 2451545, 0, backward: true);
        expect(next, greaterThan(2451545));
        expect(last, lessThan(2451545));
        for (final t in [next, last]) {
          expect(angleDifference(e.calc(t, b, SeFlag.helctr).longitude, x), closeTo(0, 1e-6), reason: 'body $b');
        }
        // One turn, and not two.
        final period = e.orbitalElements(2451545, b, 0).siderealPeriod * 365.2422;
        expect((next - last) / period, closeTo(1, 0.03), reason: 'body $b');
      }
    }
    expect(e.helioCrossing(4, 100, 2451545, SeFlag.radians | SeFlag.xyz), e.helioCrossing(4, 100, 2451545, 0));
    expect(() => e.helioCrossing(0, 0, 2451545, 0), throwsA(isA<EphemerisException>()));
    expect(() => e.helioCrossing(10, 0, 2451545, 0), throwsA(isA<EphemerisException>()));
  });

  test("Saturn's return", () {
    final x = e.calc(2451545, 6, 0).longitude;
    final t = e.crossing(6, x, 2451545 + 400, 0);
    expect((t - 2451545) / 365.25, inInclusiveRange(28, 30.5));
    expect(e.calc(t, 6, 0).longitude, closeTo(x, 1e-6));
  });

  test('from the ecliptic to the equator and back', () {
    const eps = 84381.406 / 3600;
    final v = e.calc(2451545, 1, SeFlag.speed | SeFlag.j2000 | SeFlag.truePos).values;
    final q = e.calc(2451545, 1, SeFlag.speed | SeFlag.j2000 | SeFlag.truePos | SeFlag.equatorial).values;
    final t = cotrans(v, -eps);
    for (var i = 0; i < 6; i++) {
      expect(t[i], closeTo(q[i], 1e-6), reason: 'value $i');
    }
    final back = cotrans(t, eps);
    for (var i = 0; i < 6; i++) {
      expect(back[i], closeTo(v[i], 1e-12));
    }
    expect(cotrans([90, 0], -eps)[1], closeTo(eps, 1e-12));
    expect(() => cotrans([1], eps), throwsArgumentError);
  });

  test('angles', () {
    expect(angleDifference(10, 350), 20);
    expect(angleDifference(350, 10), -20);
    expect(angleMidpoint(350, 20), 5);
    expect(angleMidpoint(20, 350), 5);
  });

  test('sidereal time from given nutation', () {
    final n = e.calcUt(ut, SeBody.eclNut, 0).values;
    expect(e.siderealTimeWith(ut, n[0], n[2]), closeTo(e.siderealTime(ut), 2e-6));
  });

  test('tidal acceleration', () {
    final year0 = 2451545 - 2000 * 365.25, before = e.deltaT(year0);
    expect(e.tidalAcceleration, -25.82);
    e.setTidalAcceleration(-26.02);
    expect((e.deltaT(year0) - before) * 86400, closeTo(69.56, 0.05)); // 0.000091 · 0.2 · 1955²
    expect(e.deltaT(ut), VjEphemeris(bundledStore()).deltaT(ut));
    e.setTidalAcceleration(null);
    expect(e.deltaT(year0), before);
  });
}
