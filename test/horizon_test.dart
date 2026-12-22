// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Rise, set, twilight, extended refraction. Fixed values are Swiss Ephemeris
// 2.10.03 output.
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const geo = (lon: 80.0, lat: 16.0, alt: 0.0);
  const jd = 2451545.0;
  setUpAll(() => e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync())));

  test('rises, sets and twilights', () {
    double at(int body, int rsmi, {String? star}) => e.riseTrans(jd, body, 0, rsmi, geo, temperature: 15, star: star)!;
    expect(at(0, SeConst.calcRise | SeConst.bitNoRefraction), closeTo(2451545.5487988, 1e-6));
    expect(at(0, SeConst.calcRise | SeConst.bitCivilTwilight), closeTo(2451545.5308033, 1e-6));
    expect(at(0, SeConst.calcSet | SeConst.bitAstroTwilight), closeTo(2451545.0665894, 1e-6));
    expect(at(0, SeConst.calcRise | SeConst.bitHinduRising), closeTo(2451545.5496485, 1e-6));
    expect(at(0, SeConst.calcRise | SeConst.bitNoRefraction, star: 'Sirius'), closeTo(2451545.0436965, 1e-6));
    expect(() => at(1, SeConst.calcRise | SeConst.bitCivilTwilight), throwsA(isA<EphemerisException>()));
  });

  test('each limb in its turn, and a hill in the way', () {
    double at(int bits, [double h = 0]) => e.riseTrans(jd, 1, 0, SeConst.calcRise | bits, geo, horizon: h)!;
    expect(at(0), lessThan(at(SeConst.bitDiscCenter)));
    expect(at(SeConst.bitDiscCenter), lessThan(at(SeConst.bitDiscBottom)));
    expect((at(0, 5) - at(0)) * 1440, inInclusiveRange(19, 26)); // 5° at 15° an hour, slanted
  });

  test('a refracted rise is where the apparent altitude is 0', () {
    final t = e.riseTrans(jd, 0, 0, SeConst.calcRise | SeConst.bitDiscCenter, geo, pressure: 1013.25, temperature: 15)!;
    e.setTopo(geo);
    final s = e.calc(t + e.deltaT(t), 0, SeFlag.equatorial | SeFlag.topoctr).values;
    final a = e.azalt(t, 1, geo, 1013.25, 15, (s[0], s[1], s[2]));
    expect(a.$3, closeTo(0, 1e-4));
  });

  test('the midnight sun, and the short day at its edge', () {
    double? rise(double lat, double t) => e.riseTrans(t, 0, 0, SeConst.calcRise | SeConst.bitNoRefraction | SeConst.bitDiscCenter, (lon: 0, lat: lat, alt: 0));
    double? set(double lat, double t) => e.riseTrans(t, 0, 0, SeConst.calcSet | SeConst.bitNoRefraction | SeConst.bitDiscCenter, (lon: 0, lat: lat, alt: 0));
    expect(rise(70, 2451716.5), isNull);
    // At the December solstice, a few hundredths of a degree inside the circle's edge.
    final r = rise(66.55, 2451900.0)!, s = set(66.55, r)!;
    expect((s - r) * 1440, inInclusiveRange(1, 60));
  });

  test('refraction from a height: there and back, and the dip', () {
    for (final h in [-1.2, -0.5, 0.0, 3.0, 40.0]) {
      final up = refracExtended(h, 3000, 700, 0);
      final back = refracExtended(up.apparentAltitude, 3000, 700, 0, direction: SeConst.appToTrue);
      expect(back.trueAltitude, closeTo(h, 1e-9));
    }
    // The nautical rule: dip = 1.76′ √h(m).
    expect(refracExtended(0, 100, 1010, 10).dip * 60, closeTo(-17.6, 0.5));
    expect(refracExtended(-0.7, 0, 1010, 10), (trueAltitude: -0.7, apparentAltitude: -0.7, refraction: 0.0, dip: refracExtended(0, 0, 1010, 10).dip));
  });

  test('Gauquelin sectors', () {
    expect(e.gauquelinSector(jd, 4, 0, SectorMethod.riseSetCentre, geo)!, closeTo(13.1260553, 2e-6));
    final set = e.riseTrans(jd, 0, 0, SeConst.calcSet | SeConst.bitDiscCenter | SeConst.bitNoRefraction, geo)!;
    expect(e.gauquelinSector(set + 1e-6, 0, 0, SectorMethod.riseSetCentre, geo)!, closeTo(19, 1e-3));
  });
}
