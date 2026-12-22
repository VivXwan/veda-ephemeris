// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// End-to-end checks of the public API on a reference chart: 4 April 1970,
// 17:50:40 IST (UT+5:30), Machilipatnam (81°08′ E, 16°10′ N), the "True
// Lahiri / Chitrapaksha" ayanamsa (Spica fixed at 180°).
//
// The published reference values come from the acceptance data of the app
// this package was written for (produced by Jagannatha Hora). The golden
// values pin this implementation's own output, so any change shows up.
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

String _dms(double v) {
  final cs = (v * 360000).round();
  final d = cs ~/ 360000, m = cs ~/ 6000 % 60, s = cs % 6000 / 100;
  return '$d ${m.toString().padLeft(2, '0')} ${s.toStringAsFixed(2).padLeft(5, '0')}';
}

void main() {
  late VjEphemeris e;
  late double ut, et, corr, ayanamsa;
  const geo = (lon: 81 + 8 / 60, lat: 16 + 10 / 60, alt: 0.0);
  const flags = SeFlag.swieph | SeFlag.truePos | SeFlag.speed;

  setUpAll(() {
    e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync()));
    ut = e.julday(1970, 4, 4, 17 + 50 / 60 + 40 / 3600 - 5.5);
    et = ut + e.deltaT(ut);
    e.setSidMode(SeConst.sidmLahiri);
    // True Lahiri: shift the Lahiri mode so Spica sits at exactly 180°.
    corr = e.fixstar(',alVir', et, flags | SeFlag.sidereal).longitude - 180;
    ayanamsa = e.getAyanamsa(et) + corr;
  });

  group('published reference values', () {
    test('ΔT 40.43 s', () => expect(e.deltaT(ut) * 86400, closeTo(40.432, 0.002)));
    test('ayanamsa 23°25′34.50″', () => expect(_dms(ayanamsa), '23 25 34.50'));
    test('Lagna 14 Vi 59′ 38.14″', () {
      final h = e.houses(ut, geo.lat, geo.lon, 'O');
      expect(_dms((h.ascmc[0] - ayanamsa) % 360), '164 59 38.14');
      expect(h.ascmc[2] / 15, closeTo(6 + 34 / 60 + 49 / 3600, 0.5 / 3600)); // sidereal time 6:34:49
    });
    test('sunrise 6:02:23, disc centre, no refraction', () {
      const rsmi = SeConst.bitDiscCenter | SeConst.bitNoRefraction | SeConst.calcRise;
      final next = e.riseTrans(ut, SeConst.sunBody, flags & ~SeFlag.speed, rsmi, geo)!;
      final rise = e.riseTrans(next - 1.5, SeConst.sunBody, flags & ~SeFlag.speed, rsmi, geo)!;
      expect((e.revjul(rise + 5.5 / 24).hour * 3600).round(), 6 * 3600 + 2 * 60 + 23);
    });
    // The reference program used an older Spica record (−0.0052″ on every
    // sidereal longitude) and rounds to 0.01″: agreement within 0.011″.
    test('sidereal longitudes', () {
      const want = {0: '350 53 35.35', 1: '328 36 24.95', 4: '26 41 37.86', 2: '3 08 50.79', 5: '189 46 45.23', 3: '7 56 03.99', 6: '15 07 09.41'};
      want.forEach((body, w) {
        final lon = e.calc(et, body, flags | SeFlag.sidereal).longitude - corr;
        final p = w.split(' ').map(double.parse).toList();
        expect(lon, closeTo(p[0] + p[1] / 60 + p[2] / 3600, 0.011 / 3600), reason: 'body $body');
      });
    });
  });

  test('golden values (this implementation)', () {
    const golden = {
      0: [350.893150466, -0.000033238, 1.000314409, 0.985277865],
      1: [328.606928400, 0.947915506, 0.002444016, 14.529299480],
      2: [3.147439122, 0.683316300, 1.200062831, 1.939480703],
      3: [7.934439519, -0.546288446, 1.616192303, 1.233880454],
      4: [26.693848397, 0.503332829, 2.222817785, 0.697327675],
      5: [189.779230352, 1.491950284, 4.487138486, -0.114763863],
      6: [15.119278841, -2.159253657, 10.094075358, 0.121084773],
      10: [316.907406186, 0.0, 0.002569555, -0.052992038],
    };
    golden.forEach((body, g) {
      final r = e.calc(et, body, flags | SeFlag.sidereal).values;
      expect(r[0] - corr, closeTo(g[0], 1e-8), reason: 'lon $body');
      expect(r[1], closeTo(g[1], 1e-8), reason: 'lat $body');
      expect(r[2], closeTo(g[2], 1e-8), reason: 'dist $body');
      expect(r[3], closeTo(g[3], 1e-7), reason: 'speed $body');
    });
  });

  test('every house system and the plane option run', () {
    for (final h in ['O', 'P', 'K', 'R', 'C', 'X', 'T', 'B', 'E', 'A', 'D', 'V', 'W', 'N', 'S']) {
      final r = e.houses(ut, geo.lat, geo.lon, h);
      expect(r.cusps.sublist(1).every((c) => c >= 0 && c < 360), isTrue, reason: h);
    }
    e.setSidMode(SeConst.sidmLahiri | SeConst.sidbitSsyPlane);
    expect(e.calc(et, 0, flags | SeFlag.sidereal).latitude, isNot(closeTo(0, 0.01))); // Sun off the plane
    e.setSidMode(SeConst.sidmLahiri);
  });

  test('setStarSidMode gives the same True Lahiri', () {
    e.setStarSidMode(',alVir', 180, flags: SeFlag.swieph | SeFlag.truePos);
    expect(e.getAyanamsa(et), closeTo(ayanamsa, 1e-10));
    e.setSidMode(SeConst.sidmLahiri);
  });

  test('equal-type houses and Sripati', () {
    final o = e.houses(ut, geo.lat, geo.lon, 'O');
    final asc = o.ascmc[0], mc = o.ascmc[1];
    double c1(String h) => e.houses(ut, geo.lat, geo.lon, h).cusps[1];
    double arc(double a, double b) => ((b - a) % 360 + 360) % 360;
    expect(c1('E'), closeTo(asc, 1e-12));
    expect(c1('A'), closeTo(asc, 1e-12));
    expect(e.houses(ut, geo.lat, geo.lon, 'D').cusps[10], closeTo(mc, 1e-9));
    expect(c1('V'), closeTo((asc - 15) % 360, 1e-9));
    expect(c1('W'), (asc ~/ 30) * 30.0);
    expect(c1('N'), 0.0);
    for (final h in ['E', 'D', 'V', 'W', 'N']) {
      final c = e.houses(ut, geo.lat, geo.lon, h).cusps;
      for (var k = 1; k < 12; k++) {
        expect(arc(c[k], c[k + 1]), closeTo(30, 1e-9), reason: '$h $k');
      }
    }
    final s = e.houses(ut, geo.lat, geo.lon, 'S').cusps;
    for (var k = 1; k <= 12; k++) {
      final prev = o.cusps[k == 1 ? 12 : k - 1];
      expect(arc(prev, s[k]), closeTo(arc(prev, o.cusps[k]) / 2, 1e-9), reason: 'S $k');
    }
  });

  test('outside the loaded packs: a clear error', () {
    expect(() => e.calc(2000000.0, 0, flags), throwsA(isA<VjeRangeError>()));
  });
}
