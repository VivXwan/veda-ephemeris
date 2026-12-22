// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// House positions (housePos). The fixed values are Swiss Ephemeris 2.10.03
// output (docs/VALIDATION.md E17).
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const geoLon = 81.13;
  const systems = ['O', 'P', 'K', 'R', 'C', 'X', 'T', 'B', 'E', 'A', 'D', 'V', 'W', 'N'];

  setUpAll(() => e = VjEphemeris(bundledStore()));

  double gap(double a, double b) {
    final d = (a - b).abs() % 12;
    return d > 6 ? 12 - d : d;
  }

  test('each cusp stands at its own house number', () {
    for (final lat in [16.17, -33.93, 51.5]) {
      for (final h in systems) {
        final c = e.houses(2451545.3, lat, geoLon, h).cusps;
        for (var k = 1; k <= 12; k++) {
          final p = e.housePos(2451545.3, lat, geoLon, h, c[k], 0);
          expect(gap(p, k.toDouble()), lessThan(1e-6), reason: '$h $lat cusp $k');
          expect(p, inInclusiveRange(1, 13));
        }
      }
    }
  });

  test('against Swiss Ephemeris, bodies with latitude', () {
    // (system, JD UT, latitude, body longitude, body latitude, position)
    const se = [
      ('P', 2451545.3, 16.17, 226.9237574, 5.1072548, 1.9489787),
      ('P', 2451545.3, 16.17, 40.3897624, -2.4434293, 7.7233302),
      ('E', 2451545.3, 16.17, 226.9237574, 5.1072548, 1.9250403),
      ('B', 2460000.9, 16.17, 299.3980863, -2.3405985, 7.1975920),
      ('B', 2460000.9, 16.17, 77.7071631, 2.4496896, 11.7500470),
      ('K', 2460000.9, 66.0, 320.8112884, -1.9981554, 6.7865002),
      ('K', 2460000.9, 66.0, 45.4231004, -0.3332333, 10.0538589),
      ('S', 2460000.9, 51.5, 299.3980863, -2.3405985, 7.1817786),
    ];
    for (final (h, jd, lat, lon, b, p) in se) {
      expect(e.housePos(jd, lat, geoLon, h, lon, b), closeTo(p, 1e-6), reason: '$h $lon');
    }
  });

  test('Sripati: the angles are mid-house', () {
    final a = e.houses(2451545.3, 16.17, geoLon, 'S').ascmc;
    expect(e.housePos(2451545.3, 16.17, geoLon, 'S', a[0], 0), closeTo(1.5, 1e-9));
    expect(e.housePos(2451545.3, 16.17, geoLon, 'S', a[1], 0), closeTo(10.5, 1e-9));
  });

  test('inside the polar circles, against Swiss Ephemeris', () {
    // JD 2433282.7 UT, latitude 70°: the rising point is behind the MC.
    final o = e.houses(2433282.7, 70, geoLon, 'O');
    expect(o.ascmc[0], closeTo(53.1511965, 1e-5));
    expect(o.ascmc[1], closeTo(254.7058251, 1e-5));
    expect(o.cusps[2], closeTo(60.3360727, 1e-5));
    for (final h in ['P', 'K']) {
      expect(e.houses(2433282.7, 70, geoLon, h).cusps, o.cusps, reason: h);
    }
    final r = e.houses(2433282.7, 70, geoLon, 'R');
    expect(r.ascmc[1], closeTo(74.7058251, 1e-5));
    expect(r.cusps[10], closeTo(74.7058251, 1e-5));
    expect(r.cusps[2], closeTo(283.1997715, 1e-5));
    // Latitude −75°, not turned at this moment.
    expect(e.houses(2433282.7, -75, geoLon, 'O').ascmc[0], closeTo(353.1107621, 1e-5));
  });

  test('no answer near the poles, and unknown systems', () {
    for (final h in ['P', 'K', 'T']) {
      expect(() => e.housePos(2433282.7, 66, geoLon, h, 63.8599096, 3.9188248), throwsArgumentError, reason: h);
    }
    expect(() => e.housePos(2460000.9, 66, geoLon, 'K', 43.9025533, 0.7146757), throwsArgumentError);
    expect(() => e.housePos(2451545.3, 16, geoLon, '?', 0, 0), throwsArgumentError);
  });
}
