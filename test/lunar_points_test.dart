// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Lunar points: the true node, and the mean lunar apogee (Lilith, body 12). Against Swiss Ephemeris 2.10.03 it
// agrees to 0.4–1.3″ in longitude and 0.05″ in latitude 1900–2050
// (docs/VALIDATION.md E16); the checks below allow 2″.
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/src/vj/erfa.dart' show nutation;
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const lilith = 12;
  const sec = 1 / 3600;

  setUpAll(() => e = VjEphemeris(bundledStore()));

  test('against Swiss Ephemeris (no nutation)', () {
    // (TT JD, longitude, latitude) from swetest -pA -nonut.
    const se = [
      (2415020.5, 154.3279270, -4.9749090),
      (2451545.0, 263.4681203, 3.4197232),
      (2460000.5, 125.3171961, 5.1423504),
      (2469807.5, 137.8173606, -5.0651415),
    ];
    for (final (t, lon, lat) in se) {
      final r = e.calc(t, lilith, SeFlag.swieph | SeFlag.noNut | SeFlag.speed);
      expect(r.longitude, closeTo(lon, 2 * sec), reason: 'lon $t');
      expect(r.latitude, closeTo(lat, 0.1 * sec), reason: 'lat $t');
      expect(r.distance, closeTo(0.002710625, 1e-9));
      expect(r.longitudeSpeed, closeTo(0.1116, 0.001));
    }
  });

  test('true node where data segments join', () {
    // J2000.0 is a join: the node was 6.9″ off there. Swiss Ephemeris value.
    expect(e.calc(2451545.0, 11, SeFlag.swieph).longitude, closeTo(123.9540633, 0.2 * sec));
    for (final t in [2451545.0, 2449625.0, 2447161.0]) {
      final a = e.calc(t - 0.02, 11, SeFlag.swieph | SeFlag.speed), b = e.calc(t + 0.02, 11, SeFlag.swieph | SeFlag.speed);
      final m = e.calc(t, 11, SeFlag.swieph | SeFlag.speed);
      expect(m.longitude, closeTo((a.longitude + b.longitude) / 2, 0.3 * sec), reason: '$t');
      expect(m.longitudeSpeed, closeTo((a.longitudeSpeed + b.longitudeSpeed) / 2, 5 * sec), reason: '$t');
    }
  });

  test('nutation shifts only the longitude', () {
    const t = 2451545.0;
    final a = e.calc(t, lilith, SeFlag.swieph), m = e.calc(t, lilith, SeFlag.swieph | SeFlag.noNut);
    expect(a.longitude - m.longitude, closeTo(nutation(t).$1 * 180 / 3.141592653589793, 1e-9));
    expect(a.latitude, m.latitude);
  });

  test('stays on the inclined mean orbit', () {
    for (var t = 2451545.0; t < 2451545.0 + 3300; t += 97) {
      expect(e.calc(t, lilith, SeFlag.swieph).latitude.abs(), lessThanOrEqualTo(5.1453964 + 1e-9));
    }
  });

  test('sidereal and equatorial', () {
    const t = 2451545.0;
    e.setSidMode(SeConst.sidmLahiri);
    final trop = e.calc(t, lilith, SeFlag.swieph | SeFlag.noNut).longitude;
    final sid = e.calc(t, lilith, SeFlag.swieph | SeFlag.sidereal).longitude;
    final d = (trop - sid - e.getAyanamsa(t)) % 360;
    expect(d > 180 ? d - 360 : d, closeTo(0, 1e-9));
    // swetest -pA -fPAD: RA 17h32′14.7337″, dec −19°51′38.4529″.
    final q = e.calc(t, lilith, SeFlag.swieph | SeFlag.equatorial);
    expect(q.longitude, closeTo((17 + 32 / 60 + 14.7337 / 3600) * 15, 2 * sec));
    expect(q.latitude, closeTo(-(19 + 51 / 60 + 38.4529 / 3600), 1 * sec));
  });
}
