// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Sidereal modes 18–20, 27–29, 35 and 255. The values at J2000.0 pin this
// implementation's mean ayanamsa; adding the nutation in longitude they agree
// with Swiss Ephemeris 2.10.03's (true) ayanamsa to 1e-7° (docs/VALIDATION.md E14).
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const j2000 = 2451545.0;
  const tol = 1e-6; // degrees (0.0036″)

  setUpAll(() {
    e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync()));
  });

  double ayanamsa(int mode, double jdEt, {double t0 = 0, double ayanT0 = 0}) {
    e.setSidMode(mode, t0: t0, ayanT0: ayanT0);
    return e.getAyanamsa(jdEt);
  }

  test('mean ayanamsa at J2000.0', () {
    const expected = {
      SeConst.sidmJ1900: 1.396581000,
      SeConst.sidmB1950: 0.698370129,
      SeConst.sidmTrueCitra: 23.840017906,
      SeConst.sidmTrueRevati: 20.045161731,
      SeConst.sidmTruePushya: 22.727091659,
      SeConst.sidmTrueMula: 24.579974962,
    };
    expected.forEach((mode, v) => expect(ayanamsa(mode, j2000), closeTo(v, tol), reason: 'mode $mode'));
    final j = ayanamsa(SeConst.sidmJ2000, j2000);
    expect(j > 180 ? j - 360 : j, closeTo(0, 1e-9));
  });

  test('the epoch modes are zero at their epochs', () {
    double signed(double x) => x > 180 ? x - 360 : x;
    expect(signed(ayanamsa(SeConst.sidmJ1900, 2415020.0)), closeTo(0, 1e-9));
    expect(signed(ayanamsa(SeConst.sidmB1950, 2433282.42345905)), closeTo(0, 1e-9));
  });

  test('a True mode holds its star at the target longitude', () {
    const stars = {
      SeConst.sidmTrueCitra: (',alVir', 180.0),
      SeConst.sidmTrueRevati: (',zePsc', 359 + 50 / 60),
      SeConst.sidmTruePushya: (',deCnc', 106.0),
      SeConst.sidmTrueMula: (',laSco', 240.0),
    };
    for (final t in [2415020.5, j2000, 2469807.5]) {
      stars.forEach((mode, s) {
        e.setSidMode(mode);
        final lon = e.fixstar(s.$1, t, SeFlag.swieph | SeFlag.sidereal).longitude;
        var d = lon - s.$2;
        if (d > 180) d -= 360;
        if (d < -180) d += 360;
        expect(d, closeTo(0, 1e-9), reason: 'mode $mode at $t');
      });
    }
  });

  test('user-defined mode reproduces an epoch mode', () {
    // Raman: 21.014210012518° at J1900.0.
    for (final t in [2433282.5, j2000, 2469807.5]) {
      final raman = ayanamsa(3, t);
      expect(ayanamsa(SeConst.sidmUser, t, t0: 2415020.0, ayanT0: 21.014210012518), closeTo(raman, 1e-12));
    }
  });

  test('user-defined mode with t0 in UT', () {
    const t0Ut = 2452163.8333333;
    final t0Tt = t0Ut + e.deltaT(t0Ut);
    final ut = ayanamsa(SeConst.sidmUser | SeConst.sidbitUserUt, j2000, t0: t0Ut, ayanT0: 25);
    final tt = ayanamsa(SeConst.sidmUser, j2000, t0: t0Tt, ayanT0: 25);
    expect(ut, closeTo(tt, 1e-12));
    expect(ayanamsa(SeConst.sidmUser, t0Tt, t0: t0Tt, ayanT0: 25), closeTo(25, 1e-12));
  });

  test('sidereal positions use the mode', () {
    e.setSidMode(SeConst.sidmTrueCitra);
    final trop = e.calc(j2000, 4, SeFlag.swieph | SeFlag.noNut).longitude;
    final sid = e.calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal).longitude;
    var d = trop - sid - e.getAyanamsa(j2000);
    if (d < -180) d += 360;
    expect(d, closeTo(0, 1e-9));
  });

  test('unknown modes and bits are refused', () {
    expect(() => e.setSidMode(SeConst.sidmLahiri | SeConst.sidbitUserUt), throwsA(isA<EphemerisException>()));
    expect(() => e.setSidMode(47), throwsA(isA<EphemerisException>()));
  });

  test('solar-system plane: a user-defined mode reproduces Raman', () {
    final raman = (e..setSidMode(3 | SeConst.sidbitSsyPlane)).calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal);
    final user = (e..setSidMode(SeConst.sidmUser | SeConst.sidbitSsyPlane, t0: 2415020.0, ayanT0: 21.014210012518))
        .calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal);
    expect(user.longitude, closeTo(raman.longitude, 1e-10));
    expect(user.latitude, closeTo(raman.latitude, 1e-10));
    expect(raman.latitude, closeTo(-0.0447822, 0.1 / 3600)); // Swiss Ephemeris
  });

  test('modes without a plane ignore the option', () {
    for (final m in [SeConst.sidmJ2000, SeConst.sidmB1950, SeConst.sidmTrueCitra, 17]) {
      final a = (e..setSidMode(m)).calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal).values;
      final b = (e..setSidMode(m | SeConst.sidbitSsyPlane)).calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal).values;
      expect(b, a, reason: 'mode $m');
    }
  });

  test('J2000-type modes use the ecliptic of their epoch', () {
    // Moon at JD 2415020.5 TT, from Swiss Ephemeris.
    const se = {
      SeConst.sidmJ2000: (273.8083372, 1.0953706),
      SeConst.sidmJ1900: (272.4117943, 1.1082849),
      SeConst.sidmB1950: (273.1099863, 1.1018234),
    };
    se.forEach((mode, v) {
      final r = (e..setSidMode(mode)).calc(2415020.5, 1, SeFlag.swieph | SeFlag.sidereal);
      expect(r.longitude, closeTo(v.$1, 0.02 / 3600), reason: 'mode $mode');
      expect(r.latitude, closeTo(v.$2, 0.02 / 3600), reason: 'mode $mode');
    });
  });

  group('setStarSidMode', () {
    double gap(double a, double b) {
      final d = (a - b) % 360;
      return d > 180 ? 360 - d : d;
    }

    test('without flags it is the True mode of that star', () {
      e.setSidMode(SeConst.sidmTrueCitra);
      final a = e.getAyanamsa(j2000), p = e.calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal | SeFlag.speed).values;
      e.setStarSidMode(',alVir', 180);
      expect(e.getAyanamsa(j2000), a);
      expect(e.calc(j2000, 4, SeFlag.swieph | SeFlag.sidereal | SeFlag.speed).values, p);
    });

    test('holds the star in the place the flags ask for, also on the plane', () {
      e.setTopo((lon: 81.13, lat: 16.17, alt: 0));
      for (final fl in [0, SeFlag.truePos, SeFlag.noAberr, SeFlag.noAberr | SeFlag.noGDefl, SeFlag.topoctr]) {
        for (final plane in [false, true]) {
          e.setStarSidMode(',alTau', 46.5, flags: SeFlag.swieph | fl, ssyPlane: plane);
          for (final t in [2415020.5, j2000]) {
            expect(gap(e.fixstar(',alTau', t, SeFlag.swieph | SeFlag.sidereal | fl).longitude, 46.5), lessThan(1e-9),
                reason: '$fl $plane');
          }
        }
      }
      // The geometric and the apparent star are up to ~20″ apart.
      e.setStarSidMode(',alVir', 180, flags: SeFlag.swieph | SeFlag.truePos);
      final g = e.getAyanamsa(j2000);
      e.setStarSidMode(',alVir', 180);
      expect(gap(g, e.getAyanamsa(j2000)) * 3600, inInclusiveRange(1, 21));
    });

    test('a new place on Earth moves a topocentric star', () {
      e.setStarSidMode(',alVir', 180, flags: SeFlag.swieph | SeFlag.topoctr);
      e.setTopo((lon: 0, lat: 0, alt: 0));
      final a = e.getAyanamsa(j2000);
      e.setTopo((lon: 180, lat: 0, alt: 0));
      expect(e.getAyanamsa(j2000), isNot(a));
    });

    test('setSidMode ends it; bad flags and unknown stars throw', () {
      e.setStarSidMode(',alVir', 180);
      e.setSidMode(3);
      expect(e.getAyanamsa(2415020.0), closeTo(21.014210012518, 1e-9));
      expect(() => e.setStarSidMode(',alVir', 180, flags: SeFlag.equatorial), throwsA(isA<EphemerisException>()));
      e.setStarSidMode('no such star', 180);
      expect(() => e.getAyanamsa(j2000), throwsA(isA<EphemerisException>()));
    });
  });

  test('getAyanamsa with nutation', () {
    e.setSidMode(SeConst.sidmJ2000);
    expect(e.getAyanamsa(j2000, nutation: true) - 360, closeTo(-0.0038699, 1e-6)); // Swiss Ephemeris
  });

  test('True modes need the star catalogue', () {
    final bare = VjEphemeris(bundledStore());
    bare.setSidMode(SeConst.sidmTrueCitra);
    expect(() => bare.getAyanamsa(j2000), throwsA(isA<EphemerisException>()));
  });

  test('the option without precession offset is what this package does', () {
    e.setSidMode(1);
    final a = e.getAyanamsa(2451545);
    e.setSidMode(1 | SeConst.sidbitNoPrecOffset);
    expect(e.getAyanamsa(2451545), a);
  });
}
