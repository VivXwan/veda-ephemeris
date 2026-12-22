// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// The house systems beyond the common ones. The fixed values are Swiss
// Ephemeris 2.10.03 output (docs/VALIDATION.md).
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  setUpAll(() => e = VjEphemeris(bundledStore()));
  double gap(double a, double b) => ((a - b + 540) % 360 - 180).abs();

  test('cusps from the ARMC, against Swiss Ephemeris', () {
    // Cusps 1, 2, 3, 11, 12 (Gauquelin sectors 1, 2, 9, 14, 21, 36).
    const se = [
      ('H', [202.0149006, 254.8571511, 269.9964542, 109.0998109, 128.8484618]),
      ('U', [187.9888199, 213.8943814, 244.0746494, 133.5250568, 162.5342268]),
      ('Y', [187.9888199, 213.4081955, 243.3861211, 135.1416876, 163.9221813]),
      ('F', [187.9888199, 219.7411714, 249.0385682, 124.9869665, 155.5294380]),
      ('Q', [187.9888199, 218.2874720, 248.8908131, 128.8878097, 158.2904754]),
      ('L', [187.9888199, 218.2889812, 248.8893039, 128.8893039, 158.2889812]),
      ('J', [187.9888199, 209.9836829, 234.0690104, 143.1289711, 166.3259931]),
      ('M', [189.1894652, 217.5910455, 248.3613918, 132.4451877, 161.5340636]),
      ('I', [187.9888199, 211.3293728, 241.1163163, 133.3008004, 162.0912426]),
      ('i', [187.9888199, 211.3293728, 241.1163163, 133.3008004, 162.0912426]),
      ('G', [187.9888199, 180.0000000, 110.5148069, 54.8932348, 351.5092398, 196.4421312]),
    ];
    for (final (h, want) in se) {
      final c = e.housesArmc(100, 40, 23.44, h, sunDeclination: 10).cusps;
      final at = h == 'G' ? const [1, 2, 9, 14, 21, 36] : const [1, 2, 3, 11, 12];
      for (final (i, k) in at.indexed) {
        expect(gap(c[k], want[i]), lessThan(1e-6), reason: '$h cusp $k');
      }
    }
  });

  test('every system has a name, twelve cusps, and speeds that are their rates', () {
    for (final h in 'ABCDEFGHIiJKLMNOPQRSTUVWXY'.split('')) {
      expect(houseSystemName(h), isNotEmpty, reason: h);
      final now = e.houses(2451545.3, 40, 10, h, flags: SeFlag.speed);
      final later = e.houses(2451545.3 + 1 / 8640, 40, 10, h);
      expect(now.cusps.length, h == 'G' ? 37 : 13, reason: h);
      for (var k = 1; k < now.cusps.length; k++) {
        if (h == 'W' || h == 'N') continue; // these jump
        final rate = ((later.cusps[k] - now.cusps[k] + 540) % 360 - 180) * 8640;
        expect(now.cuspSpeeds![k], closeTo(rate, 3), reason: '$h cusp $k');
      }
    }
  });

  test('a sidereal chart is the tropical one less the ayanamsa', () {
    e.setSidMode(SeConst.sidmLahiri);
    final t = e.houses(2451545.3, 16, 80, 'P', flags: SeFlag.noNut), s = e.houses(2451545.3, 16, 80, 'P', flags: SeFlag.sidereal | SeFlag.noNut);
    final a = e.getAyanamsa(2451545.3 + e.deltaT(2451545.3));
    for (var k = 1; k <= 12; k++) {
      expect(gap(s.cusps[k], t.cusps[k] - a), lessThan(1e-9));
    }
  });
}
