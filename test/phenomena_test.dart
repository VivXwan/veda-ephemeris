// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Phase, disc and magnitude; ayanamsas; names. Fixed values are Swiss
// Ephemeris 2.10.03 output.
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  setUpAll(() => e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync())));

  test('phase, elongation, disc, magnitude', () {
    const se = [
      (2, 18.2395364, 0.9748782, 8.5377870, 0.0013201, -0.7341, 0.001),
      (4, 31.4633094, 0.9264873, 47.6036561, 0.0014037, 1.0358, 0.001),
      (6, 5.3162830, 0.9978492, 119.9973838, 0.0051551, 0.1022, 0.04),
      (1, 122.6636912, 0.2301465, 57.2042587, 0.4947719, -8.5650, 0.02),
    ];
    for (final (b, angle, phase, elongation, disc, mag, magTol) in se) {
      final p = e.phenomena(2451545, b, 0);
      expect(p.phaseAngle, closeTo(angle, 0.013), reason: '$b');
      expect(p.phase, closeTo(phase, 1e-4));
      expect(p.elongation, closeTo(elongation, 1e-4));
      expect(p.diameter, closeTo(disc, 3e-5));
      expect(p.magnitude, closeTo(mag, magTol));
    }
    expect(e.starMagnitude('Sirius'), closeTo(-1.45, 0.02));
    expect(() => e.phenomena(2451545, SeBody.meanNode, 0), throwsA(isA<EphemerisException>()));
  });

  test('predefined ayanamsas', () {
    const se = {
      2: 27.8118829, 7: 22.4749331, 14: 24.7550540, 22: 20.6765550, 25: 20.0995185, 33: 23.4055556, 36: 20.0353652, //
      42: 22.7917394, 45: 23.7764951,
    };
    se.forEach((mode, want) {
      e.setSidMode(mode);
      expect(e.getAyanamsa(2451545, nutation: true), closeTo(want, 2e-4), reason: '$mode ${sidModeName(mode)}');
    });
    for (var m = 0; m <= 46; m++) {
      expect(sidModeName(m), isNotEmpty);
      expect(() => e.setSidMode(m), returnsNormally);
    }
  });

  test('names', () {
    expect(bodyName(0), 'Sun');
    expect(houseSystemName('P'), 'Placidus');
  });
}
