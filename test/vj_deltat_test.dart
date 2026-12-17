// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
import 'dart:math' as math;

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/src/vj/deltat.dart';

void main() {
  test('chart A: 40.43 s on 1970-04-04', () {
    expect(deltaTSeconds(2440680.9699), closeTo(40.431, 0.002));
  });

  test('published values and smooth joins', () {
    double at(double year) => deltaTSeconds(1721045.0 + year * 365.25);
    expect(at(2000), closeTo(63.8, 0.1));
    expect(at(-720), closeTo(20371.8, 1)); // SMH 2016 first node
    expect(at(1000), closeTo(1650.4, 1));
    // No jumps where the pieces meet: the change over ±0.001 year stays
    // within what the local slope gives (ΔT moves ~20 s/yr in antiquity).
    for (final (y, slope) in [(-1520.0, 25.0), (-720.0, 20.0), (1955.0, 1.0), (2026.95, 1.0), (2800.0, 7.0)]) {
      final a = at(y - 0.001), b = at(y + 0.001);
      expect((a - b).abs(), lessThan(0.002 * slope + 0.01), reason: 'join at $y');
    }
    // Far ends follow the long-term parabola.
    expect(at(-10000), closeTo(-320 + 32.5 * math.pow((-10000 - 1825) / 100, 2), 1e-6));
  });
}
