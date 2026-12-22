// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Places by formula (lib/src/vj/series.dart) against the packs.
import 'dart:io';
import 'dart:math' as math;

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

void main() {
  final stars = File('assets/stars/stars.csv').readAsStringSync();
  late VjEphemeris formulas;
  setUpAll(() => formulas = VjEphemeris.fromFormulas(starsCsv: stars));
  VjEphemeris packs(List<int> numbers, [FormulaUse use = FormulaUse.never]) => VjEphemeris.fromBytes(starsCsv: stars, formulas: use, packs: [
        for (final i in numbers) File('packs/vje_${i < 0 ? 'm' : 'p'}${i.abs().toString().padLeft(3, '0')}.vje').readAsBytesSync()
      ]);

  test('within their stated accuracy, in every age', () {
    final precise = packs([-150, -120, -90, -60, -30, -10, -1, 0, 12, 45, 75, 105, 149]);
    const limit = {0: 0.2, 1: 3.5, 2: 0.4, 3: 0.6, 4: 0.8, 5: 1.0, 6: 1.0, 7: 0.8, 8: 0.5, 9: 0.8, 11: 30.0};
    for (final i in [-150, -120, -90, -60, -30, -10, -1, 0, 12, 45, 75, 105, 149]) {
      for (var k = 0; k < 40; k++) {
        final jd = 2451545.0 + 36864 * (i + (k + 0.5) / 40);
        for (final b in limit.keys) {
          final a = formulas.calc(jd, b, SeFlag.speed), p = precise.calc(jd, b, SeFlag.speed);
          final d = angleDifference(a.longitude, p.longitude) * math.cos(p.latitude * math.pi / 180) * 3600;
          expect(d.abs(), lessThan(limit[b]!), reason: 'longitude of $b at $jd');
          expect((a.latitude - p.latitude).abs() * 3600, lessThan(limit[b]!), reason: 'latitude of $b at $jd');
          if (b < 10) expect(a.longitudeSpeed, closeTo(p.longitudeSpeed, 0.001), reason: 'speed of $b at $jd');
        }
      }
    }
  });

  test('approximate places say so', () {
    expect(formulas.calc(2451545, 0, 0).returnFlags & SeFlag.approximate, isNot(0));
    expect(formulas.fixstar('Spica', 2451545, 0).returnFlags & SeFlag.approximate, isNot(0));
    expect(formulas.isApproximate(2451545), isTrue);
    expect(packs([0]).calc(2460000.5, 0, 0).returnFlags & SeFlag.approximate, 0);
    expect(packs([0]).isApproximate(2460000.5), isFalse);
  });

  test('they stand in only if asked, and packs come first', () {
    expect(() => packs([0]).calc(2000000, 1, 0), throwsA(isA<VjeRangeError>()));
    final both = packs([0], FormulaUse.whenMissing), only = packs([0]);
    expect(both.isApproximate(2000000), isTrue);
    expect(both.calc(2000000, 1, 0).values, formulas.calc(2000000, 1, 0).values);
    expect(both.calc(2460000.5, 1, SeFlag.speed).values, only.calc(2460000.5, 1, SeFlag.speed).values);
    expect(both.calc(2460000.5, 1, SeFlag.speed).returnFlags, SeFlag.speed);
  });

  test('no jump in speeds where packs end', () {
    final both = packs([0], FormulaUse.whenMissing), next = packs([-1, 0, 1]);
    for (final edge in [2451545.0, 2451545.0 + 36864]) {
      for (final d in [-0.6, -0.4999, -0.001, 0.0, 0.0003, 0.01, 0.4999, 0.6]) {
        for (final b in [0, 1, 4, 9]) {
          final a = both.calc(edge + d, b, SeFlag.speed), p = next.calc(edge + d, b, SeFlag.speed);
          expect(a.longitudeSpeed, closeTo(p.longitudeSpeed, 0.001), reason: 'body $b, $d days from $edge');
          expect(angleDifference(a.longitude, p.longitude) * 3600, closeTo(0, 3.5));
        }
      }
    }
  });

  test('as far as the packs, and no further', () {
    expect(() => formulas.calc(-3078056, 0, 0), throwsA(isA<VjeRangeError>()));
    expect(() => formulas.calc(7981146, 0, 0), throwsA(isA<VjeRangeError>()));
    // The first and last moments, where light set out before the data begin.
    for (final (jd, n) in [(-3078054.0, -150), (7981144.0, 149)]) {
      final p = packs([n]);
      for (final b in [0, 1, 4]) {
        final d = angleDifference(formulas.calc(jd, b, SeFlag.truePos).longitude, p.calc(jd, b, SeFlag.truePos).longitude);
        expect(d * 3600, closeTo(0, 6), reason: 'body $b at $jd');
      }
    }
  });

  test('the five sets join without a jump in speeds', () {
    for (final (edge, n) in [(-846448.75, -90), (1352213.75, -30), (3550876.25, 29), (5749538.75, 89)]) {
      final p = packs([n - 1, n, n + 1]);
      for (final d in [-0.01, -0.0001, 0.0, 0.0001, 0.01]) {
        for (final b in [0, 1, 4, 7, 9]) {
          final a = formulas.calc(edge + d, b, SeFlag.speed), q = p.calc(edge + d, b, SeFlag.speed);
          expect(a.longitudeSpeed, closeTo(q.longitudeSpeed, 0.001), reason: 'body $b, $d days from $edge');
          expect(angleDifference(a.longitude, q.longitude) * 3600, closeTo(0, 4), reason: 'body $b, $d days from $edge');
        }
      }
    }
  });

  test('everything else works on them', () {
    // Total eclipse of 2 August 2027; equinox of March 2000, 07:35 UT.
    final eclipse = formulas.solarEclipse(formulas.julday(2027, 7, 1, 0));
    final d = formulas.revjul(eclipse.maximum);
    expect((d.year, d.month, d.day), (2027, 8, 2));
    expect(eclipse.kind & Ecl.total, isNot(0));
    expect(d.hour, closeTo(10 + 6.6 / 60, 0.02));
    expect(formulas.revjul(formulas.crossingUt(0, 0, 2451545, 0)).hour, closeTo(7 + 35 / 60, 0.02));
    expect(formulas.orbitalElements(2451545, 4, 0).semiMajorAxis, closeTo(1.5237, 0.0005));
    formulas.setSidMode(SeConst.sidmTrueCitra);
    expect(formulas.getAyanamsa(2451545), closeTo(packsAyanamsa, 1e-6));
  });
}

/// True Citra at J2000.0, from the packs.
const double packsAyanamsa = 23.84001790607141;
