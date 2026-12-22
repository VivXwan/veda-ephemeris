// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Frames, centres, nodes and apsides, orbital elements: checks that need no
/// other ephemeris.
library;

import 'dart:io';
import 'dart:math' as math;

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

void main() {
  final e = VjEphemeris.fromBytes(
    packs: Directory('assets/vje').listSync().whereType<File>().where((f) => f.path.endsWith('.vje')).map((f) => f.readAsBytesSync()),
    starsCsv: File('assets/stars/stars.csv').readAsStringSync(),
  );
  const geo = SeFlag.truePos | SeFlag.xyz | SeFlag.j2000;
  double wrap(double d) => (d + 540) % 360 - 180;

  test('geocentric = heliocentric body − heliocentric Earth', () {
    for (final b in [1, 2, 4, 5, 9]) {
      final g = e.calc(2460000.5, b, geo).values;
      final h = e.calc(2460000.5, b, geo | SeFlag.helctr).values;
      final o = e.calc(2460000.5, SeBody.earth, geo | SeFlag.helctr).values;
      final c = e.calcFrom(2460000.5, b, SeBody.sun, geo).values;
      for (var i = 0; i < 3; i++) {
        expect(g[i], closeTo(h[i] - o[i], 1e-13));
        expect(c[i], closeTo(h[i], 1e-13));
      }
    }
    expect(e.calc(2460000.5, SeBody.earth, SeFlag.swieph).values, everyElement(0));
  });

  test('Cartesian and radian output restate the polar one', () {
    final p = e.calc(2460000.5, 4, SeFlag.speed).values;
    final r = e.calc(2460000.5, 4, SeFlag.speed | SeFlag.radians).values;
    final x = e.calc(2460000.5, 4, SeFlag.speed | SeFlag.xyz).values;
    expect(r[0], closeTo(p[0] * math.pi / 180, 1e-14));
    expect(r[3], closeTo(p[3] * math.pi / 180, 1e-14));
    expect(math.sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]), closeTo(p[2], 1e-14));
    expect(math.atan2(x[1], x[0]) * 180 / math.pi % 360, closeTo(p[0], 1e-10));
  });

  test('obliquity and nutation', () {
    final n = e.calc(2460000.5, SeBody.eclNut, 0).values;
    expect(n[0], closeTo(n[1] + n[3], 1e-12));
    expect(n[1], closeTo(23.43626760, 1e-7));
  });

  test('a real perigee or apogee is where the natural apsis stands', () {
    double dist(double t) => e.calc(t, 1, SeFlag.truePos).distance;
    var found = 0;
    for (var t = 2451545.0; t < 2451545 + 800; t += 0.5) {
      final a = dist(t - 0.5), b = dist(t), c = dist(t + 0.5);
      if ((b - a) * (c - b) > 0) continue;
      var lo = t - 0.5, hi = t + 0.5;
      final far = b > a || b > c;
      for (var k = 0; k < 40; k++) {
        final m = (lo + hi) / 2;
        (dist(m + 1e-3) - dist(m - 1e-3) > 0) == far ? lo = m : hi = m;
      }
      final m = e.calc(lo, 1, SeFlag.truePos), p = e.calc(lo, far ? SeBody.naturalApogee : SeBody.naturalPerigee, 0);
      // The Moon runs about 0.5° an hour: the moment is good to a few minutes.
      expect(wrap(m.longitude - p.longitude).abs(), lessThan(0.03), reason: 'JD $lo');
      expect(m.distance, closeTo(p.distance, 3e-7));
      found++;
    }
    expect(found, greaterThan(50));
  });

  test('osculating nodes and apsides lie on the orbit', () {
    const h = SeFlag.truePos | SeFlag.helctr | SeFlag.noNut;
    for (final b in [2, 4, 6, 9]) {
      final n = e.nodesApsides(2460000.5, b, h, method: NodeMethod.osculating);
      final o = e.orbitalElements(2460000.5, b, 0);
      expect(n.ascending.latitude, closeTo(0, 1e-9));
      expect(wrap(n.descending.longitude - n.ascending.longitude).abs(), closeTo(180, 1e-9));
      expect(n.perihelion.distance, closeTo(o.periapsisDistance, 1e-9));
      expect(n.aphelion.distance, closeTo(o.apoapsisDistance, 1e-9));
      final f = e.nodesApsides(2460000.5, b, h, method: NodeMethod.osculating | NodeMethod.secondFocus);
      expect(f.aphelion.distance, closeTo(2 * o.semiMajorAxis * o.eccentricity, 1e-9));
    }
    final moon = e.nodesApsides(2460000.5, 1, SeFlag.truePos, method: NodeMethod.osculating);
    expect(moon.ascending.longitude, closeTo(e.calc(2460000.5, 11, SeFlag.truePos).longitude, 1e-9));
    expect(moon.aphelion.longitude, closeTo(e.calc(2460000.5, 13, SeFlag.truePos).longitude, 1e-9));
  });

  test('elements give back the present place, and bound the distance', () {
    final o = e.orbitalElements(2460000.5, 4, 0);
    expect(o.semiMajorAxis, closeTo(1.52368, 2e-4));
    expect(o.siderealPeriod, closeTo(1.8809, 1e-3));
    final r = o.semiMajorAxis * (1 - o.eccentricity * math.cos(o.eccentricAnomaly * math.pi / 180));
    expect(r, closeTo(e.calc(2460000.5, 4, SeFlag.truePos | SeFlag.helctr).distance, 1e-10));
    final d = e.distanceRange(2460000.5, 4, 0);
    expect(d.min, closeTo(0.3726, 1e-3));
    expect(d.max, closeTo(2.6761, 1e-3));
    expect(d.now, inInclusiveRange(d.min, d.max));
  });

  test('bodies and flags that make no sense are refused', () {
    expect(() => e.calc(2460000.5, 4, SeFlag.helctr | SeFlag.baryctr), throwsA(isA<EphemerisException>()));
    expect(() => e.orbitalElements(2460000.5, 0, 0), throwsA(isA<EphemerisException>()));
    expect(() => e.nodesApsides(2460000.5, 11, 0), throwsA(isA<EphemerisException>()));
  });
}
