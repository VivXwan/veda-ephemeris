// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Asteroids, fictitious bodies and JPL kernels.
import 'dart:io';
import 'dart:math' as math;
import 'dart:typed_data';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

/// A little-endian kernel with one segment: target 401 about centre 4, TDB
/// 2451545 ± 10 days, [type] 2 or 3, x = 1000 + 100 τ + 10 T₂(τ) km, y = 5, z = 0.
Uint8List _kernel(int type) {
  const span = 10 * 86400.0;
  final parts = type == 2 ? 3 : 6;
  final words = [
    0.0, span, 1000.0, 100.0, 10.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0, //
    for (var i = 3; i < parts; i++) ...[i == 3 ? 7.0 : 0.0, 0.0, 0.0],
  ];
  final size = words.length;
  words.addAll([-span, 2 * span, size.toDouble(), 1]);
  final b = ByteData(1024 * 4);
  void text(int o, String s) => [for (var i = 0; i < s.length; i++) b.setUint8(o + i, s.codeUnitAt(i))];
  text(0, 'DAF/SPK ');
  b.setInt32(8, 2, Endian.little);
  b.setInt32(12, 6, Endian.little);
  b.setInt32(76, 2, Endian.little);
  b.setInt32(80, 2, Endian.little);
  text(88, 'LTL-IEEE');
  b.setFloat64(1024 + 16, 1, Endian.little);
  b.setFloat64(1024 + 24, -span, Endian.little);
  b.setFloat64(1024 + 32, span, Endian.little);
  final ints = [401, 4, 1, type, 385, 384 + words.length];
  for (var i = 0; i < 6; i++) {
    b.setInt32(1024 + 40 + 4 * i, ints[i], Endian.little);
  }
  for (var i = 0; i < words.length; i++) {
    b.setFloat64(3072 + 8 * i, words[i], Endian.little);
  }
  return b.buffer.asUint8List();
}

void main() {
  late VjEphemeris e;
  setUp(() => e = VjEphemeris(bundledStore()));

  // Astrometric places as JPL Horizons gives them.
  const astrometric = SeFlag.equatorial | SeFlag.j2000 | SeFlag.icrs | SeFlag.noAberr | SeFlag.noGDefl;
  void matches(int body, double ra, double dec, double au, double arcsec) {
    final v = e.calc(2460000.5, body, astrometric).values;
    expect((v[0] - ra) * math.cos(dec * math.pi / 180) * 3600, closeTo(0, arcsec), reason: 'RA of $body');
    expect((v[1] - dec) * 3600, closeTo(0, arcsec), reason: 'declination of $body');
    expect(v[2], closeTo(au, 1e-6), reason: 'distance of $body');
  }

  test('the six bundled bodies agree with Horizons', () {
    matches(15, 11.627073878, 6.763879337, 19.5778544485106, 0.1);
    matches(16, 278.256335015, -13.260828103, 30.1496745280197, 0.1);
    matches(17, 191.165367396, 12.937636380, 1.67383251474448, 0.1);
    matches(18, 98.359998958, -16.971958529, 1.50735375729942, 0.1);
    matches(19, 22.902266610, 0.824651491, 2.54970799069978, 0.1);
    matches(20, 8.683616913, -2.111277491, 3.25231875925549, 0.1);
  });

  test('a numbered asteroid is the body with a number of its own', () {
    expect(e.calc(2460000.5, 10001, 0).values, e.calc(2460000.5, 17, 0).values);
    expect(e.calc(2460000.5, 12060, 0).values, e.calc(2460000.5, 15, 0).values);
    expect(bodyName(17), 'Ceres');
  });

  test('an asteroid from a Horizons kernel (type 21)', () {
    expect(() => e.calc(2460000.5, 10433, 0), throwsA(isA<EphemerisException>()));
    e.addKernel(SpkKernel(File('test/data/eros.bsp').readAsBytesSync()));
    matches(10433, 286.424344663, -29.111556066, 2.04501864061192, 0.001);
    expect(() => e.calc(2470000.5, 10433, 0), throwsA(isA<EphemerisException>()));
  });

  test('Chebyshev kernels (types 2 and 3) and a moon about its planet', () {
    for (final type in [2, 3]) {
      final k = SpkKernel(_kernel(type)), s = k.find(401, 2451550)!;
      final r = k.state(s, 2451550); // τ = 0.5: T₂ = −0.5
      expect(r.pos, [1045.0, 5.0, 0.0]);
      expect(r.vel[0], closeTo(type == 2 ? (100 + 20) / 10 : 7 * 86400, 1e-9));
      expect(k.find(401, 2451556), isNull);
      expect(k.find(499, 2451550), isNull);
    }
    e.addKernel(SpkKernel(_kernel(2)));
    const f = SeFlag.truePos | SeFlag.baryctr | SeFlag.xyz | SeFlag.equatorial | SeFlag.j2000 | SeFlag.icrs;
    final moon = e.calc(2451550, 9401, f).values, mars = e.calc(2451550, 4, f).values;
    expect((moon[0] - mars[0]) * 149597870.7, closeTo(1045, 0.01));
    expect((moon[1] - mars[1]) * 149597870.7, closeTo(5, 0.01));
  });

  test('planet centres and moons have names, discs and light', () {
    expect(bodyName(9599), 'Jupiter (centre)');
    expect(bodyName(9501), 'Io');
    expect(bodyName(10433), 'Asteroid 433');
    expect(bodyName(VjEphemeris.naifOffset + 1000036), isNull);
    expect(bodyRadiusKm(9599), bodyRadiusKm(5));
    expect(bodyRadiusKm(9999), bodyRadiusKm(9));
    expect(bodyRadiusKm(9401), 11.1);
  });

  test('what is not a kernel is refused', () {
    expect(() => SpkKernel(Uint8List(2048)), throwsFormatException);
  });

  test('fictitious bodies', () {
    // By hand: Cupido's mean longitude of 1900, near its place from the Sun.
    final c = e.calc(2415020, 40, SeFlag.helctr | SeFlag.truePos);
    expect(c.longitude, closeTo((163.7409 + 171.4333 + 129.8325) % 360, 1));
    expect(c.distance, closeTo(40.998, 0.2));
    for (var b = 40; b <= 58; b++) {
      expect(e.calc(2451545, b, SeFlag.speed).longitude, inInclusiveRange(0, 360), reason: bodyName(b));
      expect(bodyName(b), isNotNull);
    }
    expect(() => e.calc(2451545, 59, 0), throwsA(isA<EphemerisException>()));
  });

  test('a fictitious body of the caller', () {
    const orbit = FictitiousOrbit(name: 'Test', epoch: 2451545, equinox: 2451545, meanAnomaly: [30], semiMajorAxis: 4);
    e.defineFictitious(60, orbit);
    const f = SeFlag.helctr | SeFlag.truePos | SeFlag.j2000;
    expect(e.calc(2451545, 60, f).longitude, closeTo(30, 1e-4));
    // Eight years to go round.
    expect(e.calc(2451545 + 4 * 365.256898, 60, f).longitude, closeTo(210, 1e-3));
    expect(() => e.defineFictitious(10, orbit), throwsArgumentError);
  });
}
