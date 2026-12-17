// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
import 'dart:io';
import 'dart:math' as math;

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/src/vje.dart';

import '../../tool/build_vje.dart';
import '../../tool/spk.dart';

void main() {
  const de442 = '.ephe-src/jpl/de442.bsp';
  final skip = File(de442).existsSync() ? null : 'JPL data not downloaded';

  test('a .vje pack reproduces DE442 to 0.0005″ geocentric', () {
    final spk = SpkFile.open(de442);
    const a = 2451545.0;
    final pack = VjePack(buildPack(spk, 442, a, a + packDays));
    expect(pack.source, 442);
    expect(pack.emrat, closeTo(81.30056, 1e-4));
    final rnd = math.Random(7);
    const bodies = [VjeBody.sun, VjeBody.mercury, VjeBody.venus, VjeBody.mars, VjeBody.jupiter,
      VjeBody.saturn, VjeBody.uranus, VjeBody.neptune, VjeBody.pluto];
    const naif = [Naif.sun, Naif.mercuryBary, Naif.venusBary, Naif.marsBary, Naif.jupiterBary, Naif.saturnBary,
      Naif.uranusBary, Naif.neptuneBary, Naif.plutoBary];
    var worstAngle = 0.0, worstVel = 0.0;
    final per = <String, double>{};
    for (var k = 0; k < 3000; k++) {
      final jd = a + rnd.nextDouble() * packDays;
      // Earth from EMB and the geocentric Moon: E = EMB − M/(1 + EMRAT).
      final emb = pack.state(VjeBody.emb, jd).pos, moon = pack.state(VjeBody.moon, jd).pos;
      final earth = [for (var i = 0; i < 3; i++) emb[i] - moon[i] / (1 + pack.emrat)];
      final tEmb = spk.stateOf(Naif.emb, Naif.ssb, jd).pos, tEo = spk.stateOf(Naif.earth, Naif.emb, jd).pos;
      final tEarth = [for (var i = 0; i < 3; i++) tEmb[i] + tEo[i]];
      final tMoon = [for (var i = 0; i < 3; i++) spk.stateOf(Naif.moon, Naif.emb, jd).pos[i] - tEo[i]];
      double arcsec(List<double> x, List<double> y) => angle(x, y) * 206264.806;
      worstAngle = math.max(worstAngle, arcsec(moon, tMoon));
      per['moon'] = math.max(per['moon'] ?? 0, arcsec(moon, tMoon));
      for (var b = 0; b < bodies.length; b++) {
        final p = pack.state(bodies[b], jd).pos, t = spk.stateOf(naif[b], Naif.ssb, jd).pos;
        final ang = arcsec([for (var i = 0; i < 3; i++) p[i] - earth[i]], [for (var i = 0; i < 3; i++) t[i] - tEarth[i]]);
        worstAngle = math.max(worstAngle, ang);
        per[bodies[b].name] = math.max(per[bodies[b].name] ?? 0, ang);
      }
      // Velocity: the Moon's, km/day.
      final mv = pack.state(VjeBody.moon, jd).vel;
      final tv = [for (var i = 0; i < 3; i++) spk.stateOf(Naif.moon, Naif.emb, jd).vel[i] - spk.stateOf(Naif.earth, Naif.emb, jd).vel[i]];
      worstVel = math.max(worstVel, norm([for (var i = 0; i < 3; i++) mv[i] - tv[i]]));
    }
    spk.close();
    // ignore: avoid_print
    print(per.map((k, v) => MapEntry(k, v.toStringAsFixed(6))));
    // ignore: avoid_print
    print('worst geocentric direction error ${worstAngle.toStringAsFixed(6)}", Moon velocity ${worstVel.toStringAsFixed(6)} km/day');
    expect(worstAngle, lessThan(0.0005));
    expect(worstVel, lessThan(0.05)); // of ~88,000 km/day: 0.03″/day
    expect(() => VjeStore().state(VjeBody.sun, a), throwsA(isA<VjeRangeError>()));
  }, skip: skip);
}
