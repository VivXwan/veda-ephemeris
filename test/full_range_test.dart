// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// The complete pack set in packs/: manifest, coverage, and continuity at
// every pack boundary. (SHA-256 checksums: tool/make_manifest.py --verify.)
import 'dart:convert';
import 'dart:io';
import 'dart:math' as math;

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

void main() {
  final manifest = jsonDecode(File('packs/manifest.json').readAsStringSync()) as Map<String, dynamic>;
  final entries = (manifest['packs'] as List).cast<Map<String, dynamic>>();
  final packs = <VjePack>[];

  setUpAll(() {
    for (final e in entries) {
      packs.add(VjePack(File('packs/${e['file']}').readAsBytesSync()));
    }
  });

  test('300 packs, as listed in the manifest', () {
    expect(entries, hasLength(300));
    for (var i = 0; i < entries.length; i++) {
      final e = entries[i], p = packs[i];
      expect(File('packs/${e['file']}').lengthSync(), e['bytes']);
      expect(p.startJd, e['startJd']);
      expect(p.endJd, e['endJd']);
      expect(e['source'] as String, startsWith('DE${p.source}'));
    }
  });

  test('13,141 BCE – AD 17,139 without gaps', () {
    // fromYear is a Julian-year count (year 0 = 1 BCE): −13139.2 = 13,141 BCE.
    expect(entries.first['fromYear'], lessThan(-13139));
    expect(entries.last['toYear'], greaterThan(17139));
    for (var i = 1; i < packs.length; i++) {
      expect(packs[i].startJd, packs[i - 1].endJd, reason: entries[i]['file'] as String);
    }
    // DE442 inside 1550–2650 (its outermost two packs blended with DE441), DE441 elsewhere.
    expect(packs.where((p) => p.source == 442), hasLength(10));
    expect(entries.where((e) => (e['source'] as String).contains('blended')), hasLength(2));
  });

  test('neighbouring packs agree at every boundary', () {
    // Each pack is within its tolerance of the JPL source, so two
    // neighbours may differ by at most twice that (km; tool/build_vje.dart:
    // 0.0005″ geocentric at closest approach, split body 0.6 / Earth 0.4).
    double tol(double minAu, double share) => share * minAu * 149597870.7 * 0.0005 / 206264.806;
    final limitKm = {
      VjeBody.moon: tol(0.00238, 0.8), VjeBody.emb: tol(0.26, 0.4), VjeBody.sun: tol(0.98, 0.6),
      VjeBody.mercury: tol(0.55, 0.6), VjeBody.venus: tol(0.26, 0.6), VjeBody.mars: tol(0.37, 0.6),
      VjeBody.jupiter: tol(3.9, 0.6), VjeBody.saturn: tol(8.0, 0.6), VjeBody.uranus: tol(17.3, 0.6),
      VjeBody.neptune: tol(28.8, 0.6), VjeBody.pluto: tol(28.6, 0.6),
    };
    for (var i = 1; i < packs.length; i++) {
      final jd = packs[i].startJd;
      for (final b in limitKm.keys) {
        final a = packs[i - 1].state(b, jd).pos, c = packs[i].state(b, jd).pos;
        final d = math.sqrt(math.pow(a[0] - c[0], 2) + math.pow(a[1] - c[1], 2) + math.pow(a[2] - c[2], 2));
        expect(d, lessThanOrEqualTo(2 * limitKm[b]!), reason: '${b.name} at ${entries[i]['file']}');
      }
    }
  });

  test('the small bodies: 7999 BCE – AD 8997, and joined', () {
    final m = jsonDecode(File('packs/small/manifest.json').readAsStringSync()) as Map<String, dynamic>;
    final all = [
      for (final e in (m['packs'] as List).cast<Map<String, dynamic>>())
        (e['file'] as String, VjePack(File('packs/small/${e['file']}').readAsBytesSync()))
    ];
    expect(all, hasLength(19));
    for (final (name, p) in all) {
      expect(File('packs/small/$name').lengthSync(), greaterThan(0));
      expect(p.has(VjeBody.moon), isFalse);
    }
    final main = [for (final (name, p) in all) if (name.contains('main')) p];
    expect(main, hasLength(17));
    for (var i = 1; i < main.length; i++) {
      final jd = main[i].startJd;
      expect(jd, main[i - 1].endJd);
      for (final b in [VjeBody.ceres, VjeBody.pallas, VjeBody.juno, VjeBody.vesta]) {
        final a = main[i - 1].state(b, jd).pos, c = main[i].state(b, jd).pos;
        final d = math.sqrt(math.pow(a[0] - c[0], 2) + math.pow(a[1] - c[1], 2) + math.pow(a[2] - c[2], 2));
        // Twice 0.0004″ at Vesta's least distance, the strictest of the four.
        expect(d, lessThan(0.57), reason: '${b.name} at $jd');
      }
    }
    expect(main.first.startJd, lessThan(-1200000));
    expect(main.last.endJd, greaterThan(5007000));
  });

  test('loads as one ephemeris', () {
    final eph = VjEphemeris.fromBytes(packs: [for (final e in entries) File('packs/${e['file']}').readAsBytesSync()]);
    for (final jd in [-3000000.0, 0.0, 625307.5, 2451545.0, 5000000.0, 7980000.0]) {
      expect(eph.calc(jd, 1, SeFlag.swieph | SeFlag.truePos).distance, inInclusiveRange(0.0023, 0.0028), reason: 'JD $jd');
    }
  });
}
