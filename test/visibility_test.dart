// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Limiting magnitude and heliacal events.
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  const cairo = (lon: 31.2, lat: 30.0, alt: 0.0);
  setUpAll(() => e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync())));

  test('extinction and the limit of the naked eye', () {
    final s = SkyModel(cairo);
    expect(s.extinction, inInclusiveRange(0.2, 0.35)); // a clear sea-level night
    // A meteorological range of 23 km is the standard clear atmosphere.
    expect(SkyModel(cairo, air: const Air(rangeKm: 23)).extinction, inInclusiveRange(0.35, 0.5));
    expect(SkyModel(cairo, air: const Air(extinction: 0.2)).extinction, closeTo(0.2, 1e-12));
    const up = (azimuth: 0.0, altitude: 90.0);
    final dark = s.limit(up, s.brightness(up));
    expect(dark.$1, inInclusiveRange(5.7, 6.6));
    expect(dark.$2, Vision.scotopic);
    final noon = s.limit(up, s.brightness(up, sun: (azimuth: 0, altitude: 50)));
    expect(noon.$1, inInclusiveRange(-5, -3)); // Venus at her best, just
    expect(noon.$2, Vision.photopic);
    final glass = SkyModel(cairo, eye: const Eye(magnification: 7, apertureMm: 50, transmission: 0.8));
    expect(glass.limit(up, glass.brightness(up)).$1 - dark.$1, inInclusiveRange(3.5, 5));
  });

  test('the arcus visionis grows for fainter bodies', () {
    final s = SkyModel(cairo);
    const at = (azimuth: 90.0, altitude: 5.0);
    final sirius = s.arcusVisionis(-1.46, at, 90)!, aldebaran = s.arcusVisionis(0.87, at, 90)!;
    // The ancients' 11° for Sirius, in clear air.
    final clear = SkyModel(cairo, air: const Air(extinction: 0.25));
    expect(clear.heliacalAngle(-1.46, 90, 90)!.arcusVisionis, closeTo(11, 0.5));
    expect(aldebaran, greaterThan(sirius));
    expect(s.arcusVisionis(8, at, 90), isNull);
    expect(s.heliacalAngle(-1.46, 90, 90)!.arcusVisionis, lessThanOrEqualTo(sirius + 1e-3));
  });

  test('the rising of Sirius over Egypt', () {
    final s = e.heliacalEvent(e.julday(2000, 6, 1, 0), cairo, 0, HeliacalEvent.morningFirst, star: 'Sirius')!;
    final d = e.revjul(s.best);
    expect(d.month, 8);
    expect(d.day, inInclusiveRange(1, 12));
    expect(s.begin <= s.best && s.best <= s.end, isTrue);
    final look = e.visualLimit(s.best, cairo, 0, star: 'Sirius');
    expect(look.visible, isTrue);
    expect(e.visualLimit(s.best - 3, cairo, 0, star: 'Sirius').visible, isFalse);
  });

  test('every event of Venus, in its order', () {
    // 2004: superior conjunction 18 August 2003, inferior 8 June 2004.
    final from = e.julday(2003, 8, 20, 0);
    final t = [
      for (final v in [HeliacalEvent.eveningFirst, HeliacalEvent.eveningLast, HeliacalEvent.morningFirst, HeliacalEvent.morningLast])
        e.heliacalEvent(from, cairo, SeBody.venus, v)!.best,
    ];
    expect(t[0] < t[1] && t[1] < t[2] && t[2] < t[3], isTrue);
    expect(t[1], inInclusiveRange(e.julday(2004, 5, 28, 0), e.julday(2004, 6, 8, 0)));
    expect(t[2], inInclusiveRange(e.julday(2004, 6, 8, 0), e.julday(2004, 6, 20, 0)));
  });

  test('the new crescent', () {
    final m = e.heliacalEvent(e.julday(2024, 4, 8, 18), cairo, SeBody.moon, HeliacalEvent.eveningFirst)!;
    expect(e.revjul(m.best).day, 9); // the day after the eclipse, as was seen
    final sunset = e.riseTrans(m.best - 0.5, 0, 0, SeConst.calcSet, cairo)!;
    final d = e.heliacalDetails(sunset, cairo, SeBody.moon, morning: false);
    expect(d.yallopClass, 'A');
    expect(d.bestByYallop, inInclusiveRange(sunset, d.bodyRiseSet!));
    expect(d.leastArcusVisionis, isNotNull);
  });

  test('events that do not exist are refused', () {
    expect(() => e.heliacalEvent(2451545, cairo, SeBody.mars, HeliacalEvent.eveningFirst), throwsA(isA<EphemerisException>()));
    expect(() => e.heliacalEvent(2451545, cairo, SeBody.moon, HeliacalEvent.morningFirst), throwsA(isA<EphemerisException>()));
    // Polaris is never lost.
    expect(e.heliacalEvent(2451545, cairo, 0, HeliacalEvent.morningFirst, star: 'Polaris'), isNull);
  });
}
