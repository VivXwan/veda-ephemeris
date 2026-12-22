// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Eclipses and occultations, against NASA's published elements and Swiss
// Ephemeris 2.10.03 output (docs/VALIDATION.md).
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/veda_ephemeris.dart';

import 'vje_test.dart' show bundledStore;

void main() {
  late VjEphemeris e;
  setUpAll(() => e = VjEphemeris(bundledStore(), stars: StarCatalogue.parse(File('assets/stars/stars.csv').readAsStringSync())));
  const second = 1 / 86400;
  double ut(int y, int m, int d, int h, int min, double s) => e.julday(y, m, d, h + min / 60 + s / 3600);

  test('8 April 2005, a hybrid eclipse, against NASA', () {
    final g = e.solarEclipse(2453400);
    expect(g.kind, Ecl.hybrid | Ecl.central);
    expect(g.maximum, closeTo(ut(2005, 4, 8, 20, 35, 45.2), 2 * second));
    expect(g.gamma, closeTo(-0.3474, 1e-4));
    expect(g.apparentNoon, closeTo(ut(2005, 4, 8, 20, 15, 39.1), 2 * second));
    // First and last touch, worked out from NASA's Besselian elements.
    expect(g.begin, closeTo(ut(2005, 4, 8, 17, 51, 17.5), 2 * second));
    expect(g.end, closeTo(ut(2005, 4, 8, 23, 20, 26.9), 2 * second));
    expect(g.centreLineBegin! < g.becomesTotal! && g.becomesTotal! < g.maximum, isTrue);
    expect(g.maximum < g.becomesAnnular! && g.becomesAnnular! < g.centreLineEnd!, isTrue);
  });

  test('8 April 2024: the path, against NASA', () {
    // Time, northern limit, southern limit, centre: latitude and longitude W.
    const nasa = [
      (17, 40, 14 + 59.9 / 60, 114 + 58.5 / 60, 13 + 54.6 / 60, 113 + 26.8 / 60, 14 + 27.3 / 60, 114 + 12.5 / 60),
      (19, 0, 38 + 3.8 / 60, 90 + 18.7 / 60, 36 + 36.0 / 60, 89 + 14.5 / 60, 37 + 19.7 / 60, 89 + 46.6 / 60),
    ];
    for (final (h, m, n, nw, s, sw, c, cw) in nasa) {
      final p = e.solarEclipseWhere(ut(2024, 4, 8, h, m, 0))!;
      expect(p.aspect.kind, Ecl.total | Ecl.central);
      expect(p.lat, closeTo(c, 0.01));
      expect(p.lon, closeTo(-cw, 0.03));
      expect(p.umbraNorth!.lat, closeTo(n, 0.02));
      expect(p.umbraNorth!.lon, closeTo(-nw, 0.04));
      expect(p.umbraSouth!.lat, closeTo(s, 0.02));
      expect(p.umbraSouth!.lon, closeTo(-sw, 0.03));
      expect(p.aspect.separation, closeTo(0, 1e-6));
      expect(p.aspect.saros, (series: 139, member: 30));
    }
  });

  test('11 August 1999 from a place (SE)', () {
    final l = e.solarEclipseAt(2451300, (lon: 15, lat: 48, alt: 0))!;
    expect(l.kind, 8068);
    expect(l.maximum, closeTo(2451401.9474275, 1e-5));
    expect(l.firstContact, closeTo(2451401.8900150, 1e-5));
    expect(l.secondContact, closeTo(2451401.9468408, 4e-5));
    expect(l.fourthContact, closeTo(2451402.0049491, 1e-5));
    expect(l.aspect.magnitude, closeTo(1.00482, 1e-4));
    expect(l.aspect.obscuration, 1);
    expect(l.aspect.saros, (series: 145, member: 21));
    expect(l.rise, isNull);
  });

  test('kinds, and searching backwards', () {
    final t = e.solarEclipse(2453400, types: Ecl.total | Ecl.central);
    expect(e.revjul(t.maximum).year, 2006);
    final back = e.solarEclipse(t.maximum - 1, backward: true);
    expect(e.solarEclipse(back.maximum + 1).maximum, closeTo(e.solarEclipse(back.maximum + 2).maximum, 1e-6));
    final partial = e.solarEclipse(2451545);
    expect(partial.kind, Ecl.partial | Ecl.nonCentral);
    expect(partial.coreBegin, isNull);
  });

  test('21 January 2000, a total lunar eclipse', () {
    final l = e.lunarEclipse(2451545);
    expect(l.kind, Ecl.total);
    expect(l.maximum, closeTo(2451564.6968729, 2e-5));
    expect(l.partialBegin, closeTo(2451564.6262461, 4e-5));
    expect(l.totalBegin, closeTo(2451564.6701271, 4e-5));
    expect(l.penumbralEnd, closeTo(2451564.8074183, 4e-5));
    expect(l.aspect.umbralMagnitude, closeTo(1.3246, 5e-4)); // NASA
    expect(l.aspect.saros, (series: 124, member: 48));
    final a = e.lunarEclipseAt(2451545, (lon: 10, lat: 50, alt: 0));
    expect(a.kind & Ecl.maxVisible, isNot(0));
    expect(a.kind & Ecl.penumbralEndVisible, 0);
    expect(a.moonset, inInclusiveRange(a.partialEnd!, a.penumbralEnd));
  });

  test('occultations', () {
    final r = e.lunarOccultation(2457754.5, 0, star: 'Regulus')!; // 15 January 2017
    expect(e.revjul(r.maximum).month, 1);
    expect(r.kind & Ecl.total, isNot(0));
    expect(r.begin, closeTo(r.coreBegin!, 1e-6)); // a point has no partial phase
    final w = e.occultationWhere(r.maximum, 0, star: 'Regulus')!;
    final a = e.occultationAspect(r.maximum, 0, (lon: w.lon, lat: w.lat, alt: 0), star: 'Regulus');
    expect(a.kind, Ecl.total);
    final l = e.occultationAt(r.maximum - 1, 0, (lon: w.lon, lat: w.lat, alt: 0), star: 'Regulus')!;
    expect(l.firstContact < r.maximum && r.maximum < l.fourthContact, isTrue);
    // Sirius is far from the Moon's road.
    expect(e.lunarOccultation(2457754.5, 0, star: 'Sirius'), isNull);
    expect(() => e.lunarOccultation(2457754.5, SeBody.meanNode), throwsA(isA<EphemerisException>()));
    expect(e.lunarOccultation(2457754.5, 5, oneTry: true), isNull);
  });
}
