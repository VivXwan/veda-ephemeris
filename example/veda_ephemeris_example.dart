// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
//
// The examples of the README, run together. From the repository's root:
//
//     dart run example/veda_ephemeris_example.dart
// ignore_for_file: avoid_print
import 'dart:io';

import 'package:veda_ephemeris/veda_ephemeris.dart';

void main() {
  final stars = File('assets/stars/stars.csv').readAsStringSync();
  final eph = VjEphemeris.fromBytes(
    packs: Directory('assets/vje').listSync().whereType<File>().where((f) => f.path.endsWith('.vje')).map((f) => f.readAsBytesSync()),
    starsCsv: stars,
  );
  String when(double jdUt) {
    final d = eph.revjul(jdUt + 0.5 / 86400);
    String two(int n) => '$n'.padLeft(2, '0');
    final s = (d.hour * 3600).floor();
    return '${d.year}-${two(d.month)}-${two(d.day)} ${two(s ~/ 3600)}:${two(s ~/ 60 % 60)}:${two(s % 60)} UT';
  }

  const geo = (lon: 81.1333, lat: 16.1667, alt: 0.0);
  final ut = eph.julday(1970, 4, 4, 12 + 20 / 60 + 40 / 3600);
  final et = ut + eph.deltaT(ut);

  print('— Positions');
  final moon = eph.calc(et, SeBody.moon, SeFlag.speed);
  print('Moon ${moon.longitude.toStringAsFixed(5)}°, ${moon.longitudeSpeed.toStringAsFixed(3)}°/day');
  final mars = eph.calc(et, SeBody.mars, SeFlag.helctr | SeFlag.j2000);
  print('Mars from the Sun, J2000: ${mars.longitude.toStringAsFixed(5)}°');
  final fromJupiter = eph.calcFrom(et, SeBody.earth, SeBody.jupiter, 0);
  print('Earth from Jupiter: ${fromJupiter.longitude.toStringAsFixed(5)}°');
  print('Spica: ${eph.fixstar('Spica', et, 0).longitude.toStringAsFixed(5)}°');

  print('— Orbits and phases');
  final o = eph.orbitalElements(et, SeBody.mars, 0);
  print('Mars: a ${o.semiMajorAxis.toStringAsFixed(4)} AU, e ${o.eccentricity.toStringAsFixed(4)}');
  final n = eph.nodesApsides(et, SeBody.mars, 0, method: NodeMethod.osculating);
  print('its node ${n.ascending.longitude.toStringAsFixed(3)}°, perihelion ${n.perihelion.longitude.toStringAsFixed(3)}°');
  final ph = eph.phenomena(et, SeBody.venus, 0);
  print('Venus: magnitude ${ph.magnitude!.toStringAsFixed(2)}, lit ${(ph.phase * 100).toStringAsFixed(1)} %, elongation ${ph.elongation.toStringAsFixed(1)}°');

  print('— Searches');
  final from = eph.julday(2026, 1, 1, 0);
  print('Sun at 0° Aries: ${when(eph.crossingUt(SeBody.sun, 0, from, 0))}');
  final node = eph.moonNodeCrossingUt(from, 0);
  print('Moon at its ${node.ascending ? 'ascending' : 'descending'} node: ${when(node.jdUt)}');
  double elongation(double jdTt) => norm360(eph.calc(jdTt, SeBody.moon, 0).longitude - eph.calc(jdTt, SeBody.sun, 0).longitude);
  final full = AngleSearch.next(elongation, 180, from + eph.deltaT(from), stepDays: 1);
  print('full Moon: ${when(eph.ttToUt(full))}');

  print('— Eclipses');
  final solar = eph.solarEclipse(from, types: Ecl.total);
  final path = eph.solarEclipseWhere(solar.maximum)!;
  print('total solar eclipse ${when(solar.maximum)}, greatest at ${path.lat.toStringAsFixed(1)}°, ${path.lon.toStringAsFixed(1)}°');
  const madrid = (lon: -3.7038, lat: 40.4168, alt: 650.0);
  final here = eph.solarEclipseAt(from, madrid)!;
  print('from Madrid: ${when(here.maximum)}, magnitude ${here.aspect.magnitude.toStringAsFixed(3)}, Saros ${here.aspect.saros!.series}');
  final lunar = eph.lunarEclipse(from);
  print('lunar eclipse ${when(lunar.maximum)}, umbral magnitude ${lunar.aspect.umbralMagnitude.toStringAsFixed(3)}');
  final occ = eph.lunarOccultation(from, SeBody.venus)!;
  print('the Moon covers Venus ${when(occ.maximum)}');

  print('— Horizon and visibility');
  final rise = eph.riseTrans(from, SeBody.sun, 0, SeConst.calcRise, geo)!;
  print('sunrise ${when(rise)}');
  final dawn = eph.riseTrans(from, SeBody.sun, 0, SeConst.calcRise | SeConst.bitAstroTwilight, geo)!;
  print('astronomical dawn ${when(dawn)}');
  final seen = eph.heliacalEvent(from, geo, SeBody.venus, HeliacalEvent.values.first);
  print('Venus, ${HeliacalEvent.values.first.name}: ${seen == null ? 'none' : when(seen.best)}');
  print('its Gauquelin sector now: ${eph.gauquelinSector(from, SeBody.venus, 0, SectorMethod.values.first, geo)!.toStringAsFixed(2)}');

  print('— Time');
  final utc = eph.utcToJd(2016, 12, 31, 23, 59, 60.5);
  final back = eph.ttToUtc(utc.tt);
  print('leap second back from TT: ${back.hour}:${back.minute}:${back.second.toStringAsFixed(1)}');
  print('equation of time ${(eph.equationOfTime(from) * 1440).toStringAsFixed(2)} min, sidereal time ${eph.siderealTime(from).toStringAsFixed(4)} h');

  print('— Without packs');
  final formulas = VjEphemeris.fromFormulas(starsCsv: stars);
  final jd = formulas.julday(-3101, 2, 18, 0, gregorian: false); // 3102 BCE, Julian calendar
  final sun = formulas.calcUt(jd, SeBody.sun, 0);
  print('Sun on 18 Feb 3102 BCE: ${sun.longitude.toStringAsFixed(4)}°, approximate: ${sun.returnFlags & SeFlag.approximate != 0}');
  try {
    eph.calcUt(jd, SeBody.sun, 0);
  } on VjeRangeError catch (e) {
    print('with the bundled packs alone: no pack for JD ${e.jdTdb.toStringAsFixed(1)}');
  }
}
