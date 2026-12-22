// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// The calls that take Terrestrial Time, for moments in Universal Time
/// (the `_ut` functions of the Swiss Ephemeris API).
library;

import 'dart:math' as math;

import 'crossings.dart';
import 'ephemeris.dart';
import 'phenomena.dart';
import 'time.dart';

/// Each is the call of the same name without "Ut", with UT Julian days in
/// and, where a moment is the answer, out.
extension UniversalTime on Ephemeris {
  double _tt(double jdUt) => jdUt + deltaT(jdUt);

  CalcResult calcUt(double jdUt, int body, int flags) => calc(_tt(jdUt), body, flags);

  CalcResult calcFromUt(double jdUt, int body, int center, int flags) => calcFrom(_tt(jdUt), body, center, flags);

  CalcResult fixstarUt(String star, double jdUt, int flags) => fixstar(star, _tt(jdUt), flags);

  NodesApsides nodesApsidesUt(double jdUt, int body, int flags, {int method = NodeMethod.mean}) =>
      nodesApsides(_tt(jdUt), body, flags, method: method);

  OrbitalElements orbitalElementsUt(double jdUt, int body, int flags, {bool innerMasses = false}) =>
      orbitalElements(_tt(jdUt), body, flags, innerMasses: innerMasses);

  ({double max, double min, double now}) distanceRangeUt(double jdUt, int body, int flags) =>
      distanceRange(_tt(jdUt), body, flags);

  Phenomena phenomenaUt(double jdUt, int body, int flags, {double? h, double? g}) =>
      phenomena(_tt(jdUt), body, flags, h: h, g: g);

  double getAyanamsaUt(double jdUt, {bool nutation = false}) => getAyanamsa(_tt(jdUt), nutation: nutation);

  double crossingUt(int body, double longitude, double jdUt, int flags, {bool backward = false}) =>
      ttToUt(crossing(body, longitude, _tt(jdUt), flags, backward: backward));

  double helioCrossingUt(int body, double longitude, double jdUt, int flags, {bool backward = false}) =>
      ttToUt(helioCrossing(body, longitude, _tt(jdUt), flags, backward: backward));

  ({double jdUt, double longitude, bool ascending}) moonNodeCrossingUt(double jdUt, int flags, {bool backward = false}) {
    final c = moonNodeCrossing(_tt(jdUt), flags, backward: backward);
    return (jdUt: ttToUt(c.jdEt), longitude: c.longitude, ascending: c.ascending);
  }

  /// Sidereal time at Greenwich in hours for an [obliquity] and a [nutation]
  /// in longitude (degrees) of the caller's (`swe_sidtime0`).
  double siderealTimeWith(double jdUt, double obliquity, double nutation) =>
      (siderealTime(jdUt, mean: true) + nutation * math.cos(obliquity * math.pi / 180) / 15) % 24;
}
