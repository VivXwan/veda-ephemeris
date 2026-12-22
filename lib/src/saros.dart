// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Saros series of eclipses.
///
/// 223 lunations bring back the same eclipse; 358 lunations (the inex) bring
/// one of the next series. Every eclipse is thus 358 i + 223 j lunations from
/// a known one, and i is the difference of their series.
library;

import 'saros_table.dart';

/// A Saros series and the eclipse's place in it, 1 for the first.
typedef Saros = ({int series, int? member});

const double _synodic = 29.530588861;

/// Lunations of TT [jd] from the new moon of 6 January 2000.
int _newMoon(double jd) => ((jd - 2451550.09766 - (0.00015437 - 0.00000015 * _c(jd)) * _c(jd) * _c(jd)) / _synodic).round();
double _c(double jd) => (jd - 2451545) / 36525;

Saros _saros(int k, int reference, int firstSeries, List<int> table) {
  // 358 ≡ 135 (mod 223), whose inverse is 38: k = 358 i + 223 j fixes i up
  // to 223, and only one of those series runs at the time.
  final i = k * 38 % 223;
  for (var n = i + 223 * ((k / 358 - i) / 223).round() - 223, tries = 0; tries < 3; n += 223, tries++) {
    final row = n + reference - firstSeries;
    if (row < 0 || 2 * row >= table.length) continue;
    final member = (k - 358 * n) ~/ 223 + table[2 * row] + 1;
    if (member >= 1 && member <= table[2 * row + 1]) return (series: n + reference, member: member);
  }
  return (series: i + 223 * ((k / 358 - i) / 223).round() + reference, member: null);
}

/// Series of the solar eclipse at the new moon near TT [jd]. The member is
/// null for the few series cut off by the ends of the ephemeris.
Saros sarosOfSolar(double jd) => _saros(_newMoon(jd) + 5, 145, solarSarosFirst, solarSaros);

/// Series of the lunar eclipse at the full moon near TT [jd].
Saros sarosOfLunar(double jd) => _saros(_newMoon(jd - _synodic / 2), 124, lunarSarosFirst, lunarSaros);
