// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Veda Ephemeris: a pure-Dart astronomical ephemeris built from JPL
/// DE442/DE441 and IAU/IERS models (via ERFA), covering 13,141 BCE – AD
/// 17,139 with downloadable data packs.
library;

export 'src/crossings.dart';
export 'src/ephemeris.dart';
export 'src/vj/deltat.dart' show deltaTDays, deltaTSeconds;
export 'src/vj/erfa.dart' show NutationModel, nutationModel;
export 'src/vj/stars.dart';
export 'src/vj/vj_ephemeris.dart';
export 'src/vje.dart';
