// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
import 'dart:io';

import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/src/vje.dart';

/// Loads the bundled packs (assets/vje, 1798–2403).
VjeStore bundledStore() {
  final s = VjeStore();
  for (final f in Directory('assets/vje').listSync().whereType<File>().where((f) => f.path.endsWith('.vje'))) {
    s.add(VjePack(f.readAsBytesSync()));
  }
  return s;
}

void main() {
  test('bundled packs cover 1798–2403 without gaps', () {
    final s = bundledStore();
    for (var jd = 2377817.0; jd < 2599001.0; jd += 97.3) {
      expect(s.covers(jd), isTrue, reason: 'JD $jd');
    }
    expect(s.covers(2377816.0), isFalse);
    expect(s.emrat(2451545.0), closeTo(81.30056, 1e-4));
  });
}
