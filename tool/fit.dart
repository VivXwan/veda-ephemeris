// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Chebyshev re-fitting and quantisation for the compact ephemeris format.
library;

import 'dart:math' as math;

/// Coefficients c_0..c_n of the degree-[n] Chebyshev interpolant of [f] on
/// [a, b], from its values at the n+1 Chebyshev nodes (first kind).
List<List<double>> chebFit(List<double> Function(double t) f, double a, double b, int n) {
  final m = n + 1;
  final mid = (a + b) / 2, half = (b - a) / 2;
  final xs = [for (var k = 0; k < m; k++) math.cos(math.pi * (k + 0.5) / m)];
  final vals = [for (final x in xs) f(mid + half * x)];
  final dims = vals.first.length;
  return [
    for (var d = 0; d < dims; d++)
      [
        for (var j = 0; j < m; j++)
          () {
            var s = 0.0;
            for (var k = 0; k < m; k++) {
              s += vals[k][d] * math.cos(math.pi * j * (k + 0.5) / m);
            }
            return (j == 0 ? 1 : 2) * s / m;
          }(),
      ],
  ];
}

/// Value of a Chebyshev series at x in [−1, 1].
double chebValue(List<double> c, double x) {
  var b1 = 0.0, b2 = 0.0;
  for (var k = c.length - 1; k >= 1; k--) {
    final t = 2 * x * b1 - b2 + c[k];
    b2 = b1;
    b1 = t;
  }
  return x * b1 - b2 + c[0];
}

/// Quantises coefficients to integer multiples of [q], dropping trailing
/// zeros (at least one coefficient is kept).
List<int> quantise(List<double> c, double q) {
  final out = [for (final v in c) (v / q).round()];
  while (out.length > 1 && out.last == 0) {
    out.removeLast();
  }
  return out;
}

/// Bytes of a zigzag LEB128 varint.
int varintSize(int v) {
  var z = v >= 0 ? v * 2 : -v * 2 - 1;
  var n = 1;
  while (z >= 128) {
    z >>= 7;
    n++;
  }
  return n;
}

/// Appends a zigzag LEB128 varint to [out].
void writeVarint(List<int> out, int v) {
  var z = v >= 0 ? v * 2 : -v * 2 - 1;
  while (z >= 128) {
    out.add((z & 127) | 128);
    z >>= 7;
  }
  out.add(z);
}
