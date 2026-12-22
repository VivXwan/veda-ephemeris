// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Reads NAIF SPK kernels (`.bsp`), the form in which JPL gives out orbits of
/// asteroids, comets, planetary moons and planet centres.
///
/// Written from NAIF's public "DAF Required Reading" and "SPK Required
/// Reading". Segment types: 1 and 21 (modified difference arrays: small
/// bodies from Horizons), 2 and 3 (Chebyshev polynomials: planets, moons).
library;

import 'dart:math' as math;
import 'dart:typed_data';

/// Gives [length] bytes of a file from [offset] on.
typedef SpkRead = Uint8List Function(int offset, int length);

const double _day = 86400, _epoch = 2451545;

/// One run of data: [target] relative to [center] between two times.
final class SpkSpan {
  SpkSpan._(this.start, this.end, this.target, this.center, this.type, this._from, this._to);

  /// TDB Julian days.
  final double start, end;

  /// NAIF numbers.
  final int target, center;
  final int type;
  final int _from, _to; // addresses of 8-byte words, from 1

  Float64List? _tail; // directory (2, 3) or the records' last epochs (1, 21)
  int _size = 0;
  int _record = -1;
  Float64List _data = Float64List(0);
}

/// An open kernel.
final class SpkKernel {
  /// From the whole file in memory.
  factory SpkKernel(Uint8List bytes) => SpkKernel.reader((o, n) => Uint8List.sublistView(bytes, o, o + n));

  /// Reads the file piece by piece through [read], for kernels too large to
  /// hold.
  factory SpkKernel.reader(SpkRead read) {
    final head = read(0, 1024);
    if (String.fromCharCodes(head.sublist(0, 7)) != 'DAF/SPK') throw const FormatException('not an SPK kernel');
    final e = switch (String.fromCharCodes(head.sublist(88, 96))) {
      'LTL-IEEE' => Endian.little,
      'BIG-IEEE' => Endian.big,
      final f => throw FormatException('unknown number format "$f"'),
    };
    final h = ByteData.sublistView(head);
    if (h.getInt32(8, e) != 2 || h.getInt32(12, e) != 6) throw const FormatException('not an SPK summary format');
    final spans = <SpkSpan>[];
    for (var next = h.getInt32(76, e); next > 0;) {
      final page = read((next - 1) * 1024, 1024), r = ByteData.sublistView(page);
      final n = r.getFloat64(16, e).toInt();
      for (var i = 0, o = 24; i < n; i++, o += 40) {
        int number(int k) => r.getInt32(o + 16 + 4 * k, e);
        final type = number(3);
        if (number(2) != 1) continue; // only the ICRF
        if (type != 1 && type != 2 && type != 3 && type != 21) continue;
        spans.add(SpkSpan._(_epoch + r.getFloat64(o, e) / _day, _epoch + r.getFloat64(o + 8, e) / _day, number(0), number(1), type,
            number(4), number(5)));
      }
      next = r.getFloat64(0, e).toInt();
    }
    if (spans.isEmpty) throw const FormatException('no segment this reader knows (types 1, 2, 3, 21 in the ICRF)');
    return SpkKernel._(read, e, List.unmodifiable(spans));
  }

  SpkKernel._(this._read, this._e, this.spans);

  final SpkRead _read;
  final Endian _e;
  final List<SpkSpan> spans;

  Float64List _words(int address, int count) {
    final b = ByteData.sublistView(Uint8List.fromList(_read((address - 1) * 8, count * 8)));
    final out = Float64List(count);
    for (var i = 0; i < count; i++) {
      out[i] = b.getFloat64(8 * i, _e);
    }
    return out;
  }

  /// The span with [target] at TDB [jd]; the last one in a file goes first,
  /// as NAIF has it. Null if there is none.
  SpkSpan? find(int target, double jd) {
    for (var i = spans.length - 1; i >= 0; i--) {
      final s = spans[i];
      if (s.target == target && jd >= s.start && jd <= s.end) return s;
    }
    return null;
  }

  /// Position (km) and velocity (km/day) of the span's target relative to
  /// its centre at TDB [jd].
  ({List<double> pos, List<double> vel}) state(SpkSpan s, double jd) {
    final t = (jd - _epoch) * _day;
    return s.type == 1 || s.type == 21 ? _differences(s, t) : _chebyshev(s, t);
  }

  ({List<double> pos, List<double> vel}) _chebyshev(SpkSpan s, double t) {
    final d = s._tail ??= _words(s._to - 3, 4); // start, length, words, records
    final size = d[2].toInt(), i = ((t - d[0]) / d[1]).floor().clamp(0, d[3].toInt() - 1);
    if (s._record != i) {
      s
        .._data = _words(s._from + i * size, size)
        .._record = i;
    }
    final r = s._data, parts = s.type == 2 ? 3 : 6, n = (size - 2) ~/ parts, x = (t - r[0]) / r[1];
    final pos = List<double>.filled(3, 0), vel = List<double>.filled(3, 0);
    for (var c = 0; c < parts; c++) {
      var b1 = 0.0, b2 = 0.0, d1 = 0.0, d2 = 0.0;
      final o = 2 + c * n;
      for (var k = n - 1; k >= 1; k--) {
        final b0 = 2 * x * b1 - b2 + r[o + k], d0 = 2 * x * d1 - d2 + 2 * b1;
        (b2, b1) = (b1, b0);
        (d2, d1) = (d1, d0);
      }
      final value = x * b1 - b2 + r[o];
      if (c < 3) {
        pos[c] = value;
        vel[c] = (x * d1 - d2 + b1) / r[1] * _day;
      } else {
        vel[c - 3] = value * _day;
      }
    }
    return (pos: pos, vel: vel);
  }

  /// Types 1 and 21: a table of modified divided differences, as the
  /// integrator (Krogh's) left it at each step.
  ({List<double> pos, List<double> vel}) _differences(SpkSpan s, double t) {
    var ends = s._tail;
    if (ends == null) {
      final last = s.type == 1 ? null : _words(s._to - 1, 2); // table width, records
      final width = last == null ? 15 : last[0].toInt();
      final n = (last == null ? _words(s._to, 1)[0] : last[1]).toInt();
      s._size = 4 * width + 11;
      ends = s._tail = _words(s._from + n * s._size, n);
    }
    // The first record whose last epoch is not before t.
    var lo = 0, hi = ends.length - 1;
    while (lo < hi) {
      final m = (lo + hi) >> 1;
      ends[m] < t ? lo = m + 1 : hi = m;
    }
    if (s._record != lo) {
      s
        .._data = _words(s._from + lo * s._size, s._size)
        .._record = lo;
    }
    final r = s._data, width = (s._size - 11) ~/ 4;
    final delta = t - r[0], refs = 1 + width, table = refs + 6, orders = table + 3 * width;
    final top = r[orders].toInt();
    final fc = Float64List(width + 1), wc = Float64List(width + 1), w = Float64List(2 * width + 4);
    fc[0] = 1;
    var tp = delta;
    for (var j = 0; j < top - 2; j++) {
      final g = r[1 + j];
      fc[j + 1] = tp / g;
      wc[j] = delta / g;
      tp = delta + g;
    }
    for (var j = 1; j <= top; j++) {
      w[j] = 1 / j;
    }
    var ks = top - 1, jx = 0;
    void next() {
      for (var j = 1; j <= jx; j++) {
        w[j + ks] = fc[j] * w[j + ks - 1] - wc[j - 1] * w[j + ks];
      }
      ks--;
    }

    while (ks >= 2) {
      jx++;
      next();
    }
    double sum(int i) {
      var a = 0.0;
      for (var j = r[orders + 1 + i].toInt(); j >= 1; j--) {
        a += r[table + i * width + j - 1] * w[j + ks];
      }
      return a;
    }

    final pos = [for (var i = 0; i < 3; i++) r[refs + 2 * i] + delta * (r[refs + 2 * i + 1] + delta * sum(i))];
    next();
    final vel = [for (var i = 0; i < 3; i++) (r[refs + 2 * i + 1] + delta * sum(i)) * _day];
    return (pos: pos, vel: vel);
  }

  /// First and last TDB Julian day of [target]; null if it is not here.
  ({double start, double end})? range(int target) {
    final s = spans.where((x) => x.target == target);
    if (s.isEmpty) return null;
    return (start: s.map((x) => x.start).reduce(math.min), end: s.map((x) => x.end).reduce(math.max));
  }
}
