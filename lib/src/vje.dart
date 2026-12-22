// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// The compact ephemeris format (`.vje`): Chebyshev segments re-fitted from
/// JPL DE442/DE441 (public domain), coefficients stored as quantised
/// zigzag varints. Pure Dart; reads bytes, never files.
///
/// Layout (little-endian):
///   "VJE1", u16 version (1), u16 body count, f64 start JD, f64 end JD (TDB),
///   f64 EMRAT (Earth/Moon mass ratio), u16 source (e.g. 442), u16 flags
///   (1: blended with DE441 towards the pack's outer edge);
///   per body: u16 body, u16 index stride, f64 segment days, f64 quantum km,
///   u32 segment count, u32 index offset, u32 data offset, u32 data length;
///   index: u32 offsets (relative to the body's data) of every stride-th
///   segment; data: per segment, per x/y/z, a u8 coefficient count then the
///   coefficients as zigzag LEB128 varints in units of the quantum.
library;

import 'dart:typed_data';

import 'vj/series.dart' show SeriesTheory;

/// Bodies stored in a pack. Positions are ICRF, km; all but [moon] are
/// relative to the solar-system barycentre; [moon] is geocentric. The small
/// bodies from [chiron] on come in packs of their own.
enum VjeBody { moon, emb, sun, mercury, venus, mars, jupiter, saturn, uranus, neptune, pluto, chiron, pholus, ceres, pallas, juno, vesta }

/// Thrown when no loaded pack covers a moment.
final class VjeRangeError implements Exception {
  const VjeRangeError(this.jdTdb);

  final double jdTdb;

  @override
  String toString() => 'No ephemeris pack covers JD $jdTdb (TDB)';
}

final class _BodyTable {
  _BodyTable(this.body, this.stride, this.days, this.quantum, this.count, this.index, this.data);

  final VjeBody body;
  final int stride;
  final double days, quantum;
  final int count;
  final Uint32List index;
  final Uint8List data;

  /// Decoded segment cache (the last one used).
  int _cachedSegment = -1;
  List<Float64List> _cached = const [];
}

/// One pack: a contiguous time span with every body.
final class VjePack {
  VjePack._(this.startJd, this.endJd, this.emrat, this.source, this._bodies);

  factory VjePack(Uint8List bytes) {
    final bd = ByteData.sublistView(bytes);
    if (String.fromCharCodes(bytes.sublist(0, 4)) != 'VJE1') throw const FormatException('not a .vje pack');
    const e = Endian.little;
    final version = bd.getUint16(4, e);
    if (version != 1) throw FormatException('unsupported .vje version $version');
    final n = bd.getUint16(6, e);
    final start = bd.getFloat64(8, e), end = bd.getFloat64(16, e), emrat = bd.getFloat64(24, e);
    final source = bd.getUint16(32, e);
    final bodies = <VjeBody, _BodyTable>{};
    var o = 36;
    for (var i = 0; i < n; i++) {
      final body = VjeBody.values[bd.getUint16(o, e)];
      final stride = bd.getUint16(o + 2, e);
      final days = bd.getFloat64(o + 4, e), q = bd.getFloat64(o + 12, e);
      final count = bd.getUint32(o + 20, e);
      final indexOff = bd.getUint32(o + 24, e), dataOff = bd.getUint32(o + 28, e), dataLen = bd.getUint32(o + 32, e);
      final nIndex = (count + stride - 1) ~/ stride;
      final index = Uint32List(nIndex);
      for (var k = 0; k < nIndex; k++) {
        index[k] = bd.getUint32(indexOff + 4 * k, e);
      }
      bodies[body] = _BodyTable(body, stride, days, q, count, index, Uint8List.sublistView(bytes, dataOff, dataOff + dataLen));
      o += 36;
    }
    return VjePack._(start, end, emrat, source, bodies);
  }

  final double startJd, endJd, emrat;

  /// JPL ephemeris number the pack was made from (e.g. 442).
  final int source;
  final Map<VjeBody, _BodyTable> _bodies;

  bool covers(double jd) => jd >= startJd && jd <= endJd;
  bool has(VjeBody body) => _bodies.containsKey(body);

  /// Position (km) and velocity (km/day) of [body] at TDB Julian day [jd].
  ({Float64List pos, Float64List vel}) state(VjeBody body, double jd) {
    final t = _bodies[body]!;
    var i = ((jd - startJd) / t.days).floor();
    if (i < 0) i = 0;
    if (i >= t.count) i = t.count - 1;
    if (t._cachedSegment != i) {
      t._cached = _decode(t, i);
      t._cachedSegment = i;
    }
    final a = startJd + i * t.days;
    final x = 2 * (jd - a) / t.days - 1;
    final pos = Float64List(3), vel = Float64List(3);
    for (var d = 0; d < 3; d++) {
      final c = t._cached[d];
      // Clenshaw for value and derivative together.
      var b1 = 0.0, b2 = 0.0, d1 = 0.0, d2 = 0.0;
      for (var k = c.length - 1; k >= 1; k--) {
        final b0 = 2 * x * b1 - b2 + c[k];
        final dd = 2 * x * d1 - d2 + 2 * b1;
        b2 = b1;
        b1 = b0;
        d2 = d1;
        d1 = dd;
      }
      pos[d] = x * b1 - b2 + c[0];
      vel[d] = (x * d1 - d2 + b1) * 2 / t.days;
    }
    return (pos: pos, vel: vel);
  }

  static List<Float64List> _decode(_BodyTable t, int i) {
    final data = t.data;
    var p = t.index[i ~/ t.stride];
    // Skip segments up to i within the stride.
    for (var s = (i ~/ t.stride) * t.stride; s < i; s++) {
      for (var d = 0; d < 3; d++) {
        final n = data[p++];
        for (var k = 0; k < n; k++) {
          while (data[p++] & 0x80 != 0) {}
        }
      }
    }
    final out = <Float64List>[];
    for (var d = 0; d < 3; d++) {
      final n = data[p++];
      final c = Float64List(n);
      for (var k = 0; k < n; k++) {
        var z = 0, shift = 0, b = 0;
        do {
          b = data[p++];
          z |= (b & 0x7f) << shift;
          shift += 7;
        } while (b & 0x80 != 0);
        final v = (z & 1) == 0 ? z >> 1 : -((z + 1) >> 1);
        c[k] = v * t.quantum;
      }
      out.add(c);
    }
    return out;
  }
}

/// When to use formulas in place of packs. They cover the same time as the
/// full set of packs, need no data, and are approximate: planets to about 1″,
/// the Moon to a few.
enum FormulaUse {
  /// Never: a moment without a pack throws [VjeRangeError].
  never,

  /// Where no pack is loaded.
  whenMissing,

  /// Always, whatever is loaded.
  always,
}

/// Every loaded pack, picked by moment.
final class VjeStore {
  VjeStore({this.formulas = FormulaUse.never});

  final FormulaUse formulas;
  int? _pinned;

  /// Where the planets and the Moon at [jd] come from: −1 for the packs, or
  /// the number of a set of formulas.
  int sourceAt(double jd) =>
      _pinned ??
      switch (formulas) {
        FormulaUse.never => -1,
        FormulaUse.always => SeriesTheory.setAt(jd),
        FormulaUse.whenMissing => _inPack(jd) ? -1 : SeriesTheory.setAt(jd),
      };

  bool usesFormulas(double jd) => sourceAt(jd) >= 0;

  /// Runs [f] with one source for everything around [jd]: a place and its
  /// speed must not mix packs and formulas, or two sets, which differ by a trace.
  T around<T>(double jd, T Function() f) {
    if (_pinned != null || formulas == FormulaUse.never) return f();
    // Light from Pluto is up to 0.3 days old.
    _pinned = formulas != FormulaUse.always && _inPack(jd - 0.5) && _inPack(jd + 0.5) ? -1 : SeriesTheory.setAt(jd);
    try {
      return f();
    } finally {
      _pinned = null;
    }
  }

  bool _inPack(double jd) => _packs.any((p) => p.covers(jd));

  final List<VjePack> _packs = [];
  VjePack? _last;

  /// Packs of small bodies.
  final List<VjePack> _small = [];

  void add(VjePack p) {
    (p.has(VjeBody.moon) ? _packs : _small)
      ..add(p)
      ..sort((a, b) => a.startJd.compareTo(b.startJd));
  }

  /// Whether there is a source for the planets and the Moon at [jd].
  bool covers(double jd) =>
      formulas != FormulaUse.always && _inPack(jd) || formulas != FormulaUse.never && SeriesTheory.covers(jd);

  /// Earth/Moon mass ratio of the source at [jd].
  double emrat(double jd) => usesFormulas(jd) ? SeriesTheory.emrat : _pack(jd).emrat;

  VjePack _pack(double jd) {
    final l = _last;
    if (l != null && l.covers(jd)) return l;
    for (final p in _packs) {
      if (p.covers(jd)) return _last = p;
    }
    throw VjeRangeError(jd);
  }

  ({Float64List pos, Float64List vel}) state(VjeBody body, double jd) {
    if (body.index < VjeBody.chiron.index) {
      final source = sourceAt(jd);
      if (source < 0) return _pack(jd).state(body, jd);
      if (_pinned == null && !SeriesTheory.covers(jd)) throw VjeRangeError(jd);
      return SeriesTheory.sets[source].state(body, jd);
    }
    for (final p in _small) {
      if (p.covers(jd) && p.has(body)) return p.state(body, jd);
    }
    throw VjeRangeError(jd);
  }
}
