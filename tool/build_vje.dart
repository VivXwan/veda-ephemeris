// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Builds `.vje` packs from JPL SPK files.
///
///     dart run tool/build_vje.dart OUT_DIR FIRST_PACK LAST_PACK
///
/// Pack i covers TDB JD [2451545 + i·36864, 2451545 + (i+1)·36864): about
/// 101 years, a multiple of every segment length. Packs that lie wholly
/// inside DE442 (1550–2650) come from DE442, the rest from DE441.
library;

import 'dart:io';
import 'dart:math' as math;
import 'dart:typed_data';

import 'fit.dart';
import 'spk.dart';

const double packDays = 36864;
const double epoch = 2451545.0;

/// 0.0005″ at the body's least geocentric distance, in km.
double _tol(double minAu) => minAu * 149597870.7 * 0.0005 / 206264.806;

/// (body code, segment days, base degree, tolerance km). Segment lengths and
/// degrees from the size experiment on DE442. Error budget for a
/// geocentric direction (0.0005″): the body 0.6, the Earth (EMB) 0.4 at
/// Venus's least distance (0.26 AU), so body + Earth stays within budget; the
/// Moon is stored geocentric and gets 0.8.
final _bodies = <(int, double, int, double)>[
  (0, 32, 35, 0.8 * _tol(0.00238)), // Moon, geocentric
  (1, 128, 26, 0.4 * _tol(0.26)), // EMB
  (2, 256, 25, 0.6 * _tol(0.98)), // Sun
  (3, 64, 32, 0.6 * _tol(0.55)), // Mercury
  (4, 256, 29, 0.6 * _tol(0.26)), // Venus
  (5, 512, 33, 0.6 * _tol(0.37)), // Mars
  (6, 1024, 10, 0.6 * _tol(3.9)), // Jupiter
  (7, 1024, 8, 0.6 * _tol(8.0)), // Saturn
  (8, 1024, 5, 0.6 * _tol(17.3)), // Uranus
  (9, 1024, 4, 0.6 * _tol(28.8)), // Neptune
  (10, 1024, 4, 0.6 * _tol(28.6)), // Pluto
];

const _naifBary = [-1, Naif.emb, Naif.sun, Naif.mercuryBary, Naif.venusBary, Naif.marsBary, Naif.jupiterBary,
  Naif.saturnBary, Naif.uranusBary, Naif.neptuneBary, Naif.plutoBary];

void main(List<String> args) {
  if (args.length != 3) {
    stderr.writeln('usage: build_vje.dart <outDir> <firstPack> <lastPack>');
    exit(64);
  }
  final out = Directory(args[0])..createSync(recursive: true);
  final first = int.parse(args[1]), last = int.parse(args[2]);
  final de442 = SpkFile.open('.ephe-src/jpl/de442.bsp');
  SpkFile? de441;
  final d442 = de442.find(Naif.sun, Naif.ssb).single;
  bool inside442(int i) => epoch + i * packDays >= d442.startJd && epoch + (i + 1) * packDays <= d442.endJd;
  var first442 = 0, last442 = 0;
  while (inside442(first442 - 1)) {
    first442--;
  }
  while (inside442(last442 + 1)) {
    last442++;
  }
  for (var i = first; i <= last; i++) {
    final a = epoch + i * packDays, b = a + packDays;
    final use442 = inside442(i);
    final src = use442 ? de442 : (de441 ??= SpkFile.open('.ephe-src/jpl/de441.bsp'));
    // The outermost DE442 packs blend from/to DE441 so the two JPL solutions
    // join without a jump (they differ by up to ~30,000 km for Uranus).
    final edge = i == first442 ? 1 : (i == last442 ? -1 : 0);
    final sw = Stopwatch()..start();
    final bytes = buildPack(src, use442 ? 442 : 441, a, b,
        blendFrom: edge == 0 ? null : (de441 ??= SpkFile.open('.ephe-src/jpl/de441.bsp')), blendRising: edge == 1);
    final f = File('${out.path}/${packName(i)}')..writeAsBytesSync(bytes);
    stdout.writeln('${packName(i)}: JD $a..$b DE${use442 ? 442 : 441}${edge == 0 ? '' : ' (blended with DE441)'} '
        '${(bytes.length / 1024).toStringAsFixed(0)} KB in ${sw.elapsedMilliseconds} ms -> ${f.path}');
  }
}

String packName(int i) => 'vje_${i < 0 ? 'm' : 'p'}${i.abs().toString().padLeft(3, '0')}.vje';

List<double> Function(double) _fn(SpkFile src, int body) {
  if (body == 0) {
    return (t) {
      final m = src.stateOf(Naif.moon, Naif.emb, t).pos, e = src.stateOf(Naif.earth, Naif.emb, t).pos;
      return [m[0] - e[0], m[1] - e[1], m[2] - e[2]];
    };
  }
  return (t) => src.stateOf(_naifBary[body], Naif.ssb, t).pos;
}

/// EMRAT from the data: |Moon − EMB| / |Earth − EMB|.
double emratOf(SpkFile src, double jd) =>
    norm(src.stateOf(Naif.moon, Naif.emb, jd).pos) / norm(src.stateOf(Naif.earth, Naif.emb, jd).pos);

/// Builds one pack from [src] over [a, b). With [blendFrom], positions move
/// smoothly from [blendFrom] to [src] across the pack ([blendRising]) or
/// from [src] to [blendFrom] (otherwise), with a smoothstep weight so both
/// position and velocity are continuous at the ends.
Uint8List buildPack(SpkFile src, int source, double a, double b, {SpkFile? blendFrom, bool blendRising = true}) {
  List<double> Function(double) motion(int body) {
    final main = _fn(src, body);
    if (blendFrom == null) return main;
    final other = _fn(blendFrom, body);
    return (t) {
      final m = main(t);
      final x = ((t - a) / (b - a)).clamp(0.0, 1.0);
      final s = x * x * (3 - 2 * x);
      final w = blendRising ? s : 1 - s; // weight of [src]
      final o = other(t);
      return [for (var k = 0; k < 3; k++) w * m[k] + (1 - w) * o[k]];
    };
  }

  return packBodies(_bodies, motion, a, b,
      source: source, emrat: emratOf(src, (a + b) / 2), flags: blendFrom == null ? 0 : 1); // 1: blended with DE441 at the outer edge
}

/// Fits and packs [bodies] (code, segment days, base degree, tolerance km)
/// moving as [motion] says (km, at TDB) over [a, b).
Uint8List packBodies(List<(int, double, int, double)> bodies, List<double> Function(double) Function(int body) motion, double a, double b,
    {required int source, double emrat = 0, int flags = 0}) {
  const stride = 16;
  final tables = <(int, int, double, double, int, List<int>, List<int>)>[];
  for (final (body, days, baseN, tol) in bodies) {
    final q = 0.6 * tol / math.sqrt(baseN + 1);
    final fn = motion(body);
    final count = ((b - a) / days).round();
    final data = <int>[], index = <int>[];
    for (var g = 0; g < count; g++) {
      if (g % stride == 0) index.add(data.length);
      final ga = a + g * days, gb = ga + days;
      List<List<int>>? best;
      for (var n = baseN; n <= baseN + 12 && best == null; n++) {
        final c = chebFit(fn, ga, gb, n);
        final qc = [for (final comp in c) quantise(comp, q)];
        if (_ok(fn, ga, gb, qc, q, tol, n)) best = qc;
      }
      if (best == null) throw StateError('body $body segment $g at JD $ga: tolerance not reached');
      for (final comp in best) {
        if (comp.length > 255) throw StateError('too many coefficients');
        data.add(comp.length);
        for (final v in comp) {
          writeVarint(data, v);
        }
      }
    }
    tables.add((body, stride, days, q, count, index, data));
  }

  // Assemble.
  final header = BytesBuilder();
  final h = ByteData(36);
  for (var k = 0; k < 4; k++) {
    h.setUint8(k, 'VJE1'.codeUnitAt(k));
  }
  h
    ..setUint16(4, 1, Endian.little)
    ..setUint16(6, tables.length, Endian.little)
    ..setFloat64(8, a, Endian.little)
    ..setFloat64(16, b, Endian.little)
    ..setFloat64(24, emrat, Endian.little)
    ..setUint16(32, source, Endian.little)
    ..setUint16(34, flags, Endian.little);
  header.add(h.buffer.asUint8List());
  final dirSize = 36 * tables.length;
  var offset = 36 + dirSize;
  final dir = ByteData(dirSize);
  final blobs = BytesBuilder();
  for (var t = 0; t < tables.length; t++) {
    final (body, stride, days, q, count, index, data) = tables[t];
    final indexOff = offset;
    final idx = ByteData(4 * index.length);
    for (var k = 0; k < index.length; k++) {
      idx.setUint32(4 * k, index[k], Endian.little);
    }
    blobs.add(idx.buffer.asUint8List());
    offset += 4 * index.length;
    final dataOff = offset;
    blobs.add(Uint8List.fromList(data));
    offset += data.length;
    final o = 36 * t;
    dir
      ..setUint16(o, body, Endian.little)
      ..setUint16(o + 2, stride, Endian.little)
      ..setFloat64(o + 4, days, Endian.little)
      ..setFloat64(o + 12, q, Endian.little)
      ..setUint32(o + 20, count, Endian.little)
      ..setUint32(o + 24, indexOff, Endian.little)
      ..setUint32(o + 28, dataOff, Endian.little)
      ..setUint32(o + 32, data.length, Endian.little);
  }
  header
    ..add(dir.buffer.asUint8List())
    ..add(blobs.takeBytes());
  return header.takeBytes();
}

/// Dense check of a quantised segment against the source, ends included.
bool _ok(List<double> Function(double) fn, double a, double b, List<List<int>> qc, double q, double tol, int n) {
  final m = 3 * (n + 1);
  final cs = [for (final comp in qc) [for (final v in comp) v * q]];
  for (var k = 0; k <= m; k++) {
    final x = -1 + 2 * k / m;
    final truth = fn((a + b) / 2 + (b - a) / 2 * x);
    for (var d = 0; d < 3; d++) {
      if ((chebValue(cs[d], x) - truth[d]).abs() > tol) return false;
    }
  }
  return true;
}
