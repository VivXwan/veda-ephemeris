// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Reader for JPL planetary ephemerides in NAIF SPK (DAF) form, as
/// published at ssd.jpl.nasa.gov (de44x.bsp).
///
/// Format references (NAIF "Required Reading", public): DAF (Double
/// precision Array File) for the container, SPK segment types 2 and 3
/// (Chebyshev position, and position + velocity) for the data.
///
/// Tool-side only: the JPL files are read when building packs and never shipped.
library;

import 'dart:io';
import 'dart:math' as math;
import 'dart:typed_data';

/// Seconds of TDB per day.
const double secondsPerDay = 86400.0;

/// JD of J2000.0 (TDB), the SPK epoch origin.
const double j2000 = 2451545.0;

/// NAIF body codes used by the planetary ephemerides.
abstract final class Naif {
  static const int ssb = 0;
  static const int mercuryBary = 1;
  static const int venusBary = 2;
  static const int emb = 3;
  static const int marsBary = 4;
  static const int jupiterBary = 5;
  static const int saturnBary = 6;
  static const int uranusBary = 7;
  static const int neptuneBary = 8;
  static const int plutoBary = 9;
  static const int sun = 10;
  static const int moon = 301;
  static const int earth = 399;
  static const int mercury = 199;
  static const int venus = 299;

  /// TT − TDB in seconds as the x component (JPL README, DE430 onward).
  static const int ttMinusTdb = 1000000001;
  static const int ttMinusTdbCenter = 1000000000;
}

/// One SPK segment summary.
final class SpkSegment {
  SpkSegment(this.startEt, this.endEt, this.target, this.center, this.frame, this.type, this.startAddr,
      this.endAddr, this.name);

  /// TDB seconds past J2000.
  final double startEt, endEt;
  final int target, center, frame, type;

  /// 1-based double-word addresses in the file.
  final int startAddr, endAddr;
  final String name;

  double get startJd => j2000 + startEt / secondsPerDay;
  double get endJd => j2000 + endEt / secondsPerDay;

  @override
  String toString() => 'SpkSegment($target wrt $center, type $type, frame $frame, '
      'JD ${startJd.toStringAsFixed(1)}..${endJd.toStringAsFixed(1)}, "$name")';
}

/// The Chebyshev directory of a type 2/3 segment.
final class _Directory {
  _Directory(this.init, this.intlen, this.rsize, this.n);

  final double init, intlen;
  final int rsize, n;
}

final class SpkFile {
  SpkFile._(this._raf, this._little, this.segments);

  /// Opens a DAF/SPK file and reads its segment summaries.
  static SpkFile open(String path) {
    final raf = File(path).openSync();
    final rec = _read(raf, 0, 1024);
    final id = String.fromCharCodes(rec.sublist(0, 8));
    if (!id.startsWith('DAF/SPK')) throw FormatException('not an SPK file: "$id"', path);
    final fmt = String.fromCharCodes(rec.sublist(88, 96));
    final little = fmt.startsWith('LTL-IEEE');
    if (!little && !fmt.startsWith('BIG-IEEE')) throw FormatException('unknown binary format "$fmt"', path);
    final bd = ByteData.sublistView(rec);
    final e = little ? Endian.little : Endian.big;
    final nd = bd.getInt32(8, e), ni = bd.getInt32(12, e);
    if (nd != 2 || ni != 6) throw FormatException('unexpected ND/NI $nd/$ni', path);
    var next = bd.getInt32(76, e); // FWARD
    final segs = <SpkSegment>[];
    const ss = 5; // ND + (NI + 1) ~/ 2 doubles per summary
    while (next > 0) {
      final sr = ByteData.sublistView(_read(raf, (next - 1) * 1024, 1024));
      final nr = _read(raf, next * 1024, 1024); // the name record follows
      final nsum = sr.getFloat64(16, e).round();
      for (var i = 0; i < nsum; i++) {
        final o = 24 + i * ss * 8;
        final ints = [for (var k = 0; k < 6; k++) sr.getInt32(o + 16 + 4 * k, e)];
        final name = String.fromCharCodes(nr.sublist(i * ss * 8, (i + 1) * ss * 8)).trimRight();
        segs.add(SpkSegment(sr.getFloat64(o, e), sr.getFloat64(o + 8, e), ints[0], ints[1], ints[2], ints[3],
            ints[4], ints[5], name));
      }
      next = sr.getFloat64(0, e).round();
    }
    return SpkFile._(raf, little, segs);
  }

  static Uint8List _read(RandomAccessFile raf, int offset, int length) {
    raf.setPositionSync(offset);
    return raf.readSync(length);
  }

  final RandomAccessFile _raf;
  final bool _little;
  final List<SpkSegment> segments;
  final Map<SpkSegment, _Directory> _dirs = {};
  final Map<SpkSegment, (int, Float64List)> _last = {};
  final Map<(int, int), List<SpkSegment>> _byPair = {};

  void close() => _raf.closeSync();

  Endian get _e => _little ? Endian.little : Endian.big;

  Float64List _doubles(int addr, int count) {
    final b = _read(_raf, (addr - 1) * 8, count * 8);
    final bd = ByteData.sublistView(b);
    return Float64List.fromList([for (var i = 0; i < count; i++) bd.getFloat64(8 * i, _e)]);
  }

  _Directory _dir(SpkSegment s) => _dirs.putIfAbsent(s, () {
        final d = _doubles(s.endAddr - 3, 4);
        return _Directory(d[0], d[1], d[2].round(), d[3].round());
      });

  /// The segments for [target] relative to [center], in time order.
  List<SpkSegment> find(int target, int center) => _byPair.putIfAbsent(
      (target, center),
      () => segments.where((s) => s.target == target && s.center == center).toList()
        ..sort((a, b) => a.startEt.compareTo(b.startEt)));

  /// Number of Chebyshev records, record length (days) and polynomial
  /// degree of a type 2/3 segment.
  ({int records, double days, int degree}) layout(SpkSegment s) {
    final d = _dir(s);
    final comps = s.type == 2 ? 3 : 6;
    return (records: d.n, days: d.intlen / secondsPerDay, degree: (d.rsize - 2) ~/ comps - 1);
  }

  /// Raw record [i] of a type 2/3 segment: [mid, radius, coefficients…].
  Float64List record(SpkSegment s, int i) {
    final d = _dir(s);
    return _doubles(s.startAddr + i * d.rsize, d.rsize);
  }

  /// Position (km) and velocity (km/day) of [s]'s target relative to its
  /// centre at TDB Julian day [jd].
  ({List<double> pos, List<double> vel}) state(SpkSegment s, double jd) {
    if (s.type != 2 && s.type != 3) throw UnsupportedError('SPK type ${s.type}');
    final d = _dir(s);
    final et = (jd - j2000) * secondsPerDay;
    var i = ((et - d.init) / d.intlen).floor();
    if (i < 0) i = 0;
    if (i >= d.n) i = d.n - 1;
    final cached = _last[s];
    final Float64List r;
    if (cached != null && cached.$1 == i) {
      r = cached.$2;
    } else {
      r = record(s, i);
      _last[s] = (i, r);
    }
    final mid = r[0], radius = r[1];
    final x = (et - mid) / radius;
    final comps = s.type == 2 ? 3 : 6;
    final ncoef = (d.rsize - 2) ~/ comps;
    final pos = List<double>.filled(3, 0), vel = List<double>.filled(3, 0);
    for (var c = 0; c < 3; c++) {
      final (p, v) = chebyshev(r, 2 + c * ncoef, ncoef, x);
      pos[c] = p;
      vel[c] = v / radius * secondsPerDay;
    }
    if (s.type == 3) {
      for (var c = 0; c < 3; c++) {
        vel[c] = chebyshev(r, 2 + (3 + c) * ncoef, ncoef, x).$1 * secondsPerDay;
      }
    }
    return (pos: pos, vel: vel);
  }

  /// State of [target] wrt [center] at [jd], picking the covering segment.
  ({List<double> pos, List<double> vel}) stateOf(int target, int center, double jd) {
    final et = (jd - j2000) * secondsPerDay;
    for (final s in find(target, center)) {
      if (et >= s.startEt && et <= s.endEt) return state(s, jd);
    }
    throw RangeError('no segment for $target wrt $center at JD $jd');
  }
}

/// Value and derivative (per unit x) of a Chebyshev series sum c_k T_k(x).
(double, double) chebyshev(List<double> c, int offset, int n, double x) {
  // Clenshaw for the value; derivative via T'_k recurrence on U.
  var t0 = 1.0, t1 = x, d0 = 0.0, d1 = 1.0;
  var v = c[offset] + (n > 1 ? c[offset + 1] * x : 0.0);
  var dv = n > 1 ? c[offset + 1] : 0.0;
  for (var k = 2; k < n; k++) {
    final t2 = 2 * x * t1 - t0;
    final d2 = 2 * t1 + 2 * x * d1 - d0;
    v += c[offset + k] * t2;
    dv += c[offset + k] * d2;
    t0 = t1;
    t1 = t2;
    d0 = d1;
    d1 = d2;
  }
  return (v, dv);
}

/// Euclidean norm.
double norm(List<double> v) => math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);

/// Angle between two vectors, full precision at small angles.
double angle(List<double> a, List<double> b) {
  final c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  return math.atan2(norm(c), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
}
