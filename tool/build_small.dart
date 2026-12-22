// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Builds the packs of small bodies: Ceres, Pallas, Juno and Vesta from
/// JPL's sb441-n16 kernel (8001 BC – AD 9000), Chiron and Pholus from JPL
/// Horizons (1600–2500) and, beyond, from our own integration.
///
///     dart run tool/build_small.dart OUT_DIR [bundled | main I | chiron | pholus]
///
/// `bundled` makes the pack that ships with the package, over the same time
/// as the bundled planets. Sources, in .ephe-src/small: sb441-n16.bsp,
/// chiron.bsp and pholus.bsp (docs/DATA_SOURCES.md); the integration needs
/// the full set of planet packs in .ephe-src/vje-full.
library;

import 'dart:io';
import 'dart:math' as math;
import 'dart:typed_data';

import 'package:veda_ephemeris/src/spk.dart' show SpkKernel;
import 'package:veda_ephemeris/src/vje.dart';

import 'build_vje.dart' show epoch, packBodies, packDays;
import 'integrate.dart';
import 'spk.dart';

const _dir = '.ephe-src/small';

/// 0.0004″ at the least distance from the Earth, in km.
double _tol(double minAu) => minAu * 149597870.7 * 0.0004 / 206264.806;

/// (code, segment days, base degree, tolerance km).
final _specs = <int, (int, double, int, double)>{
  11: (11, 256, 7, _tol(7.4)),
  12: (12, 256, 7, _tol(7.6)),
  13: (13, 512, 18, _tol(1.58)),
  14: (14, 512, 20, _tol(1.2)),
  15: (15, 512, 22, _tol(0.98)),
  16: (16, 512, 20, _tol(1.1)),
};

/// Spans of the two Centaurs. Chiron met Saturn closely in AD 720 and will
/// do so again; Pholus is thrown off course by one of its encounters after AD
/// 5300. Beyond these years their places are not known to a degree.
const _centaurs = {'chiron': (11, 1967602.0, 3419438.0), 'pholus': (12, 640648.5, 3557465.0)};

/// The longest run of whole segments inside a span, on the common grid.
(double, double) _grid(double a, double b, [double days = 1024]) =>
    (epoch + ((a - epoch) / days).ceil() * days, epoch + ((b - epoch) / days).floor() * days);

final _de441 = SpkFile.open('.ephe-src/jpl/de441.bsp');

SpkKernel _open(String name) {
  final f = File('$_dir/$name.bsp').openSync();
  return SpkKernel.reader((o, n) {
    f.setPositionSync(o);
    return Uint8List.fromList(f.readSync(n));
  });
}

typedef _State = ({List<double> pos, List<double> vel});

/// Barycentric states of a kernel's body whose centre is the Sun.
_State Function(double) _heliocentric(SpkKernel k, int target) => (t) {
      final r = k.state(k.find(target, t)!, t), s = _de441.stateOf(Naif.sun, Naif.ssb, t);
      return (pos: [for (var i = 0; i < 3; i++) r.pos[i] + s.pos[i]], vel: [for (var i = 0; i < 3; i++) r.vel[i] + s.vel[i]]);
    };

VjeStore _planets(double a, double b) {
  final s = VjeStore();
  for (final f in Directory('.ephe-src/vje-full').listSync().whereType<File>()) {
    final m = RegExp(r'vje_([mp])(\d+)\.vje$').firstMatch(f.path);
    if (m == null) continue;
    final start = epoch + int.parse(m[2]!) * (m[1] == 'm' ? -1 : 1) * packDays;
    if (start < b + 200 && start + packDays > a - 200) s.add(VjePack(f.readAsBytesSync()));
  }
  return s;
}

List<double> Function(double) _centaur(String name, double a, double b) {
  final (_, from, to) = _centaurs[name]!;
  final k = _open(name), state = _heliocentric(k, k.spans.first.target), r = k.range(k.spans.first.target)!;
  final t0 = r.start + 1, t1 = r.end - 1;
  Orbit? before, after;
  if (a < t0) {
    final s = state(t0);
    before = integrate(_planets(from, t0), s.pos, s.vel, t0, math.max(from, a) - 64, step: 16);
  }
  if (b > t1) {
    final s = state(t1);
    after = integrate(_planets(t1, to), s.pos, s.vel, t1, math.min(to, b) + 64, step: 16);
  }
  return (t) => t < t0 ? before!.position(t) : (t > t1 ? after!.position(t) : state(t).pos);
}

void main(List<String> args) {
  final out = Directory(args[0])..createSync(recursive: true);
  void write(String name, List<int> codes, List<double> Function(double) Function(int) motion, double a, double b) {
    final bytes = packBodies([for (final c in codes) _specs[c]!], motion, a, b, source: 441);
    File('${out.path}/$name').writeAsBytesSync(bytes);
    stdout.writeln('$name: JD $a..$b ${(bytes.length / 1024).toStringAsFixed(0)} KB');
  }

  List<double> Function(double) belt(int code) {
    final k = _open('sb441-n16'), target = 2000001 + code - 13;
    return (t) => _heliocentric(k, target)(t).pos;
  }

  switch (args[1]) {
    case 'bundled':
      const a = epoch - 2 * packDays, b = epoch + 4 * packDays;
      write('small_bundled.vje', _specs.keys.toList(), (c) => c == 11 ? _centaur('chiron', a, b) : c == 12 ? _centaur('pholus', a, b) : belt(c), a, b);
    case 'main':
      // Spans of ten planet packs, some 1,009 years.
      final i = int.parse(args[2]), k = _open('sb441-n16').range(2000001)!;
      final (first, last) = _grid(k.start + 1, k.end - 1);
      final a = math.max(first, epoch + 10 * i * packDays), b = math.min(last, epoch + 10 * (i + 1) * packDays);
      if (b <= a) throw ArgumentError('no data in span $i');
      write('small_main_${i < 0 ? 'm' : 'p'}${i.abs().toString().padLeft(2, '0')}.vje', [13, 14, 15, 16], belt, a, b);
    case final name:
      final (code, from, to) = _centaurs[name]!;
      final (a, b) = _grid(from, to);
      write('small_$name.vje', [code], (_) => _centaur(name, a, b), a, b);
  }
}
