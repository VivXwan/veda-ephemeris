// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Fits formulas for the planets and the Moon to this package's JPL packs, in
/// five sets of 6,200 years, for places without any data file.
///
///     dart run tool/fit_series.dart fit SET BODY TERMS OUT_DIR     (SET 0 to 4)
///     dart run tool/fit_series.dart write OUT_DIR > lib/src/vj/series_table.dart
///
/// Planets: the elements of the osculating orbit (a, mean longitude,
/// e cos ϖ, e sin ϖ, sin i/2 cos Ω, sin i/2 sin Ω; ecliptic of J2000), about
/// the Sun up to Mars and about the solar system's barycentre from Jupiter
/// on, are polynomials in time plus periodic terms. The periods are found
/// one after another in the spectrum of what is left; each term's amplitude
/// is itself a polynomial. The Moon: longitude, latitude and distance on the
/// mean ecliptic of date, in the arguments of the lunar theory, then terms
/// found in the same way.
library;

import 'dart:convert';
import 'dart:io';
import 'dart:math' as math;
import 'dart:typed_data';

import 'package:veda_ephemeris/src/vj/erfa.dart';
import 'package:veda_ephemeris/src/vj/orbits.dart' show LunarArguments, lunarArguments;
import 'package:veda_ephemeris/src/vj/reduce.dart' show auKm;
import 'package:veda_ephemeris/src/vj/series.dart';
import 'package:veda_ephemeris/src/vje.dart';

const _as = 206264.80624709636;

late double seriesMid;

VjeStore openPacks() {
  final s = VjeStore();
  int pack(double jd) => ((jd - 2451545) / 36864).floor();
  for (var i = pack(seriesMid - seriesHalf); i <= math.min(149, pack(seriesMid + seriesHalf)); i++) {
    s.add(VjePack(File('packs/vje_${i < 0 ? 'm' : 'p'}${i.abs().toString().padLeft(3, '0')}.vje').readAsBytesSync()));
  }
  return s;
}

void fft(Float64List re, Float64List im) {
  final n = re.length;
  for (var i = 1, j = 0; i < n; i++) {
    var bit = n >> 1;
    for (; j & bit != 0; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) {
      final a = re[i], b = im[i];
      re[i] = re[j];
      im[i] = im[j];
      re[j] = a;
      im[j] = b;
    }
  }
  final c = Float64List(n ~/ 2), s = Float64List(n ~/ 2);
  for (var k = 0; k < n ~/ 2; k++) {
    c[k] = math.cos(2 * math.pi * k / n);
    s[k] = -math.sin(2 * math.pi * k / n);
  }
  for (var len = 2; len <= n; len <<= 1) {
    final h = len >> 1, step = n ~/ len;
    for (var i = 0; i < n; i += len) {
      for (var k = 0, w = 0; k < h; k++, w += step) {
        final p = i + k, q = p + h;
        final xr = re[q] * c[w] - im[q] * s[w], xi = re[q] * s[w] + im[q] * c[w];
        re[q] = re[p] - xr;
        im[q] = im[p] - xi;
        re[p] += xr;
        im[p] += xi;
      }
    }
  }
}

/// Least squares with several right sides, columns scaled to unit length.
List<Float64List> solve(List<Float64List> cols, List<Float64List> ys) {
  final n = cols.length, m = ys.first.length;
  double dotp(Float64List a, Float64List b) {
    var s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    var i = 0;
    for (; i + 3 < m; i += 4) {
      s0 += a[i] * b[i];
      s1 += a[i + 1] * b[i + 1];
      s2 += a[i + 2] * b[i + 2];
      s3 += a[i + 3] * b[i + 3];
    }
    for (; i < m; i++) {
      s0 += a[i] * b[i];
    }
    return s0 + s1 + s2 + s3;
  }

  final scale = [for (final c in cols) 1 / math.sqrt(dotp(c, c))];
  final l = [for (var i = 0; i < n; i++) Float64List(n)];
  for (var i = 0; i < n; i++) {
    for (var j = 0; j <= i; j++) {
      l[i][j] = dotp(cols[i], cols[j]) * scale[i] * scale[j] + (i == j ? 1e-11 : 0);
    }
  }
  for (var i = 0; i < n; i++) {
    final li = l[i];
    for (var j = 0; j <= i; j++) {
      final lj = l[j];
      var s = li[j];
      for (var k = 0; k < j; k++) {
        s -= li[k] * lj[k];
      }
      li[j] = i == j ? math.sqrt(math.max(s, 1e-14)) : s / lj[j];
    }
  }
  return [
    for (final y in ys)
      () {
        final x = Float64List(n);
        for (var i = 0; i < n; i++) {
          var s = dotp(cols[i], y) * scale[i];
          for (var k = 0; k < i; k++) {
            s -= l[i][k] * x[k];
          }
          x[i] = s / l[i][i];
        }
        for (var i = n - 1; i >= 0; i--) {
          var s = x[i];
          for (var k = i + 1; k < n; k++) {
            s -= l[k][i] * x[k];
          }
          x[i] = s / l[i][i];
        }
        for (var i = 0; i < n; i++) {
          x[i] *= scale[i];
        }
        return x;
      }()
  ];
}

typedef Term = (Float64List Function(Float64List taus), int);

Term steady(double w, int degree) => ((t) => Float64List.fromList([for (final x in t) w * x]), degree);

/// A fit in the making: variables over a uniform grid in τ (−1 … 1).
final class Fit {
  Fit(this.y, this.weight, this.polyDegree, this.sub) : n = y.first.length {
    final r = math.Random(7), stride = n ~/ sub;
    pick = Int32List.fromList([for (var i = 0; i < sub; i++) i * stride + r.nextInt(stride)]);
  }

  final List<Float64List> y;
  final List<double> weight;
  final int polyDegree, sub, n;
  late final Int32List pick;

  /// Known terms: the phases (radians) at the given τ, and the degree.
  final List<Term> terms = [];
  late List<Float64List> x;

  double tau(int i) => 2 * i / (n - 1) - 1;

  List<Float64List> columns(List<Term> ts, Float64List taus, {bool poly = true}) {
    final m = taus.length, out = <Float64List>[];
    void add(Float64List base, int degree) {
      out.add(base);
      Float64List prev = base, cur = base;
      for (var d = 1; d <= degree; d++) {
        final next = Float64List(m);
        for (var i = 0; i < m; i++) {
          next[i] = d == 1 ? taus[i] * base[i] : 2 * taus[i] * cur[i] - prev[i];
        }
        out.add(next);
        prev = cur;
        cur = next;
      }
    }

    if (poly) add(Float64List(m)..fillRange(0, m, 1), polyDegree);
    for (final (phase, degree) in ts) {
      final c = Float64List(m), s = Float64List(m);
      final p = phase(taus);
      for (var i = 0; i < m; i++) {
        c[i] = math.cos(p[i]);
        s[i] = math.sin(p[i]);
      }
      add(c, degree);
      add(s, degree);
    }
    return out;
  }

  void refit() {
    final taus = Float64List.fromList([for (final i in pick) tau(i)]);
    x = solve(columns(terms, taus), [
      for (final v in y) Float64List.fromList([for (final i in pick) v[i]])
    ]);
  }

  /// What the terms leave of every variable, over the whole grid.
  List<Float64List> residual() {
    final out = [for (final v in y) Float64List.fromList(v)];
    const block = 8192;
    for (var o = 0; o < n; o += block) {
      final m = math.min(block, n - o);
      final cols = columns(terms, Float64List.fromList([for (var i = 0; i < m; i++) tau(o + i)]));
      for (var v = 0; v < y.length; v++) {
        final r = out[v], c = x[v];
        for (var k = 0; k < cols.length; k++) {
          final ck = c[k], col = cols[k];
          for (var i = 0; i < m; i++) {
            r[o + i] -= ck * col[i];
          }
        }
      }
    }
    return out;
  }

  /// The [count] strongest new periods in [r], as phases per unit of τ.
  List<double> peaks(List<Float64List> r, int count, List<double> known) {
    final p = Float64List(n ~/ 2);
    for (var v = 0; v < r.length; v++) {
      final re = Float64List(n), im = Float64List(n);
      for (var i = 0; i < n; i++) {
        re[i] = r[v][i] * weight[v] * (0.5 - 0.5 * math.cos(2 * math.pi * i / n));
      }
      fft(re, im);
      for (var k = 0; k < p.length; k++) {
        p[k] += re[k] * re[k] + im[k] * im[k];
      }
    }
    final found = <double>[];
    final order = [for (var k = 3; k < p.length - 1; k++) if (p[k] > p[k - 1] && p[k] >= p[k + 1]) k]
      ..sort((a, b) => p[b].compareTo(p[a]));
    for (final k in order) {
      final a = math.log(p[k - 1]), b = math.log(p[k]), c = math.log(p[k + 1]);
      final f = k + 0.5 * (a - c) / (a - 2 * b + c); // cycles over the span
      final w = math.pi * f * (n - 1) / n;
      if ([...known, ...found].any((q) => (q - w).abs() < 2.2 * math.pi)) continue;
      found.add(w);
      if (found.length == count) break;
    }
    return found;
  }
}

Map<String, dynamic> _dump(Fit f, List<Map<String, dynamic>> terms) => {'poly': f.polyDegree, 'terms': terms, 'x': f.x};

void fitPlanet(int body, int keep, String out) {
  // The slow 2 : 1 and 3 : 2 near-resonances of the outermost planets turn once
  // in 4,200 years and more: their traces go into the amplitudes.
  final degree = switch (body) { 7 || 8 || 9 => 6, 5 || 6 => 4, _ => 2 };
  final store = openPacks();
  const n = 1 << 18;
  final names = {2: VjeBody.mercury, 3: VjeBody.venus, 14: VjeBody.emb, 4: VjeBody.mars, 5: VjeBody.jupiter, 6: VjeBody.saturn, 7: VjeBody.uranus, 8: VjeBody.neptune, 9: VjeBody.pluto};
  final y = [for (var v = 0; v < 6; v++) Float64List(n)];
  final toEcl = seriesFrame;
  final inner = seriesAboutSun(body);
  double? last;
  final rate = math.sqrt(seriesGm(body) / math.pow(seriesAxis[body]!, 3));
  for (var i = 0; i < n; i++) {
    final jd = seriesMid + seriesHalf * (2 * i / (n - 1) - 1);
    final s = store.state(names[body]!, jd);
    final sun = inner ? store.state(VjeBody.sun, jd) : null;
    final e = elementsOf(mxv(toEcl, [for (var k = 0; k < 3; k++) (s.pos[k] - (sun?.pos[k] ?? 0)) / auKm]),
        mxv(toEcl, [for (var k = 0; k < 3; k++) (s.vel[k] - (sun?.vel[k] ?? 0)) / auKm]), seriesGm(body));
    var l = e[1] - rate * (jd - seriesMid);
    l = last == null ? l % (2 * math.pi) : last + ((l - last + math.pi) % (2 * math.pi) - math.pi);
    last = l;
    y[0][i] = e[0] / seriesAxis[body]!;
    y[1][i] = l;
    for (var v = 2; v < 6; v++) {
      y[v][i] = e[v];
    }
  }
  final f = Fit(y, const [1, 1, 2, 2, 2, 2], degree > 2 ? 10 : 7, 1 << 15);
  final freq = <double>[];
  f.refit();
  while (freq.length < keep) {
    final r = f.residual();
    final add = f.peaks(r, math.min(keep - freq.length, math.max(8, freq.length ~/ 3)), freq);
    freq.addAll(add);
    f.terms.addAll([for (final w in add) steady(w, degree)]);
    f.refit();
  }
  final r = f.residual();
  stderr.writeln('$body: ${freq.length} terms, residual rms/max (″) '
      '${[for (var v = 0; v < 6; v++) () {
          var s = 0.0, m = 0.0;
          for (var i = 0; i < n; i++) {
            s += r[v][i] * r[v][i];
            m = math.max(m, r[v][i].abs());
          }
          return '${(math.sqrt(s / n) * _as).toStringAsFixed(3)}/${(m * _as).toStringAsFixed(2)}';
        }()].join('  ')}');
  File(out).writeAsStringSync(jsonEncode(_dump(f, [for (final w in freq) {'w': w, 'deg': degree}])));
}

void fitMoon(int extra, String out) {
  final store = openPacks();
  const n = 1 << 20;
  final y = [for (var v = 0; v < 3; v++) Float64List(n)];
  for (var i = 0; i < n; i++) {
    final jd = seriesMid + seriesHalf * (2 * i / (n - 1) - 1), ep = julianEpoch(jd);
    final p = mxv(mxm(rx(ltpObliquity(ep)), ltpb(ep)), store.state(VjeBody.moon, jd).pos), r = mod(p);
    y[0][i] = ((math.atan2(p[1], p[0]) - lunarArguments(jd).lp * dd2r + math.pi) % (2 * math.pi)) - math.pi;
    y[1][i] = math.asin(p[2] / r);
    y[2][i] = r / seriesMoonAxis;
  }
  stderr.writeln('moon sampled');
  // The five arguments at a list of moments, kept for the next term.
  Float64List? seen;
  late List<Float64List> args;
  Term lunar((int, int, int, int) c, int degree) => ((taus) {
        if (!identical(seen, taus)) {
          final a = [for (final t in taus) lunarArguments(seriesMid + seriesHalf * t)];
          args = [
            for (final g in <double Function(LunarArguments)>[(x) => x.d, (x) => x.m, (x) => x.mp, (x) => x.f])
              Float64List.fromList([for (final x in a) g(x) * dd2r])
          ];
          seen = taus;
        }
        return Float64List.fromList([
          for (var i = 0; i < taus.length; i++) c.$1 * args[0][i] + c.$2 * args[1][i] + c.$3 * args[2][i] + c.$4 * args[3][i]
        ]);
      }, degree);
  final cand = [
    for (var i = 0; i <= 8; i++)
      for (var j = -3; j <= 3; j++)
        for (var k = -6; k <= 6; k++)
          for (var l = -4; l <= 4; l++)
            if (i / 2 + j.abs() + k.abs() + l.abs() <= 6 && [i, j, k, l].firstWhere((x) => x != 0, orElse: () => 0) > 0) (i, j, k, l),
  ];
  void report(String what, List<Float64List> r) => stderr.writeln('$what: rms/max (″) ${[for (var v = 0; v < 3; v++) () {
          var s = 0.0;
          for (final x in r[v]) {
            s += x * x;
          }
          return '${(math.sqrt(s / n) * _as).toStringAsFixed(3)}/${(r[v].fold(0.0, (m, x) => math.max(m, x.abs())) * _as).toStringAsFixed(2)}';
        }()].join('  ')}');

  /// Every candidate's strength in [data], by a fit of constant amplitudes.
  Map<(int, int, int, int), double> strengths(List<Float64List> data) {
    final g = Fit(data, const [1, 1, 1], 6, 16000)..terms.addAll([for (final c in cand) lunar(c, 0)]);
    g.refit();
    return {
      for (var c = 0; c < cand.length; c++)
        cand[c]: [for (var v = 0; v < 3; v++) math.sqrt(math.pow(g.x[v][7 + 2 * c], 2) + math.pow(g.x[v][8 + 2 * c], 2))].reduce(math.max) * _as
    };
  }

  // Lunar terms in rounds, each on a cleaner remainder: strong ones, whose
  // size changes with the Earth's orbit, down to weak ones; then the pulls of
  // the planets by their periods; then the lunar terms these had hidden.
  int degree(double a) => a > 60 ? 4 : (a > 6 ? 2 : (a > 1 ? 1 : 0));
  final kept = <(int, int, int, int)>[], lunarDegree = <(int, int, int, int), int>{};
  final freq = <double>[];
  final f = Fit(y, const [1, 1, 1], 6, 32768);
  var r = y;
  void again(String what) {
    f.terms
      ..clear()
      ..addAll([for (final c in kept) lunar(c, lunarDegree[c]!)])
      ..addAll([for (final w in freq) steady(w, 1)]);
    f.refit();
    r = f.residual();
    report(what, r);
  }

  void lunarTerms(double limit) {
    final a = strengths(r);
    for (final c in cand) {
      if (a[c]! < limit) continue;
      if (lunarDegree.containsKey(c)) {
        lunarDegree[c] = math.min(4, lunarDegree[c]! + 1);
      } else {
        kept.add(c);
        lunarDegree[c] = degree(a[c]!);
      }
    }
    again('${kept.length} lunar terms over $limit″');
  }

  void more(int count) {
    freq.addAll(f.peaks(r, count, freq));
    again('${freq.length} found terms');
  }

  for (final limit in const [20.0, 2.0, 0.6]) {
    lunarTerms(limit);
  }
  more(60);
  lunarTerms(0.07);
  more(extra - 60);
  File(out).writeAsStringSync(jsonEncode(_dump(f, [
    for (final (i, j, k, l) in kept) {'a': [i, j, k, l], 'deg': lunarDegree[(i, j, k, l)]},
    for (final w in freq) {'w': w, 'deg': 1},
  ])));
}

/// Packs the fitted numbers into lib/src/vj/series_table.dart.
void write(String dir) {
  final out = StringBuffer('''
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Formulas of the planets and the Moon, fitted to this package's JPL data.
/// Generated by tool/fit_series.dart; do not edit.
library;

/// By set, then by body number (14: the Earth-Moon barycentre); see series.dart.
const List<Map<int, String>> seriesTables = [
''');
  for (var set = 0; set < seriesMids.length; set++) {
   out.write('  {\n');
   for (final b in [1, 2, 3, 14, 4, 5, 6, 7, 8, 9]) {
    final j = jsonDecode(File('$dir/${set}_$b.json').readAsStringSync()) as Map<String, dynamic>;
    final bytes = <int>[];
    void put(int v) {
      var z = v >= 0 ? v * 2 : -v * 2 - 1;
      while (z >= 128) {
        bytes.add(z % 128 + 128);
        z ~/= 128;
      }
      bytes.add(z);
    }

    final terms = (j['terms'] as List).cast<Map<String, dynamic>>();
    put(j['poly'] as int);
    put(terms.length);
    for (final t in terms) {
      put(t['deg'] as int);
      final a = t['a'] as List?;
      if (a != null) {
        put(0);
        a.cast<int>().forEach(put);
      } else {
        put(1);
        put(((t['w'] as num) * seriesRateScale).round());
      }
    }
    for (final v in j['x'] as List) {
      for (final c in v as List) {
        put(((c as num) / seriesQuantum).round());
      }
    }
    out.write('  $b:\n');
    final text = base64.encode(bytes);
    for (var o = 0; o < text.length; o += 120) {
      out.write("      '${text.substring(o, math.min(o + 120, text.length))}'\n");
    }
    out.write('      ,\n');
   }
   out.write('  },\n');
  }
  out.write('];\n');
  stdout.write(out);
}

void main(List<String> a) {
  if (a.length == 5 && a[0] == 'fit') {
    seriesMid = seriesMids[int.parse(a[1])];
    final body = int.parse(a[2]), out = '${a[4]}/${a[1]}_$body.json';
    body == 1 ? fitMoon(int.parse(a[3]), out) : fitPlanet(body, int.parse(a[3]), out);
  } else if (a.length == 2 && a[0] == 'write') {
    write(a[1]);
  } else {
    stderr.writeln('usage: fit SET BODY TERMS DIR | write DIR');
    exitCode = 2;
  }
}
