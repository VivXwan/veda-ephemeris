// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Fixed stars: the catalogue built by tool/build_stars.py (Hipparcos
/// 2007 astrometry, epoch J1991.25) and their apparent places.
library;

import 'dart:math' as math;

import 'erfa.dart';
import 'reduce.dart';

/// Hipparcos catalogue epoch J1991.25 (TT).
const double hipparcosEpoch = 2448349.0625;

final class Star {
  const Star(this.hip, this.name, this.bayer, this.flamsteed, this.ra, this.dec, this.pmRa, this.pmDec, this.parallax,
      this.radialVelocity, this.magnitude);

  final int hip;
  final String name, bayer, flamsteed;

  /// Degrees, ICRS, epoch J1991.25.
  final double ra, dec;

  /// mas/yr; [pmRa] includes cos δ.
  final double pmRa, pmDec;

  /// mas.
  final double parallax;

  /// km/s.
  final double radialVelocity;
  final double magnitude;

  /// SE-style display name, e.g. `Spica,alVir`.
  String get label => '$name,${bayer.isNotEmpty ? bayer : flamsteed}';

  /// Barycentric position (AU) at TT [jd], from straight-line space motion.
  Vec3 barycentric(double jd) {
    const masToRad = das2r / 1000;
    const pcAu = 206264.806247;
    // Stars without a usable parallax are placed at 1 Mpc.
    final plx = parallax > 1e-3 ? parallax : 1e-3;
    final r = 1000 / plx * pcAu; // AU
    final a = ra * dd2r, d = dec * dd2r;
    final u = [math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)];
    final ea = [-math.sin(a), math.cos(a), 0.0];
    final ed = [-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)];
    // AU per Julian year: proper motions × distance, radial velocity in AU/yr.
    final kms = radialVelocity * 365.25 * 86400 / auKm;
    final years = (jd - hipparcosEpoch) / 365.25;
    return [
      for (var i = 0; i < 3; i++)
        r * u[i] + years * (r * (pmRa * masToRad * ea[i] + pmDec * masToRad * ed[i]) + kms * u[i]),
    ];
  }
}

final class StarCatalogue {
  StarCatalogue(this.stars) {
    for (final s in stars) {
      if (s.bayer.isNotEmpty) _byDesignation.putIfAbsent(_norm(s.bayer), () => s);
      if (s.flamsteed.isNotEmpty) _byDesignation.putIfAbsent(_norm(s.flamsteed), () => s);
      if (s.bayer.isNotEmpty) _byPlainBayer.putIfAbsent(_norm(s.bayer).replaceAll(RegExp(r'\d'), ''), () => s);
      if (s.name.isNotEmpty) _byName.putIfAbsent(_norm(s.name), () => s);
    }
  }

  final Map<String, Star> _byDesignation = {}, _byPlainBayer = {}, _byName = {};
  final Map<String, Star?> _found = {};

  /// Parses `assets/stars/stars.csv`.
  factory StarCatalogue.parse(String csv) {
    final out = <Star>[];
    for (final line in csv.split('\n')) {
      if (line.isEmpty || line.startsWith('#')) continue;
      final f = line.split(',');
      out.add(Star(int.parse(f[0]), f[1], f[2], f[3], double.parse(f[4]), double.parse(f[5]), double.parse(f[6]),
          double.parse(f[7]), double.parse(f[8]), double.parse(f[9]), double.parse(f[10])));
    }
    return StarCatalogue(out);
  }

  final List<Star> stars;

  static String _norm(String s) => s.toLowerCase().replaceAll(RegExp(r'[\s\-_]'), '');

  /// Finds a star by `name`, `,designation` or `name,designation`
  /// (Bayer like `alVir`, Flamsteed like `67Vir`); case and hyphens are
  /// ignored. The designation wins when both are given.
  Star? find(String query) => _found.putIfAbsent(query, () => _find(query));

  Star? _find(String query) {
    final q = query.trim();
    final comma = q.indexOf(',');
    final name = _norm(comma < 0 ? q : q.substring(0, comma));
    final desig = comma < 0 ? '' : _norm(q.substring(comma + 1));
    if (desig.isNotEmpty) {
      final d = _byDesignation[desig];
      if (d != null) return d;
      // "th1Eri" for a single star catalogued as "thEri", and vice versa.
      final p = _byPlainBayer[desig.replaceAll(RegExp(r'\d'), '')];
      if (p != null) return p;
    }
    if (name.isNotEmpty) return _byName[name];
    return null;
  }
}
