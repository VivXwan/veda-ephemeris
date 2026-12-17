// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
// Expected values from ERFA's own test suite (t_erfa_c.c, BSD-3).
import 'package:flutter_test/flutter_test.dart';
import 'package:veda_ephemeris/src/vj/erfa.dart';

void main() {
  test('nut00a', () {
    final (dpsi, deps) = nut00a(2400000.5 + 53736.0);
    expect(dpsi, closeTo(-0.9630909107115518431e-5, 1e-13));
    expect(deps, closeTo(0.4063239174001678710e-4, 1e-13));
  });

  test('nut00b', () {
    final (dpsi, deps) = nut00b(2400000.5 + 53736.0);
    expect(dpsi, closeTo(-0.9632552291148362783e-5, 1e-13));
    expect(deps, closeTo(0.4063197106621159367e-4, 1e-13));
  });

  test('dtdb (geocentre; ERFA test includes ~2 µs of topocentric terms)', () {
    expect(dtdb(2448939.5 + 0.123), closeTo(-0.1280368005936998991e-2, 5e-6));
  });

  test('dtdbFast stays within 60 µs of the full series (1800–2400)', () {
    for (var jd = 2378496.5; jd < 2597641.5; jd += 37.3) {
      expect((dtdbFast(jd) - dtdb(jd)).abs(), lessThan(60e-6));
    }
  });

  test('long-term precession', () {
    final veq = ltpequ(-2500.0);
    expect(veq[0], closeTo(-0.3586652560237326659, 1e-14));
    expect(veq[1], closeTo(-0.1996978910771128475, 1e-14));
    expect(veq[2], closeTo(0.9118552442250819624, 1e-14));
    final vec = ltpecl(-1500.0);
    expect(vec[0], closeTo(0.4768625676477096525e-3, 1e-14));
    expect(vec[1], closeTo(-0.4052259533091875112, 1e-14));
    expect(vec[2], closeTo(0.9142164401096448012, 1e-14));
    final r = ltpb(1666.666);
    const want = [
      [0.9967044167723271851, 0.7437794731203340345e-1, 0.3237632684841625547e-1],
      [-0.7437795663437177152e-1, 0.9972293947500013666, -0.1205741865911243235e-2],
      [-0.3237630543224664992e-1, -0.1206316791076485295e-2, 0.9994750220222438819],
    ];
    for (var i = 0; i < 3; i++) {
      for (var j = 0; j < 3; j++) {
        expect(r[i][j], closeTo(want[i][j], 1e-14));
      }
    }
  });

  test('Earth rotation and sidereal time', () {
    expect(era00(2400000.5 + 54388.0), closeTo(0.4022837240028158102, 1e-12));
    expect(gmst06(2400000.5 + 53736.0, 2400000.5 + 53736.0), closeTo(1.754174971870091203, 1e-12));
    expect(eect00(2400000.5 + 53736.0), closeTo(0.2046085004885125264e-8, 1e-20));
  });

  test('aberration and deflection', () {
    final p = ab([-0.76321968546737951, -0.60869453983060384, -0.21676408580639883],
        [2.1044018893653786e-5, -8.9108923304429319e-5, -3.8633714797716569e-5], 0.99980921395708788, 0.99999999506209258);
    expect(p[0], closeTo(-0.7631631094219556269, 1e-12));
    expect(p[1], closeTo(-0.6087553082505590832, 1e-12));
    expect(p[2], closeTo(-0.2167926269368471279, 1e-12));
    const q = [-0.763276255, -0.608633767, -0.216735543];
    final l = ld(0.00028574, q, q, [0.76700421, 0.605629598, 0.211937094], 8.91276983, 3e-10);
    expect(l[0], closeTo(-0.7632762548968159627, 1e-12));
    expect(l[1], closeTo(-0.6086337670823762701, 1e-12));
    expect(l[2], closeTo(-0.2167355431320546947, 1e-12));
    final s = ldsun(q, [-0.973644023, -0.20925523, -0.0907169552], 0.999809214);
    expect(s[0], closeTo(-0.7632762580731413169, 1e-12));
    expect(s[1], closeTo(-0.6086337635262647900, 1e-12));
    expect(s[2], closeTo(-0.2167355419322321302, 1e-12));
  });

  test('gd2gce', () {
    final x = gd2gce(6378136.0, 0.0033528, 3.1, -0.5, 2500.0);
    expect(x[0], closeTo(-5598999.6665116328, 1e-7));
    expect(x[1], closeTo(233011.6351463057189, 1e-7));
    expect(x[2], closeTo(-3040909.0517314132, 1e-7));
  });
}
