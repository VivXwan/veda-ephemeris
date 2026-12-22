// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Sidereal modes: an ayanamsa value at an epoch, carried by precession
/// (the "traditional algorithm": the vernal point's motion measured on the
/// ecliptic of the epoch), using the Vondrák 2011 equator and ecliptic.
library;

import 'dart:math' as math;

import 'deltat.dart' show deltaTDays;
import 'erfa.dart';

/// Precession in longitude from [t0] to [t] (TT JD), degrees, measured on
/// the ecliptic of [t0] (positive: the vernal point moves westward).
double precessionOnEclipticOf(double t0, double t) {
  final e0 = julianEpoch(t0), e = julianEpoch(t);
  final q0 = ltpequ(e0), p0 = ltpecl(e0);
  final x0 = unit(cross(q0, p0));
  final y0 = cross(p0, x0);
  final eqx = unit(cross(ltpequ(e), ltpecl(e)));
  return -math.atan2(dot(eqx, y0), dot(eqx, x0)) * 180 / math.pi;
}

/// A mode defined by its value [ayanamsa0] (degrees) at [t0] (TT JD).
final class EpochAyanamsa {
  const EpochAyanamsa(this.t0, this.ayanamsa0);

  final double t0, ayanamsa0;

  double at(double jdTt) => ayanamsa0 + precessionOnEclipticOf(t0, jdTt);
}

double _dms(int d, int m, double s) => d + m / 60 + s / 3600;

/// J1900.0 (TT).
const double _j1900 = 2415020.0;

double _fromUt(double jdUt) => jdUt + deltaTDays(jdUt);
final double _kaliSurya = _fromUt(1903396.8128654), _kaliAryabhata = _fromUt(1903396.7895321);

/// Epoch-defined sidereal modes, by Swiss Ephemeris mode number.
///
/// Each mode is defined by its ayanamsa at an epoch: Lahiri after the Indian
/// Astronomical Ephemeris (1985), Krishnamurti after G. Dawson, Hipparchus
/// after Mercier; Raman, Djwhal Khul, Yukteshwar and J.N. Bhasin by their
/// values at J1900.0; J2000, J1900 and B1950 by zero at that epoch.
final Map<int, EpochAyanamsa> epochModes = {
  0: const EpochAyanamsa(2433282.5, 24 + 2 / 60 + 31.36 / 3600), // Fagan/Bradley, 1 Jan 1950
  // Lahiri: 23°15′00.658″ is the true (apparent) value on 21 Mar 1956 0h
  // TT; the mode carries the mean value (nutation in longitude removed).
  1: EpochAyanamsa(2435553.5, _dms(23, 15, 0.658) - nutation(2435553.5).$1 / dd2r),
  2: const EpochAyanamsa(1721057.5, 0), // DeLuce: zero on 1 Jan 1 BCE (Julian)
  3: const EpochAyanamsa(_j1900, 21.014210012518), // Raman
  4: EpochAyanamsa(_j1900, _dms(18, 39, 39.46)), // Usha-Shashi
  5: const EpochAyanamsa(_j1900, 22.363889), // Krishnamurti
  6: const EpochAyanamsa(_j1900, 26.9630976), // Djwhal Khul
  7: const EpochAyanamsa(_j1900, 21.082222), // Yukteshwar
  8: const EpochAyanamsa(_j1900, 21.365556), // J.N. Bhasin
  // Babylonian: Kugler's three, Huber 1958, eta Piscium after Mercier 1977;
  // Britton 2010.
  9: EpochAyanamsa(aldebaranEpoch, -_dms(5, 40, 0)),
  10: EpochAyanamsa(aldebaranEpoch, -_dms(4, 16, 0)),
  11: EpochAyanamsa(aldebaranEpoch, -_dms(3, 25, 0)),
  12: EpochAyanamsa(aldebaranEpoch, -_dms(4, 28, 0)),
  13: EpochAyanamsa(1673940.5, -_dms(5, 4, 46)), // 1 Jan 130 BCE
  38: const EpochAyanamsa(1721057.5, -3.2),
  15: EpochAyanamsa(1674484.0, -_dms(9, 20, 0)), // Hipparchus (Mercier)
  16: const EpochAyanamsa(1927135.8747793, 0), // Sassanian
  // Kali 3600 = 21 Mar 499 (7:30:31.57 UT by the Surya Siddhanta, 6:56:55.57
  // UT by Aryabhata): zero at the equinox, at the mean Sun, or with Revati
  // at 359°50′ or Citra at 180° in polar longitude. Aryabhata 522: the
  // equinox of Shaka 444.
  21: EpochAyanamsa(_kaliSurya, 0),
  22: EpochAyanamsa(_kaliSurya, -0.21463395),
  23: EpochAyanamsa(_kaliAryabhata, 0),
  24: EpochAyanamsa(_kaliAryabhata, -0.23763238),
  25: EpochAyanamsa(_kaliSurya, -0.79167046),
  26: EpochAyanamsa(_kaliSurya, 2.11070444),
  37: EpochAyanamsa(_fromUt(1911797.740787037), 0),
  34: const EpochAyanamsa(2451079.734892, 30), // Mardyks: autumn equinox 1998
  41: const EpochAyanamsa(2451544.5, 25), // Fiorenza: 1 Jan 2000
  42: const EpochAyanamsa(1775845.5, -2.9422), // Valens' Moon (Holden 1995), 1 Jan 150
  43: EpochAyanamsa(_j1900, _dms(22, 26, 45.50)), // Lahiri, Panchanga Darpan 1940
  44: const EpochAyanamsa(1825235.2458564814, 0), // 22 Mar 285, 17:54:02 TT
  45: const EpochAyanamsa(1827424.7572800925, 0), // 21 Mar 291, 6:10:29 TT
  46: EpochAyanamsa(2435553.5, _dms(23, 15, 0) - nutation(2435553.5).$1 / dd2r), // as 1, before IAE 1985
  18: const EpochAyanamsa(2451545.0, 0), // J2000: zero at J2000.0
  19: const EpochAyanamsa(_j1900, 0), // J1900: zero at J1900.0
  20: const EpochAyanamsa(2433282.42345905, 0), // B1950: zero at B1950.0 (Besselian)
};

/// Modes whose sidereal places are coordinates on the mean ecliptic and
/// equinox of the mode's epoch (latitude too), not of date.
const Set<int> epochEclipticModes = {18, 19, 20, 34};

/// Star-anchored sidereal modes, by Swiss Ephemeris mode number: the star's
/// apparent longitude (aberration and light deflection, mean ecliptic of
/// date, no nutation) is held at a fixed sidereal longitude.
final class StarAyanamsa {
  const StarAyanamsa(this.star, this.target);

  /// Catalogue name, e.g. `,alVir`.
  final String star;

  /// The star's sidereal longitude (degrees).
  final double target;
}

const Map<int, StarAyanamsa> starModes = {
  27: StarAyanamsa(',alVir', 180), // True Citra: Spica at 0° Libra
  28: StarAyanamsa(',zePsc', 359 + 50 / 60), // True Revati: ζ Psc at 29°50′ Pisces
  29: StarAyanamsa(',deCnc', 106), // True Pushya (P.V.R. Narasimha Rao): δ Cnc at 16° Cancer
  // Sheoran 2017: Pushya (δ Cnc) at 103.49264°, the value SE's output holds.
  39: StarAyanamsa(',deCnc', 103.49264),
  35: StarAyanamsa(',laSco', 240), // True Mula (Chandra Hari): λ Sco at 0° Sagittarius
};

/// Swiss Ephemeris number of the user-defined mode (`setSidMode(255,
/// t0: …, ayanT0: …)`): [EpochAyanamsa] with the caller's epoch and value.
const int userSidMode = 255;

/// Aldebaran at 15° Taurus on 1 Jan 100 BCE (Julian) 0h TT: mode 14.
const double aldebaranEpoch = 1684532.5;

/// Sgr A* (Reid & Brunthaler 2004), ICRS J2000: RA, Dec (deg), proper
/// motion (mas/yr; RA includes cos δ). Mode 17 puts its apparent mean
/// longitude at 0° Sagittarius.
const double sgrARa = (17 + 45 / 60 + 40.0409 / 3600) * 15;
const double sgrADec = -(29 + 28.118 / 3600);
const double sgrAPmRa = -3.151, sgrAPmDec = -5.547;

/// Modes that hold the apparent Galactic Centre at a sidereal longitude:
/// 0° Sagittarius, the golden section of 0° Scorpio – 0° Aquarius (Gil
/// Brand), 0° Capricorn (Cochrane).
final Map<int, double> galacticCentreModes = {
  17: 240,
  30: 210 + 90 * (3 - math.sqrt(5)) / 2,
  40: 270,
};

/// Mode 36 (Wilhelm): the Galactic Centre projected along its hour circle
/// stands in the middle of Mula.
const int dhruvaMode = 36;
const double midMula = 246 + 40 / 60;

/// Modes that hold the galactic equator's node on the ecliptic at a sidereal
/// longitude: (north galactic pole RA, Dec in ICRS degrees; longitude).
const Map<int, (double, double, double)> galacticNodeModes = {
  31: (192.85948, 27.12825, 240), // IAU 1958 pole, as given for the ICRS by Hipparcos
  32: _liu,
  33: (_liuRa, _liuDec, midMula),
};

/// The pole of Liu, Zhu & Zhang 2011 (A&A 526, A16).
const double _liuRa = (12 + 51 / 60 + 36.7151981 / 3600) * 15, _liuDec = 27 + 6 / 60 + 11.193172 / 3600;
const (double, double, double) _liu = (_liuRa, _liuDec, 240);
