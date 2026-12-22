// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Rising, setting and transits, twilight, and refraction for observers
/// above the horizon plane.
library;

import 'dart:math' as math;

import 'ephemeris.dart';
import 'phenomena.dart' show bodyRadiusKm;

const double _d2r = math.pi / 180;
const double _au = 149597870.7;
const double _earthRadius = 6378.137;

/// Pressure (hPa) of the standard atmosphere at [altitude] metres, with
/// [temperature] (°C) at the observer.
double standardPressure(double altitude, [double temperature = 15]) =>
    1013.25 * math.pow(1 - 0.0065 * altitude / (273.15 + temperature + 0.0065 * altitude), 5.2558).toDouble();

/// Refraction (degrees) at a true altitude: Saemundsson's formula to where it
/// turns, constant below. The one law used here in both directions, and the
/// one behind `azalt`: at a refracted rise the apparent altitude is 0.
double _lift(double trueAltitude, double scale) {
  final h = math.max(trueAltitude, -1.9);
  return 1.02 / math.tan((h + 10.3 / (h + 5.11)) * _d2r) / 60 * scale;
}

double _scale(double pressure, double temperature) => pressure / 1010 * 283 / (273 + temperature);

/// The true altitude of what appears at [apparent].
double _trueOf(double apparent, double scale) {
  var lo = apparent - 2 * scale - 1, hi = apparent + 0.1;
  for (var i = 0; i < 60; i++) {
    final m = (lo + hi) / 2;
    m + _lift(m, scale) < apparent ? lo = m : hi = m;
  }
  return (lo + hi) / 2;
}

/// Refraction seen from a height (`swe_refrac_extended`).
typedef ExtendedRefraction = ({double trueAltitude, double apparentAltitude, double refraction, double dip});

/// Refraction for an observer [observerAltitude] metres above the sea, where
/// the horizon lies below the horizontal plane by the dip and bodies can be
/// seen at negative altitudes.
///
/// [direction] is `SeConst.trueToApp` or `SeConst.appToTrue`. [lapseRate] is
/// the change of temperature with height, dT/dh in K/m: negative in ordinary
/// air. Below the dipped horizon there is no refraction: both altitudes are
/// the given one. The two directions are each other's inverse.
ExtendedRefraction refracExtended(double altitude, double observerAltitude, double pressure, double temperature,
    {double lapseRate = -0.0065, int direction = SeConst.trueToApp}) {
  final k = _scale(pressure, temperature);
  // A ray bends with the air's density gradient: n − 1 = 7.9e-5 P/T,
  // d(ln ρ)/dh = −(g M/R + dT/dh)/T; seen from the Earth's curvature the sea
  // horizon is raised by that share.
  final kelvin = 273.15 + temperature;
  final bend = 503.3 * pressure / (kelvin * kelvin) * (0.0342 + lapseRate);
  const r = _earthRadius * 1000;
  final dip = -math.acos(r / (r + math.max(0, observerAltitude))) * math.sqrt((1 - bend).clamp(0, 2)) / _d2r;
  final double t, a;
  if (direction == SeConst.trueToApp) {
    t = altitude;
    a = altitude + _lift(altitude, k);
  } else {
    a = altitude;
    t = _trueOf(altitude, k);
  }
  if (a < dip) return (trueAltitude: altitude, apparentAltitude: altitude, refraction: 0, dip: dip);
  return (trueAltitude: t, apparentAltitude: a, refraction: a - t, dip: dip);
}

/// [Ephemeris.riseTrans] on any ephemeris that can give places and sidereal
/// time.
double? findRiseTrans(Ephemeris e, double jdUt, int body, int epheFlags, int rsmi, GeoPos geo,
    {double? pressure, double temperature = 20, String? star, double horizon = 0}) {
  final event = rsmi & 0xf;
  if (!const [0, 1, 2, 4, 8].contains(event)) throw EphemerisException('no such event: $event');
  bool has(int bit) => rsmi & bit != 0;
  final transit = event == SeConst.calcMTransit || event == SeConst.calcITransit;
  final twilight = has(SeConst.bitAstroTwilight) || has(SeConst.bitNauticTwilight) || has(SeConst.bitCivilTwilight);
  final noLatitude = has(SeConst.bitGeoctrNoEclLat) && !transit;
  if (twilight && (star != null || body != SeBody.sun)) throw const EphemerisException('twilight is the Sun’s');

  var flags = (epheFlags & ~(SeFlag.speed | SeFlag.sidereal | SeFlag.radians | SeFlag.xyz)) | SeFlag.equatorial;
  if (noLatitude) flags &= ~SeFlag.topoctr;
  final topocentric = flags & SeFlag.topoctr != 0;
  if (topocentric) e.setTopo(geo);
  List<double> place(double t) {
    final tt = t + e.deltaT(t);
    CalcResult at(int f) => star == null ? e.calc(tt, body, f) : e.fixstar(star, tt, f);
    if (!noLatitude) return at(flags).values;
    final p = at(flags & ~SeFlag.equatorial).values;
    final eps = e.calc(tt, SeBody.eclNut, 0).values[0] * _d2r, l = p[0] * _d2r;
    return [
      math.atan2(math.sin(l) * math.cos(eps), math.cos(l)) / _d2r,
      math.asin(math.sin(l) * math.sin(eps)) / _d2r,
      p[2],
    ];
  }

  final lon = geo.lon, sinF = math.sin(geo.lat * _d2r), cosF = math.cos(geo.lat * _d2r);
  final radius = star != null || has(SeConst.bitDiscCenter) || twilight ? 0.0 : bodyRadiusKm(body);
  final limb = has(SeConst.bitDiscBottom) ? -1 : 1;
  final meanDistance = !has(SeConst.bitFixedDiscSize) ? null : (body == SeBody.sun ? 1.0 : body == SeBody.moon ? 384400 / _au : null);

  /// True altitude of the point of the body that counts, less its target.
  final double target;
  if (twilight) {
    target = has(SeConst.bitAstroTwilight) ? -18 : has(SeConst.bitNauticTwilight) ? -12 : -6;
  } else if (has(SeConst.bitNoRefraction)) {
    target = horizon;
  } else {
    final p = pressure == null || pressure <= 0 ? standardPressure(geo.alt, temperature) : pressure;
    target = _trueOf(horizon, _scale(p, temperature));
  }

  double f(double t) {
    final p = place(t);
    final ha = (e.siderealTime(t) * 15 + lon - p[0]) * _d2r;
    if (transit) return (ha / _d2r - (event == SeConst.calcMTransit ? 0 : 180) + 540) % 360 - 180;
    final d = p[1] * _d2r;
    var alt = math.asin((sinF * math.sin(d) + cosF * math.cos(d) * math.cos(ha)).clamp(-1.0, 1.0)) / _d2r;
    // Seen from the observer: horizontal parallax.
    if (!topocentric && !noLatitude && star == null) {
      alt -= math.asin(_earthRadius / (p[2] * _au)) / _d2r * math.cos(alt * _d2r);
    }
    if (radius > 0) alt += limb * math.asin(radius / ((meanDistance ?? p[2]) * _au)) / _d2r;
    return alt - target;
  }

  final up = transit || event != SeConst.calcSet; // the sign of the change looked for
  double root(double lo, double hi) {
    while (hi - lo > 1e-9) {
      final m = (lo + hi) / 2;
      (f(m) < 0) == up ? lo = m : hi = m;
    }
    return (lo + hi) / 2;
  }

  const step = 1 / 48;
  // From one step early, so that a turning point just ahead is seen whole.
  var a = jdUt - step, fa = f(a);
  double? before, fBefore;
  for (var i = 0; i < 98; i++) {
    final b = a + step, fb = f(b);
    if (transit) {
      if (fa < 0 && fb >= 0 && fb - fa < 90) {
        final t = root(a, b);
        if (t >= jdUt) return t;
      }
    } else {
      // Near the polar circles a body may show itself (or hide) for less
      // than a step: look at the turning point between three samples.
      if (before != null && (fBefore! < 0) == (fa < 0) && (fa < 0) == (fb < 0)) {
        final s = fa < 0 ? 1 : -1;
        if (s * fa >= s * fBefore && s * fa >= s * fb && fa.abs() < 1) {
          var lo = before, hi = b;
          while (hi - lo > 1e-7) {
            final x = lo + (hi - lo) / 3, y = hi - (hi - lo) / 3;
            s * f(x) < s * f(y) ? lo = x : hi = y;
          }
          final top = (lo + hi) / 2;
          if (s * f(top) > 0) {
            final first = (s > 0) == up; // the wanted crossing is before the turning point
            final t = first ? root(before, top) : root(top, b);
            if (t >= jdUt) return t;
          }
        }
      }
      if (up ? (fa < 0 && fb >= 0) : (fa >= 0 && fb < 0)) {
        final t = root(a, b);
        if (t >= jdUt) return t;
      }
    }
    (before, fBefore) = (a, fa);
    (a, fa) = (b, fb);
  }
  return null;
}

/// How [HorizonOf.gauquelinSector] places a body.
enum SectorMethod { withLatitude, withoutLatitude, riseSetCentre, riseSetCentreRefracted, riseSetLimb, riseSetLimbRefracted }

extension HorizonOf on Ephemeris {
  /// `swe_gauquelin_sector`: the sector, 1 ≤ s < 37, clockwise from the rise.
  /// Null when the method needs a rise and a set that do not happen.
  double? gauquelinSector(double jdUt, int body, int flags, SectorMethod method, GeoPos geo,
      {double? pressure, double temperature = 20, String? star}) {
    if (method.index < 2) {
      if (flags & SeFlag.topoctr != 0) setTopo(geo);
      final tt = jdUt + deltaT(jdUt), f = flags & ~(SeFlag.sidereal | SeFlag.equatorial | SeFlag.speed);
      final p = star == null ? calc(tt, body, f) : fixstar(star, tt, f);
      return housePos(jdUt, geo.lat, geo.lon, 'G', p.longitude, method.index == 0 ? p.latitude : 0);
    }
    var bits = method.index < 4 ? SeConst.bitDiscCenter : 0;
    if (method.index.isEven) bits |= SeConst.bitNoRefraction;
    double? next(double from, int event) => riseTrans(from, body, flags, event | bits, geo,
        pressure: pressure, temperature: temperature, star: star);
    // The last rise or set before now and the next after: up or down.
    double? last(int event) {
      double? found;
      var t = next(jdUt - 1.2, event);
      while (t != null && t <= jdUt) {
        found = t;
        t = next(t + 0.01, event);
      }
      return found;
    }

    final rise = last(SeConst.calcRise), set = last(SeConst.calcSet);
    if (rise == null || set == null) return null;
    final above = rise > set;
    final from = above ? rise : set;
    final to = next(jdUt, above ? SeConst.calcSet : SeConst.calcRise);
    if (to == null) return null;
    return (above ? 1 : 19) + 18 * (jdUt - from) / (to - from);
  }
}
