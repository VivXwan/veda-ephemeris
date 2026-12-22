// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// What the eye can see: limiting magnitude, and the first and last sights
/// of planets, stars and the Moon near the Sun (heliacal events).
///
/// The brightness of the sky, the clearness of the air and the eye's
/// threshold follow B. E. Schaefer: "Astronomy and the limits of vision"
/// (Vistas in Astronomy 36, 1993), "To the visual limits" (Sky & Telescope,
/// May 1998) and "Telescopic limiting magnitudes" (PASP 102, 1990). The
/// crescent criterion is B. D. Yallop's (NAO Technical Note 69, 1997).
///
/// Such predictions are good to a day or two for the Moon and bright planets
/// and several days for faint bodies; the air decides.
library;

import 'dart:math' as math;

import 'ephemeris.dart';
import 'horizon.dart' show standardPressure;
import 'phenomena.dart';

const double _d2r = math.pi / 180;
double _exp10(double x) => math.pow(10, x).toDouble();
double _log10(double x) => math.log(x) / math.ln10;

/// The state of the air.
final class Air {
  const Air({this.pressure, this.temperature = 15, this.humidity = 40, this.extinction, this.rangeKm});

  /// hPa; null: the standard pressure at the observer's height.
  final double? pressure;

  /// °C and per cent.
  final double temperature, humidity;

  /// Total extinction in magnitudes per air mass (visual); null: worked out
  /// from the other values.
  final double? extinction;

  /// Meteorological range: how far dark objects can be made out, in km. It
  /// sets the haze if given.
  final double? rangeKm;
}

/// The eye, and what it looks through.
final class Eye {
  const Eye({this.age = 36, this.snellen = 1, this.binocular = true, this.magnification = 1, this.apertureMm, this.transmission = 1});

  /// Years; the pupil opens less with age.
  final double age;

  /// Sharpness of sight: 1 is normal, more is better.
  final double snellen;
  final bool binocular;

  /// Of a telescope; 1 with no [apertureMm] is the naked eye.
  final double magnification;
  final double? apertureMm;
  final double transmission;

  /// The dark-adapted pupil in mm.
  double get pupil => 7 * math.exp(-0.5 * age * age / 1e4);
  double get _reference => 7 * math.exp(-0.5 * 0.36 * 0.36);

  /// How much brighter a star, and the sky's surface, reach the retina than
  /// for a 36-year-old's naked eyes.
  (double, double) get _gain {
    final own = pupil * pupil / (_reference * _reference);
    final a = apertureMm;
    if (a == null || a <= 0) return (own, own);
    final exit = math.min(1.0, a * a / (magnification * magnification * pupil * pupil));
    return (own * exit * magnification * magnification * transmission, own * exit * transmission);
  }
}

/// How the eye works at the sky's brightness.
enum Vision { photopic, scotopic }

/// A direction in the sky: azimuth from the south, westwards, and apparent
/// altitude (degrees).
typedef SkyPoint = ({double azimuth, double altitude});

/// The sky over one place and season, by Schaefer's formulas (visual band).
final class SkyModel {
  SkyModel(this.geo, {this.air = const Air(), this.eye = const Eye(), double sunRa = 0, this.year = 2000}) {
    final h = geo.alt;
    final p = air.pressure ?? standardPressure(h, air.temperature);
    final rh = air.humidity.clamp(1.0, 99.0) / 100, season = sunRa * _d2r, f = geo.lat * _d2r;
    _gas = 0.1066 * p / 1013.25;
    final range = air.rangeKm;
    if (range != null) {
      // Koschmieder's law, less the air itself, over 1.5 km of haze; from
      // nepers to magnitudes.
      _haze = math.max(0, 3.912 / range - 0.0116) * 1.5 * 1.0857 * math.exp(-h / 1500);
    } else {
      _haze = 0.1 * math.exp(-h / 1500) * math.pow(1 - 0.32 / math.log(rh), 1.33) * (1 + 0.33 * f.sign * math.sin(season));
    }
    _ozone = 0.031 * (3 + 0.4 * (f * math.cos(season) - math.cos(3 * f))) / 3;
    _water = 0.031 * 0.94 * rh * math.exp(air.temperature / 15) * math.exp(-h / 8200);
    final k = air.extinction;
    if (k != null) {
      final s = k / (_gas + _haze + _ozone + _water);
      _gas *= s;
      _haze *= s;
      _ozone *= s;
      _water *= s;
    }
  }

  final GeoPos geo;
  final Air air;
  final Eye eye;

  /// For the 11-year cycle of the night sky's own light.
  final double year;
  late double _gas, _haze, _ozone, _water;

  /// Extinction in magnitudes per air mass.
  double get extinction => _gas + _haze + _ozone + _water;

  /// Extinction of a body at the apparent [altitude] (magnitudes).
  double dimming(double altitude) {
    final c = math.sin(math.max(0, altitude) * _d2r), s = math.cos(math.max(0, altitude) * _d2r);
    final gas = 1 / (c + 0.0286 * math.exp(-10.5 * c));
    final haze = 1 / (c + 0.0123 * math.exp(-24.5 * c));
    final ozone = 1 / math.sqrt(1 - math.pow(s / (1 + 20 / 6378), 2));
    return (_gas + _water) * gas + _haze * haze + _ozone * ozone;
  }

  static double _airMass(double altitude) {
    final c = math.sin(math.max(0, altitude) * _d2r);
    return 1 / (c + 0.025 * math.exp(-11 * c));
  }

  static double _apart(SkyPoint a, SkyPoint b) {
    final x = a.altitude * _d2r, y = b.altitude * _d2r, d = (a.azimuth - b.azimuth) * _d2r;
    return math.acos((math.sin(x) * math.sin(y) + math.cos(x) * math.cos(y) * math.cos(d)).clamp(-1.0, 1.0)) / _d2r;
  }

  /// Brightness of the clear sky at [at] in nanolamberts. [moonPhase] is the
  /// Moon's phase angle (0 at full Moon).
  double brightness(SkyPoint at, {SkyPoint? sun, SkyPoint? moon, double moonPhase = 90}) {
    final k = extinction, x = _airMass(at.altitude), z = 90 - at.altitude;
    final own = 1 - _exp10(-0.4 * k * x);
    final sz = math.sin(z * _d2r);
    var b = 1e-13 * (1 + 0.3 * math.cos(2 * math.pi * (year - 1992) / 11)) * (0.4 + 0.6 / math.sqrt(1 - 0.96 * sz * sz)) * _exp10(-0.4 * k * x);
    // Light scattered from a source at the distance r.
    double scattered(double r0, double altitude) {
      final r = math.max(r0, 0.25), c = math.cos(r * _d2r), through = _exp10(-0.4 * k * _airMass(altitude));
      final f = 6.2e7 / (r * r) + _exp10(6.15 - r / 40) + _exp10(5.36) * (1.06 + c * c);
      return f * through + 440000 * (1 - through);
    }

    if (moon != null && moon.altitude > 0) {
      final m = -12.73 + 0.026 * moonPhase.abs() + 4e-9 * math.pow(moonPhase, 4);
      b += _exp10(-0.4 * (m + 11.05 + 43.27)) * scattered(_apart(at, moon), moon.altitude) * own;
    }
    if (sun != null) {
      final r = math.max(_apart(at, sun), 1.0);
      final twilight = _exp10(-0.4 * (-26.74 + 11.05 + 32.5 - sun.altitude - z / (360 * k))) * 100 / r * own;
      final day = sun.altitude > 0 || twilight > 1e-9
          ? _exp10(-0.4 * (-26.74 + 11.05 + 43.27)) * scattered(r, sun.altitude) * own
          : double.infinity;
      b += math.min(twilight, day);
    }
    return b / 1.11e-15;
  }

  /// The faintest star seen at [at] against a sky of [nanolamberts], and how
  /// the eye sees there.
  (double, Vision) limit(SkyPoint at, double nanolamberts) {
    final (star, sky) = eye._gain;
    final b = nanolamberts * sky, dark = b < 1500;
    final c1 = _exp10(dark ? -9.8 : -8.350001), c2 = _exp10(dark ? -1.9 : -5.9);
    final threshold = c1 * math.pow(1 + math.sqrt(c2 * b), 2) / star * (eye.binocular ? 1 : 1.41);
    final m = -16.57 - 2.5 * _log10(threshold) - dimming(at.altitude) + 5 * _log10(eye.snellen);
    return (m, dark ? Vision.scotopic : Vision.photopic);
  }

  /// The arcus visionis: how far below [at] the Sun must stand, at least, for
  /// a body of [magnitude] there to be seen (`swe_topo_arcus_visionis`), in
  /// degrees. Null if it is not seen in the darkest sky.
  double? arcusVisionis(double magnitude, SkyPoint at, double sunAzimuth, {SkyPoint? moon, double moonPhase = 90}) {
    bool seen(double sunAltitude) =>
        limit(at, brightness(at, sun: (azimuth: sunAzimuth, altitude: sunAltitude), moon: moon, moonPhase: moonPhase)).$1 >= magnitude;
    var lo = -40.0, hi = at.altitude;
    if (!seen(lo)) return null;
    if (seen(hi)) return 0;
    while (hi - lo > 1e-6) {
      final m = (lo + hi) / 2;
      seen(m) ? lo = m : hi = m;
    }
    return at.altitude - lo;
  }

  /// The altitude at which a body of [magnitude] needs the least arcus
  /// visionis, and that arc (`swe_heliacal_angle`).
  ({double altitude, double arcusVisionis})? heliacalAngle(double magnitude, double azimuth, double sunAzimuth,
      {SkyPoint? moon, double moonPhase = 90}) {
    ({double altitude, double arcusVisionis})? best;
    for (var h = 0.0; h <= 25; h += 0.1) {
      final a = arcusVisionis(magnitude, (azimuth: azimuth, altitude: h), sunAzimuth, moon: moon, moonPhase: moonPhase);
      if (a != null && (best == null || a < best.arcusVisionis)) best = (altitude: h, arcusVisionis: a);
    }
    return best;
  }
}

/// What [VisibilityOf.visualLimit] gives.
final class VisualLimit {
  const VisualLimit(
      {required this.limit,
      required this.magnitude,
      required this.vision,
      required this.body,
      required this.sun,
      required this.moon,
      required this.extinction});

  /// The faintest magnitude seen where the body stands; null if the body is
  /// below the horizon.
  final double? limit;

  /// The body's own magnitude.
  final double magnitude;
  final Vision? vision;
  final SkyPoint body, sun, moon;
  final double extinction;

  bool get visible => limit != null && magnitude <= limit!;
}

/// First and last sights.
enum HeliacalEvent {
  /// First sight in the morning after the conjunction with the Sun (for
  /// Mercury and Venus, the inferior one).
  morningFirst,

  /// Last sight in the evening before it.
  eveningLast,

  /// First sight in the evening after the superior conjunction (Mercury,
  /// Venus) or the new Moon.
  eveningFirst,

  /// Last sight in the morning before it.
  morningLast,
}

/// When a body is seen on the day of its event (UT Julian days).
typedef Sighting = ({double begin, double best, double end});

/// The geometry of a sighting (`swe_heliacal_pheno_ut`).
final class HeliacalDetails {
  const HeliacalDetails(
      {required this.limit,
      required this.arcusVisionis,
      required this.geocentricArcusVisionis,
      required this.azimuthDifference,
      required this.arcOfLight,
      required this.leastArcusVisionis,
      required this.bodyRiseSet,
      required this.sunRiseSet,
      required this.bestByYallop,
      required this.crescentWidth,
      required this.yallopQ,
      required this.yallopClass});

  final VisualLimit limit;

  /// Body's altitude less the Sun's, unrefracted: as seen from the place, and
  /// from the Earth's centre.
  final double arcusVisionis, geocentricArcusVisionis;

  /// Body's azimuth less the Sun's, and the angle between them.
  final double azimuthDifference, arcOfLight;

  /// The least arcus visionis that shows the body where it now stands.
  final double? leastArcusVisionis;

  /// Rise (morning) or set (evening) of the body and of the Sun.
  final double? bodyRiseSet, sunRiseSet;

  /// When to look: 4/9 of the way from the Sun's rise or set to the body's.
  final double? bestByYallop;

  /// For the Moon: width of the crescent (degrees), Yallop's q and his class
  /// A (easily seen) to F (never).
  final double? crescentWidth, yallopQ;
  final String? yallopClass;
}

extension VisibilityOf on Ephemeris {
  /// Unrefracted altitude and azimuth of a body from [geo], and from the
  /// Earth's centre.
  ({double azimuth, double altitude, double geocentric}) _over(double jdUt, int body, String? star, GeoPos geo) {
    final tt = jdUt + deltaT(jdUt);
    final p = star == null ? calc(tt, body, SeFlag.equatorial).values : fixstar(star, tt, SeFlag.equatorial).values;
    final a = azalt(jdUt, 1, geo, 0, 15, (p[0], p[1], 1));
    final parallax = star == null ? math.asin(6378.137 / (p[2] * 149597870.7)) / _d2r * math.cos(a.$2 * _d2r) : 0.0;
    return (azimuth: a.$1, altitude: a.$2 - parallax, geocentric: a.$2);
  }

  double _magnitudeOf(double jdUt, int body, String? star) {
    if (star != null) return starMagnitude(star);
    final m = phenomena(jdUt + deltaT(jdUt), body, 0).magnitude;
    if (m == null) throw EphemerisException('no magnitude is known for body $body');
    return m;
  }

  SkyModel _skyModel(double jdUt, GeoPos geo, Air air, Eye eye) =>
      SkyModel(geo, air: air, eye: eye, sunRa: calc(jdUt + deltaT(jdUt), SeBody.sun, SeFlag.equatorial).longitude, year: 2000 + (jdUt - 2451545) / 365.25);

  /// The limiting magnitude at the place of [body] or [star] in the sky
  /// (`swe_vis_limit_mag`): the body is seen if it is brighter. With [noSun]
  /// or [noMoon], as if they were under the Earth.
  VisualLimit visualLimit(double jdUt, GeoPos geo, int body,
      {String? star, Air air = const Air(), Eye eye = const Eye(), bool noSun = false, bool noMoon = false}) {
    if (star == null && body == SeBody.sun) throw const EphemerisException('the Sun is what hides the others');
    return _look(_skyModel(jdUt, geo, air, eye), jdUt, body, star, noSun, noMoon, _magnitudeOf(jdUt, body, star));
  }

  VisualLimit _look(SkyModel sky, double t, int body, String? star, bool noSun, bool noMoon, double magnitude) {
    final geo = sky.geo, p = sky.air.pressure ?? standardPressure(geo.alt, sky.air.temperature), c = sky.air.temperature;
    SkyPoint seen(int b, [String? s]) {
      final a = _over(t, b, s, geo);
      return (azimuth: a.azimuth, altitude: refrac(a.altitude, p, c, SeConst.trueToApp));
    }

    final at = seen(body, star), sun = seen(SeBody.sun), moon = seen(SeBody.moon);
    double? limit;
    Vision? vision;
    if (at.altitude > 0) {
      final own = star == null && body == SeBody.moon, moonlight = !noMoon && !own && moon.altitude > 0;
      final b = sky.brightness(at,
          sun: noSun ? null : sun,
          moon: moonlight ? moon : null,
          moonPhase: moonlight ? phenomena(t + deltaT(t), SeBody.moon, 0).phaseAngle : 90);
      final (l, v) = sky.limit(at, b);
      (limit, vision) = (l, v);
    }
    return VisualLimit(limit: limit, magnitude: magnitude, vision: vision, body: at, sun: sun, moon: moon, extinction: sky.extinction);
  }

  /// The body's distance in longitude east of the Sun, −180…180.
  double _fromSun(double jdUt, int body, String? star) {
    final tt = jdUt + deltaT(jdUt);
    final l = star == null ? calc(tt, body, 0).longitude : fixstar(star, tt, 0).longitude;
    return (l - calc(tt, SeBody.sun, 0).longitude + 540) % 360 - 180;
  }

  /// The next heliacal event after UT [jdUt] (`swe_heliacal_ut`): the day on
  /// which [body] or [star] is seen for the first or last time near the Sun,
  /// and from when to when. Null if it does not happen within [cycles]
  /// conjunctions, as for a star that is never lost in the Sun's light or
  /// never rises.
  ///
  /// Outer planets and stars have [HeliacalEvent.morningFirst] and
  /// [HeliacalEvent.eveningLast]; the Moon has the other two. With [noMoon],
  /// moonlight does not disturb.
  Sighting? heliacalEvent(double jdUt, GeoPos geo, int body, HeliacalEvent event,
      {String? star, Air air = const Air(), Eye eye = const Eye(), bool noMoon = false, int cycles = 6}) {
    final inner = star == null && (body == SeBody.mercury || body == SeBody.venus), moon = star == null && body == SeBody.moon;
    final inferior = event == HeliacalEvent.morningFirst || event == HeliacalEvent.eveningLast;
    if (star == null && body == SeBody.sun) throw const EphemerisException('the Sun has no heliacal events');
    if (moon && inferior || !inferior && !inner && !moon) throw EphemerisException('body $body has no ${event.name}');
    final morning = event == HeliacalEvent.morningFirst || event == HeliacalEvent.morningLast;
    final after = event == HeliacalEvent.morningFirst || event == HeliacalEvent.eveningFirst;
    final reach = moon ? 8 : (star == null && body == SeBody.mercury ? 45 : 160);

    var n = 0;
    for (final c in _conjunctions(jdUt - (after ? reach : 20), body, star, inner ? inferior : null)) {
      if (n++ > cycles) return null;
      final day = _eventDay(c, geo, body, star, air, eye, noMoon, morning, after, reach);
      if (day != null && day.best > jdUt) return day;
    }
    return null;
  }

  /// Conjunctions with the Sun after [from]; [inferior] picks one kind.
  Iterable<double> _conjunctions(double from, int body, String? star, bool? inferior) sync* {
    final step = star == null && body == SeBody.moon ? 1.0 : 5.0;
    var a = from, fa = _fromSun(a, body, star);
    while (true) {
      final b = a + step, fb = _fromSun(b, body, star);
      if ((fa < 0) != (fb < 0) && fa.abs() < 90 && fb.abs() < 90) {
        var lo = a, hi = b;
        while (hi - lo > 1e-4) {
          final m = (lo + hi) / 2;
          (_fromSun(m, body, star) < 0) == (fa < 0) ? lo = m : hi = m;
        }
        if (inferior == null || (calc(lo + deltaT(lo), body, 0).distance < 1) == inferior) yield lo;
      }
      (a, fa) = (b, fb);
    }
  }

  /// The event around the conjunction [c]: going away from it, the first day
  /// with a sighting; if the body is seen even at conjunction, the last
  /// such day going the other way.
  Sighting? _eventDay(
      double c, GeoPos geo, int body, String? star, Air air, Eye eye, bool noMoon, bool morning, bool after, int reach) {
    double? edge(double from) => riseTrans(from, SeBody.sun, 0, morning ? SeConst.calcRise : SeConst.calcSet, geo);
    final magnitude = star != null ? starMagnitude(star) : null;

    (double, double)? best(double t0) {
      final s = edge(t0);
      if (s == null) return null;
      final sky = _skyModel(s, geo, air, eye), m = magnitude ?? _magnitudeOf(s, body, star);
      double margin(double t) {
        final l = _look(sky, t, body, star, false, noMoon, m);
        return l.limit == null ? -100 + l.body.altitude : l.limit! - m;
      }

      final way = morning ? -1 : 1;
      var top = s, most = margin(s);
      for (var i = 1; i <= 18; i++) {
        final t = s + way * i / 144, x = margin(t);
        if (x > most) (top, most) = (t, x);
      }
      var lo = math.max(top - 1 / 144, morning ? 0.0 : s), hi = math.min(top + 1 / 144, morning ? s : double.infinity);
      while (hi - lo > 1e-5) {
        final a = lo + (hi - lo) / 3, b = hi - (hi - lo) / 3;
        margin(a) < margin(b) ? lo = a : hi = b;
      }
      final t = (lo + hi) / 2, x = margin(t);
      return x > most ? (t, x) : (top, most);
    }

    // The sunrise or sunset nearest the conjunction, on the right side of it.
    final start = after ? c : c - 1;
    final way = after ? 1 : -1;
    var found = best(start);
    if (found != null && found.$2 >= 0) {
      for (var i = 1; i <= 40; i++) {
        final b = best(start - way * i);
        if (b == null || b.$2 < 0) return _sighting(found!.$1, geo, body, star, air, eye, noMoon);
        found = b;
      }
      return null;
    }
    for (var i = 1; i <= reach; i++) {
      final b = best(start + way * i);
      if (b != null && b.$2 >= 0) return _sighting(b.$1, geo, body, star, air, eye, noMoon);
    }
    return null;
  }

  Sighting _sighting(double best, GeoPos geo, int body, String? star, Air air, Eye eye, bool noMoon) {
    final sky = _skyModel(best, geo, air, eye), m = _magnitudeOf(best, body, star);
    bool seen(double t) => _look(sky, t, body, star, false, noMoon, m).visible;
    double edge(int way) {
      var a = best, b = best + way / 288;
      while (seen(b) && (b - best).abs() < 1) {
        a = b;
        b += way / 288;
      }
      while ((b - a).abs() > 1e-6) {
        final x = (a + b) / 2;
        seen(x) ? a = x : b = x;
      }
      return a;
    }

    return (begin: edge(-1), best: best, end: edge(1));
  }

  /// The geometry of body and Sun at UT [jdUt], and for the Moon Yallop's
  /// judgement of the crescent. [morning] says which rise or set to give.
  HeliacalDetails heliacalDetails(double jdUt, GeoPos geo, int body,
      {String? star, required bool morning, Air air = const Air(), Eye eye = const Eye(), bool noMoon = false}) {
    final look = visualLimit(jdUt, geo, body, star: star, air: air, eye: eye, noMoon: noMoon);
    final b = _over(jdUt, body, star, geo), s = _over(jdUt, SeBody.sun, null, geo);
    final event = morning ? SeConst.calcRise : SeConst.calcSet;
    double? nearest(int x, String? st) {
      final a = riseTrans(jdUt - 0.5, x, 0, event, geo, star: st);
      return a != null && a < jdUt + 0.5 ? a : null;
    }

    final bodyEdge = nearest(body, star), sunEdge = nearest(SeBody.sun, null);
    final arc = SkyModel._apart((azimuth: b.azimuth, altitude: b.geocentric), (azimuth: s.azimuth, altitude: s.geocentric));
    final arcv = b.geocentric - s.geocentric;
    double? width, q;
    String? kind;
    if (star == null && body == SeBody.moon) {
      // The Moon's topocentric half-width, and Yallop's polynomial in minutes.
      final d = calc(jdUt + deltaT(jdUt), SeBody.moon, 0).distance * 149597870.7;
      final semi = math.asin(1737.4 / (d - 6378.137 * math.sin(b.altitude * _d2r))) / _d2r;
      width = semi * (1 - math.cos(arc * _d2r));
      final w = width * 60;
      q = (arcv - (11.8371 - 6.3226 * w + 0.7319 * w * w - 0.1018 * w * w * w)) / 10;
      kind = q > 0.216 ? 'A' : q > -0.014 ? 'B' : q > -0.160 ? 'C' : q > -0.232 ? 'D' : q > -0.293 ? 'E' : 'F';
    }
    final sky = _skyModel(jdUt, geo, air, eye);
    final moonlight = !noMoon && look.moon.altitude > 0 && !(star == null && body == SeBody.moon);
    return HeliacalDetails(
      limit: look,
      arcusVisionis: b.altitude - s.altitude,
      geocentricArcusVisionis: arcv,
      azimuthDifference: (b.azimuth - s.azimuth + 540) % 360 - 180,
      arcOfLight: arc,
      leastArcusVisionis: look.body.altitude <= 0
          ? null
          : sky.arcusVisionis(look.magnitude, look.body, s.azimuth,
              moon: moonlight ? look.moon : null, moonPhase: moonlight ? phenomena(jdUt + deltaT(jdUt), SeBody.moon, 0).phaseAngle : 90),
      bodyRiseSet: bodyEdge,
      sunRiseSet: sunEdge,
      bestByYallop: bodyEdge == null || sunEdge == null ? null : sunEdge + (bodyEdge - sunEdge) * 4 / 9,
      crescentWidth: width,
      yallopQ: q,
      yallopClass: kind,
    );
  }
}
