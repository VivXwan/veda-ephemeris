# Roadmap to a complete ephemeris

The goal is the full public feature set of a professional astrological ephemeris (measured against
the Swiss Ephemeris 2.10 API), with this project's own data, models and code. Every stage ended with
tests, a black-box comparison recorded in [VALIDATION.md](VALIDATION.md), and README updates.

| Stage | Contents | State |
|---|---|---|
| 1 | Coordinates: heliocentric, barycentric and planet-centred places; J2000 and ICRS frames; Cartesian and radian output; Earth; obliquity and nutation | done |
| 2 | Orbits: osculating and interpolated lunar apsides; nodes and apsides of the planets (mean and osculating); orbital elements; greatest and least distance | done |
| 3 | Phenomena: phase, elongation, disc, magnitude; star magnitudes; body, mode and house names | done |
| 4 | Sidereal: every remaining predefined ayanamsa; projection options | done |
| 5 | Houses: every remaining system; co-ascendants and polar ascendant; cusps from the ARMC; speeds; Gauquelin sectors | done |
| 6 | Time: UTC and leap seconds, time zones, equation of time, local mean and apparent time, sidereal time, ΔT override | done |
| 7 | Rise and set: stars, twilights, disc options, raised horizon, extended refraction, body radii | done |
| 8 | Eclipses and occultations: solar, lunar, of planets and stars; global and local; type, magnitude, path, contacts, Saros | done |
| 9 | Heliacal risings and settings, visual limiting magnitude | done |
| 10 | More bodies: Chiron, Pholus, Ceres, Pallas, Juno, Vesta; any numbered asteroid; Uranian and other hypothetical bodies; planetary moons and planet centres | done |
| 11 | Heliocentric crossings; UT forms of the calls | done |
| 12 | Places without data files: formulas over the whole time of the packs | done |

Out of scope by choice: reading `.se1` files, Moshier's own model (stage 12 replaces it), and imitation of older
precession/nutation models or of JPL Horizons' 1980 nutation (this project has one set of current models).

Each Swiss Ephemeris call and its counterpart here: [SWE_API.md](SWE_API.md).
