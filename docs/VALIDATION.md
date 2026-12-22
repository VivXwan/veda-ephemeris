# Validation

How this ephemeris was checked. The comparison tests themselves are not in this repository (they
need Swiss Ephemeris, which this package deliberately does not contain or depend on); the numbers
below are their results.

## Against the JPL source data

Every Chebyshev segment of every pack is checked densely against JPL DE442/DE441 when it is built
(`tool/build_vje.dart`). A random check of 3,000 moments per pack: geocentric directions within
**0.0004″** of DE442; Moon velocity within 0.017 km/day.

## Against ERFA's own test suite

Every ported routine (nutation 2000A/2000B, TDB−TT, long-term precession, ERA, GMST, the
equation-of-the-equinoxes terms, aberration, deflection, geodesy) reproduces the expected values in
ERFA's `t_erfa_c.c` to ERFA's tolerances (`test/erfa_test.dart`).

## Against the published reference chart

4 April 1970, 17:50:40 IST, Machilipatnam, True Lahiri: ΔT 40.432 s, ayanamsa 23°25′34.50″,
Lagna 14 Vi 59′ 38.14″, sidereal time 6:34:49, sunrise 6:02:23, sunset 18:15:09, all exact;
sidereal longitudes within 0.011″ (`test/reference_test.dart`).

## Against Swiss Ephemeris 2.10.03

- Every flag combination (true/apparent, no nutation, equatorial, topocentric, sidereal) for Sun to
  Saturn: 0.002–0.007″.
- Fixed stars (Spica, Aldebaran, δ Cnc, Shaula, Regulus, Polaris): 0.0016″.
- All fourteen house systems and the ARMC: 0.005″ (the six equal-type and Sripati systems added later: 0.001″, at latitudes 16°, −34°, 52° and 66°).
- Sun rise/set/transit: 0.004–0.05 s.
- 540 random whole charts through a complete astrology engine (1800–2400, latitudes ±60°):
  1850–2050 Lagna and cusps 0.0035″, ayanamsa 0.0000″, Sun–Saturn under 0.01″, Mars 0.09″, Moon
  0.014″; outside that window see E13.

## Measured differences from Swiss Ephemeris 2.10.03

Measured 1950–2050 unless stated. "SE" is Swiss Ephemeris 2.10.03 with its standard data files (built from JPL DE431).

| # | What | Size | Cause |
|---|---|---|---|
| E1 | Jupiter, Uranus, Neptune, Pluto; Mars before 1900; the Moon far from the present | Jupiter 0.017″, Uranus 0.2″, Neptune 0.09″, Pluto 0.08″ (1950–2050); Mars up to 0.09″ around 1860; Moon 0.27″ and mean node 0.64″ by 2400 | JPL data version: SE's files are built from DE431 (2013); we use DE442 (2026), which adds Juno and newer outer-planet observations. Against DE430 itself the agreement is 0.0005″. |
| E2 | Sun, Moon, inner planets | 0.002–0.007″ | SE's file compression and DE431 vs DE442. |
| E3 | Mean node (Rahu, default) | 0.07″ (1950–2050); up to ~10–20″ by 3000 BCE / 3000 CE | SE uses Moshier's private adjustment of ELP2000-85 to JPL (SE manual §2.2.1); we use the published ELP2000-85 mean node (Chapront-Touzé & Chapront, as given by Meeus 1998). |
| E4 | True node | ≤ 0.17″, speed within 0.9″/day (979 dates, 1950–2050) | Osculating node from the inertial Moon state (exact velocity of the fitted polynomials; steps of up to 0.25″ remain where segments join); SE's exact construction in apparent mode is not published. |
| E5 | Obliquity of the ecliptic, far eras (frame rotation about the equinox) | 0.001″ near AD 1000–2000, 0.04″ by 2900, 0.7″ by 4900, 6.5″ by 3000 BCE, 31″ by 10,000 BCE, ~50″ by AD 12,000–16,000 | We use the obliquity implied by the Vondrák 2011 equator and ecliptic poles throughout; SE's obliquity follows IAU 2006 near the present and another model further out. Precession itself agrees. |
| E6 | Topocentric Moon | 0.14″ position, 6″/day speed | Not identified (needs ~0.5 s of Earth rotation, more than any sidereal-time model difference). Topocentric positions are off by default. |
| E7 | Traditional sidereal modes (vs SE) | By default Fagan/Bradley 0.40″, Lahiri 0.14″, Krishnamurti and Lahiri 1940 0.83″, Lahiri ICRC 0.30″. With SE's option `SE_SIDBIT_NO_PREC_OFFSET`: Fagan 0.011″, Lahiri 0.008″, Krishnamurti and Lahiri 1940 exact, ICRC 0.07″ | SE by default shifts these modes by the difference between the precession model their values were first worked out with and today's. We carry the published value as it stands, which is what that option does. Raman is the reverse: equal by default, 0.83″ with the option, since our constant is the value SE holds by default. |
| E7a | The other modes (vs SE, 1900–2050) | ≤ 0.02″, most exact; Kugler and Huber 0.03″; Aldebaran 0.06″; Galactic Centre modes 0.12–0.13″; IAU 1958 galactic equator 0.19″; η Piscium 0.91″ | η Piscium: we use the −5°04′46″ that SE's manual states; SE's output is −5°04′45.1″ there. Galactic modes: positions of Sgr A* and of the pole. |
| E8 | Galactic Centre mode: sidereal positions | up to ~20″ (annual aberration) | SE's own planets in this mode leave out the Galactic Centre's aberration that its ayanamsa includes, so its Lagna and planets disagree with each other; ours use one consistent value. |
| E9 | Solar-system-plane options (Jagannatha ayanamsa; "fixed plane" custom star) | resolved: within the base mode's E7 offset (Fagan 0.4″, Lahiri 0.14″) plus 0.04″ | Implemented: positions in the fixed J2000 frame projected onto the invariable plane (Souami & Souchay 2012), longitude counted from the mode epoch's vernal point on that plane plus the epoch ayanamsa — the convention found by black-box comparison with SE. For the star-anchored Jagannatha the base offset cancels. |
| E10 | Refraction above ~5° altitude; refracted upper-limb rise/set | up to ~6″ at 20–45°; 3–5 s for SunriseDefinition 2/3 | We use Saemundsson (true → apparent) and Bennett (apparent → true); SE agrees exactly near the horizon but uses a variant higher up. Only the non-default ApparentRefraction and SunriseDefinition 2/3 settings touch this. |
| E11 | Moon rise/set | ~1 s | Moon data and parallax treatment; the Sun agrees to 0.004 s. |
| E12 | ΔT outside the observed era | Historical: ±2–4 min around AD 1000 and 0 CE, 4 min at 720 BCE, ~16 min by 10,000 BCE. Future: +0.6 s in 2030, +15 s in 2100, +15 min by 3000 | We use Stephenson, Morrison & Hohenkerk 2016 (with the 2020 addendum) before 1955 — current research — where SE 2.10 still follows Morrison & Stephenson 2004; after the last IERS observation (Dec 2026) we join the trend smoothly onto SMH's long-term parabola, where SE extrapolates more slowly. 1955–2023 agree within 0.05 s (chart A: 40.4317 s vs 40.432 s). The real uncertainty of ΔT is larger than either difference outside ~1600–2030. |
| E13 | Sidereal time (Lagna, cusps) outside 1850–2050 | SE jumps 0.1″ at 1850 and 1.9″ at 2050; after 2050 the gap grows to 13″ by 2400 (Lagna up to 17″); before 1850, 0.01–0.3″ | Inside 1850–2050 both use IAU 2006 GMST + equation of the equinoxes (agreement 0.0035″ on the Lagna over 300 random charts). Outside, SE uses its own long-term formula (Vondrák + Simon et al. mean motion, manual §6.1) whose continuity constants leave those jumps; we use ERA − equation of the origins from the same Vondrák precession and nutation as the planets, joined continuously at both ends, so the Lagna stays consistent with the planets. |
| E14 | J2000, J1900, B1950, True Citra, True Revati, True Pushya, True Mula and user-defined modes (vs SE, ayanamsa) | ≤ 0.0003″ 1900–2050; 0.05″ around AD 1000; 0.2″ by 500 BCE | The same far-era offset appears in every mode, so it comes from the shared precession/nutation, not from the definitions. The star modes hold the star's apparent place (aberration and deflection, mean ecliptic of date) at its target longitude, as SE does. User-defined with `t0` in UT (SE_SIDBIT_USER_UT) agrees equally. |
| E15 | Fixed planes: the solar-system plane with user-defined modes; J2000, J1900 and B1950 | 0.04″ on the plane; 0.003″ longitude and 0.001″ latitude for the Sun to Mars in the J2000-type modes (1900–2050) | The J2000-type modes give coordinates on the mean ecliptic and equinox of their epoch, latitude included, as SE does. SE ignores the solar-system-plane option for them and for the star-anchored and Galactic Centre modes, and so do we. |
| E16 | Mean Lilith (mean lunar apogee) | longitude 0.4–1.3″ (1900–2050), 6″ around AD 1000, 12″ by 500 BCE; latitude ≤ 0.05″ near the present; distance exact | As for the mean node (E3): SE uses Moshier's private adjustment of the ELP2000-85 mean elements; we use the published elements (Meeus 1998). The construction (apogee on the orbit inclined 5.1453964° at the mean node, projected onto the ecliptic; distance a(1 + e)) agrees, as the latitude shows. |
| E17 | House positions (`housePos`) | 0.01″ for Sun to Pluto at latitudes 16°, −34°, 52° and 66°, 1950–2050, every system (Koch at 66°: 0.05″); on a grid of 14 latitudes from −89° to 89°, within 0.00001 house wherever both give a position | Differences by choice: for Sripati, SE returned 1.0 for the bodies in house 12 that were checked, where we return the position; Placidus, Koch and Polich–Page throw where the system has no answer, where SE sometimes returns a substitute value. |
| E18 | Ascendant, MC and cusps inside the polar circles | resolved: 0.00001° on the same grid, every system | When the rising point falls behind the MC, SE takes the opposite point as Ascendant (for Regiomontanus, Campanus and Polich–Page it turns the MC too), and Placidus and Koch become Porphyry. Found by black-box comparison and now done here. As in SE, `housePos` for those three systems still counts from the unturned MC. |
| E19 | Crossings (`crossing`, `moonNodeCrossing`) | Sun 0.055 s, Moon 0.005 s, node crossings 0.03 s and 0.015″ (49 dates 1950–2050, tropical and sidereal) | Differences of the positions (E2). The body is on the longitude to 0.0003″ at the moment found. |
| E20 | Places from the Sun or a planet (`helctr`, `calcFrom`) | up to 0.3″; the geometric places (`truePos`) agree as in E1 and E2 | Light time: we take it to the centre the place is seen from. |
| E21 | Speed of distance | small | SE's leaves out the change of the light time; ours is the derivative of the distance given. |
| E22 | Orbital elements, nodes and apsides | periods differ by the planet's own mass; mean elements of Saturn and Neptune slightly | Ours count the planet's mass (DE440's GM). Mean elements after Simon et al. 1994. `distanceRange`: SE's present distance is that of the Earth–Moon barycentre. |
| E23 | Phase of the Sun | 1 here, 0 in SE | By choice: the Sun is fully lit. |
| E24 | Houses | `noNut` agrees (mean equator, equinox and sidereal time). Horizontal houses in the tropics and southern `housePos`, Gauquelin and Treindl's Sunshine inside the polar circles, speeds of Porphyry cusps, and whole signs or angles on a projected plane differ | Ours follow the system's definition, and speeds are the cusps' own derivatives. |
| E25 | Refracted rise and set | ~2 s | Horizon refraction 0.564° here (Saemundsson, the same law as `azalt`), 0.559–0.560° in SE. Through a horizon below the horizontal SE applies none. A Moon rise two days off is found where SE reports none. |
| E26 | UTC of a UT1 moment | 0.07 s | ΔT (E12). TT from UTC is exact. |
| E27 | First and last contact of solar eclipses with the Earth | up to ~160 s | Checked on 8 April 2005 with NASA's Besselian elements (17:51:17.5, 23:20:26.9): ours within 0.4–0.8 s, SE 14 s off. |
| E28 | Solar eclipses, other values | Greatest eclipse within 0.0003° of the shadow axis; path ~4 km wider than NASA's; obscuration at most 1, in SE above 1 in totality | One lunar radius, k = 0.2725076, throughout; NASA takes 0.272281 for the umbra. Local rise and set during an eclipse are the upper limb's. |
| E29 | Occultations | three partial ones by planets that SE skips (Jupiter, JD 2452053.82; Saturn, JD 2462953.54); a star never covered from a place is given up after some 80 years | Every conjunction is examined. Also given, which SE leaves out: the limits of umbra and penumbra, and the turning points of hybrid eclipses. |
| E30 | Lunar eclipses | magnitude within 0.0005 (1.3245; NASA 1.3246, SE 1.3249 for the same eclipse) | Shadow enlarged by 1.01 (Danjon). Saros series and members of all eclipses: no mismatch. |
| E31 | Limiting magnitude | +0.27 by day, −0.6 at night against SE | Both follow Schaefer; the constants of the sky and of the haze (scale height 1.5 km here, about 3.7 km in SE) differ. |
| E32 | Heliacal events | same day or one day; Mercury and Venus up to 2, Mars 2–3 days | E31. The real uncertainty is no smaller. |
| E33 | Hypothetical bodies | ≤ 3·10⁻⁷°; Nibiru 1.2·10⁻⁵°, Vulcan 2.4·10⁻⁵° | Precession of their equinoxes. Kronos's semi-major axis is 64.81690, as SE uses; its manual has two digits swapped. |
| E34 | Asteroids, 1900–2050 | ≤ 0.0014°; Pholus 0.016° | Newer orbits: ours agree with JPL Horizons (≤ 0.1″). |
| E35 | Asteroids, far eras | Ceres to Vesta ≤ 0.1° over 6,500 years; Chiron ≤ 0.03° to AD 4000, then 0.3–0.8°; Pholus ≤ 0.02° to AD 4900, 0.18° at 2620 BCE | Chaotic orbits: small differences of the starting orbit grow at each approach to Saturn. |
| E36 | Magnitude of Chiron | 0.95 | JPL's present H = 5.55. |
| E37 | Heliocentric crossings (`helioCrossing`) | geometric: ≤ 0.05 s for Mercury to Mars, 0.4 s for Jupiter and Saturn, 12 minutes for Uranus, 6 for Neptune and 22 s for Pluto, 7 minutes for Chiron; apparent: up to 4 s more | Differences of the positions (E1, E20): Uranus moves 0.012° a day. At the moment found, the body is on the longitude to 0.0001″. |

## Formulas (13,141 BCE – AD 17,139)

Apparent geocentric longitudes by formula against the packs, 3,500 random moments per body, 500 in each of
seven spans (rms in the worst span / greatest anywhere):

| Body | rms | greatest | | Body | rms | greatest |
|---|---|---|---|---|---|---|
| Sun | 0.05″ | 0.16″ | | Saturn | 0.32″ | 1.24″ |
| Moon | 0.57″ | 2.1″ | | Uranus | 0.17″ | 0.58″ |
| Mercury | 0.05″ | 0.24″ | | Neptune | 0.17″ | 0.62″ |
| Venus | 0.11″ | 0.83″ | | Pluto | 0.11″ | 0.42″ |
| Mars | 0.07″ | 0.53″ | | True node | 4.9″ | 21″ |
| Jupiter | 0.32″ | 1.05″ | | Osculating apogee | 18″ | 99″ |

With 1,200 more moments in the century around each join and at each end: Moon up to 3.0″, Venus 1.2″; in the
very first and last decades Neptune 1.9″, Jupiter 1.9″, Saturn 2.2″; at the joins every planet below 1″. Seven
solar and seven lunar eclipses across the span: greatest eclipse within 2 s, same kind. Equinoxes within 2 s,
sunrise within 0.01 s, the Ascendant identical.

Swiss Ephemeris' Moshier mode, which covers 3000 BCE – AD 3000, against the same packs (geometric longitudes, 400 moments per span, greatest
difference): AD 1000–3000 Moon 12″, Jupiter 2.9″, Pluto 30″, others up to 10″; 1000 BCE – AD 1000 Moon 179″;
3000–1000 BCE Moon 581″, Mars 2,360″. Much of that is the age of its source, JPL DE404 (1990s), above all
the Moon's tidal acceleration; and its inner planets are fitted from 1350 BCE only.

## JPL kernels

Read against JPL Horizons at TT 2460000.5, astrometric: Io, Callisto and Jupiter's centre from
`jup365.bsp` 0.0003″; Phobos and Mars's centre (`mar099.bsp`), Charon and Pluto's centre (`plu060.bsp`)
below 0.0001″; Eros from a Horizons file below 0.001″. These files are of SPK
types 2 (moons) and 21 (Horizons); type 3 is tested on a kernel made for the purpose, and type 1 is type
21 with a fixed table width.

## Our integration of Chiron and Pholus

Beyond the years Horizons gives (1600–2500) their orbits are integrated here
(`tool/integrate.dart`, Gauss–Legendre of order 16, with the packs' planets). Over 1600–2500 it follows
Horizons to 0.04″ (Pholus) and 0.8″ (Chiron).

**Sunrise and TRUEPOS:** this package honours the TRUEPOS flag in rise/set calculations (as Swiss Ephemeris 2.02 did; 2.10 ignores it), which reproduces the reference chart's published sunrise, sunset and janma ghatis exactly.

