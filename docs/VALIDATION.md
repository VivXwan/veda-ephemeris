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
- All eight house systems and the ARMC: 0.005″.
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
| E4 | True node | 0.02″; 0.10″ with TruePositions off | Osculating node from the inertial Moon state; SE's exact construction in apparent mode is not published. |
| E5 | Obliquity of the ecliptic, far eras (frame rotation about the equinox) | 0.001″ near AD 1000–2000, 0.04″ by 2900, 0.7″ by 4900, 6.5″ by 3000 BCE, 31″ by 10,000 BCE, ~50″ by AD 12,000–16,000 | We use the obliquity implied by the Vondrák 2011 equator and ecliptic poles throughout; SE's obliquity follows IAU 2006 near the present and another model further out. Precession itself agrees. |
| E6 | Topocentric Moon | 0.14″ position, 6″/day speed | Not identified (needs ~0.5 s of Earth rotation, more than any sidereal-time model difference). Topocentric positions are off by default. |
| E7 | Traditional sidereal modes (vs SE) | Fagan/Bradley 0.40″, Lahiri (traditional) 0.14″, KP 0.83″; DeLuce, Usha-Shashi, Hipparchus, Sassanian ≤ 0.02″; Raman, Djwhal Khul, Yukteshwar, Bhasin exact; Aldebaran 15 Ta 0.06″; Galactic Centre 0.17″ | Constant offsets: we apply the published defining values (IAE 1985 for Lahiri with the nutation of the epoch removed; 24°02′31.36″ on 1 Jan 1950; 22.363889° at 1900) and SE evidently uses slightly different constants. Precession itself agrees to 0.001″ from 3000 BCE to AD 3500. The default True Lahiri is star-based and unaffected. |
| E8 | Galactic Centre mode: sidereal positions | up to ~20″ (annual aberration) | SE's own planets in this mode leave out the Galactic Centre's aberration that its ayanamsa includes, so its Lagna and planets disagree with each other; ours use one consistent value. |
| E9 | Solar-system-plane options (Jagannatha ayanamsa; "fixed plane" custom star) | resolved: within the base mode's E7 offset (Fagan 0.4″, Lahiri 0.14″) plus 0.04″ | Implemented: positions in the fixed J2000 frame projected onto the invariable plane (Souami & Souchay 2012), longitude counted from the mode epoch's vernal point on that plane plus the epoch ayanamsa — the convention found by black-box comparison with SE. For the star-anchored Jagannatha the base offset cancels. |
| E10 | Refraction above ~5° altitude; refracted upper-limb rise/set | up to ~6″ at 20–45°; 3–5 s for SunriseDefinition 2/3 | We use Saemundsson (true → apparent) and Bennett (apparent → true); SE agrees exactly near the horizon but uses a variant higher up. Only the non-default ApparentRefraction and SunriseDefinition 2/3 settings touch this. |
| E11 | Moon rise/set | ~1 s | Moon data and parallax treatment; the Sun agrees to 0.004 s. |
| E12 | ΔT outside the observed era | Historical: ±2–4 min around AD 1000 and 0 CE, 4 min at 720 BCE, ~16 min by 10,000 BCE. Future: +0.6 s in 2030, +15 s in 2100, +15 min by 3000 | We use Stephenson, Morrison & Hohenkerk 2016 (with the 2020 addendum) before 1955 — current research — where SE 2.10 still follows Morrison & Stephenson 2004; after the last IERS observation (Dec 2026) we join the trend smoothly onto SMH's long-term parabola, where SE extrapolates more slowly. 1955–2023 agree within 0.05 s (chart A: 40.4317 s vs 40.432 s). The real uncertainty of ΔT is larger than either difference outside ~1600–2030. |
| E13 | Sidereal time (Lagna, cusps) outside 1850–2050 | SE jumps 0.1″ at 1850 and 1.9″ at 2050; after 2050 the gap grows to 13″ by 2400 (Lagna up to 17″); before 1850, 0.01–0.3″ | Inside 1850–2050 both use IAU 2006 GMST + equation of the equinoxes (agreement 0.0035″ on the Lagna over 300 random charts). Outside, SE uses its own long-term formula (Vondrák + Simon et al. mean motion, manual §6.1) whose continuity constants leave those jumps; we use ERA − equation of the origins from the same Vondrák precession and nutation as the planets, joined continuously at both ends, so the Lagna stays consistent with the planets. |

**Sunrise and TRUEPOS:** this package honours the TRUEPOS flag in rise/set calculations (as Swiss Ephemeris 2.02 did; 2.10 ignores it), which reproduces the reference chart's published sunrise, sunset and janma ghatis exactly.

