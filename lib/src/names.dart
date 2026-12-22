// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 Vivaswan
/// Names of the bodies, sidereal modes and house systems.
library;

const Map<int, String> _bodies = {
  0: 'Sun', 1: 'Moon', 2: 'Mercury', 3: 'Venus', 4: 'Mars', 5: 'Jupiter', 6: 'Saturn', 7: 'Uranus',
  8: 'Neptune', 9: 'Pluto', 10: 'Mean node', 11: 'True node', 12: 'Mean apogee', 13: 'Osculating apogee',
  14: 'Earth', 15: 'Chiron', 16: 'Pholus', 17: 'Ceres', 18: 'Pallas', 19: 'Juno', 20: 'Vesta',
  21: 'Natural apogee', 22: 'Natural perigee',
  40: 'Cupido', 41: 'Hades', 42: 'Zeus', 43: 'Kronos', 44: 'Apollon', 45: 'Admetos', 46: 'Vulkanus',
  47: 'Poseidon', 48: 'Transpluto (Isis)', 49: 'Nibiru', 50: 'Harrington\'s planet X', 51: 'Neptune (Leverrier)',
  52: 'Neptune (Adams)', 53: 'Pluto (Lowell)', 54: 'Pluto (Pickering)', 55: 'Vulcan', 56: 'White Moon (Selena)',
  57: 'Proserpina', 58: 'Waldemath\'s dark moon',
  9401: 'Phobos', 9402: 'Deimos', 9499: 'Mars (centre)', 9501: 'Io', 9502: 'Europa', 9503: 'Ganymede', 9504: 'Callisto',
  9505: 'Amalthea', 9599: 'Jupiter (centre)', 9601: 'Mimas', 9602: 'Enceladus', 9603: 'Tethys', 9604: 'Dione',
  9605: 'Rhea', 9606: 'Titan', 9607: 'Hyperion', 9608: 'Iapetus', 9609: 'Phoebe', 9699: 'Saturn (centre)', 9701: 'Ariel',
  9702: 'Umbriel', 9703: 'Titania', 9704: 'Oberon', 9705: 'Miranda', 9799: 'Uranus (centre)', 9801: 'Triton',
  9802: 'Nereid', 9808: 'Proteus', 9899: 'Neptune (centre)', 9901: 'Charon', 9999: 'Pluto (centre)',
};

/// The name of a body number of `calc`, or null for an unknown one.
/// Numbered asteroids (10000 + n) give their number.
String? bodyName(int body) => _bodies[body] ?? (body > 10000 && body < 100000000 ? 'Asteroid ${body - 10000}' : null);

const Map<int, String> _modes = {
  0: 'Fagan/Bradley', 1: 'Lahiri', 2: 'De Luce', 3: 'Raman', 4: 'Usha-Shashi', 5: 'Krishnamurti',
  6: 'Djwhal Khul', 7: 'Yukteshwar', 8: 'J.N. Bhasin', 9: 'Babylonian (Kugler 1)', 10: 'Babylonian (Kugler 2)',
  11: 'Babylonian (Kugler 3)', 12: 'Babylonian (Huber)', 13: 'Babylonian (eta Piscium)',
  14: 'Aldebaran at 15 Taurus', 15: 'Hipparchus', 16: 'Sassanian', 17: 'Galactic Centre at 0 Sagittarius',
  18: 'J2000', 19: 'J1900', 20: 'B1950', 21: 'Surya Siddhanta', 22: 'Surya Siddhanta (mean Sun)',
  23: 'Aryabhata', 24: 'Aryabhata (mean Sun)', 25: 'Surya Siddhanta Revati', 26: 'Surya Siddhanta Citra',
  27: 'True Citra', 28: 'True Revati', 29: 'True Pushya', 30: 'Galactic Centre (Gil Brand)',
  31: 'Galactic equator (IAU 1958)', 32: 'Galactic equator', 33: 'Galactic equator at mid-Mula',
  34: 'Skydram (Mardyks)', 35: 'True Mula (Chandra Hari)', 36: 'Dhruva Galactic Centre mid-Mula (Wilhelm)',
  37: 'Aryabhata 522', 38: 'Babylonian (Britton)', 39: 'Vedic (Sheoran)',
  40: 'Galactic Centre at 0 Capricorn (Cochrane)', 41: 'Galactic equator (Fiorenza)', 42: 'Vettius Valens',
  43: 'Lahiri 1940', 44: 'Lahiri (equinox of 285)', 45: 'Krishnamurti (equinox of 291, Senthilathiban)',
  46: 'Lahiri (ICRC)', 255: 'User-defined',
};

/// The name of a sidereal mode (option bits are ignored), or null.
String? sidModeName(int mode) => _modes[mode & 0xff];

const Map<String, String> _houses = {
  'A': 'Equal', 'B': 'Alcabitius', 'C': 'Campanus', 'D': 'Equal from the MC', 'E': 'Equal',
  'F': 'Carter poli-equatorial', 'G': 'Gauquelin sectors', 'H': 'Horizontal (azimuthal)', 'I': 'Sunshine (Makransky)',
  'i': 'Sunshine (Treindl)', 'J': 'Savard A', 'K': 'Koch', 'L': 'Pullen SD (sinusoidal delta)', 'M': 'Morinus',
  'N': 'Whole sign from Aries', 'O': 'Porphyry', 'P': 'Placidus', 'Q': 'Pullen SR (sinusoidal ratio)',
  'R': 'Regiomontanus', 'S': 'Sripati', 'T': 'Polich-Page (topocentric)', 'U': 'Krusinski-Pisa-Goelzer',
  'V': 'Vehlow equal', 'W': 'Whole sign', 'X': 'Axial rotation (meridian)', 'Y': 'APC',
};

/// The name of a house system letter, or null.
String? houseSystemName(String hsys) => _houses[hsys];
