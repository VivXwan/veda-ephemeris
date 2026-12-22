# Swiss Ephemeris calls and their counterparts

Every public function of the Swiss Ephemeris 2.10 API, and what does the same here. Methods are those
of `VjEphemeris`; the rest are top-level functions. Bodies, flags and house letters keep their numbers
and letters. Failures throw instead of returning an error text.

| Swiss Ephemeris | Here |
|---|---|
| **Positions** | |
| `swe_calc`, `swe_calc_ut` | `calc`, `calcUt` |
| `swe_calc_pctr` | `calcFrom`, `calcFromUt` |
| `swe_fixstar`, `swe_fixstar2` and their `_ut` forms | `fixstar`, `fixstarUt` |
| `swe_fixstar_mag`, `swe_fixstar2_mag` | `starMagnitude` |
| `swe_nod_aps`, `_ut` | `nodesApsides`, `nodesApsidesUt` |
| `swe_get_orbital_elements` | `orbitalElements`, `orbitalElementsUt` |
| `swe_orbit_max_min_true_distance` | `distanceRange`, `distanceRangeUt` |
| `swe_pheno`, `_ut` | `phenomena`, `phenomenaUt` |
| `swe_set_topo` | `setTopo` |
| `swe_get_planet_name` | `bodyName` |
| **Crossings** | |
| `swe_solcross`, `swe_mooncross`, `_ut` | `crossing`, `crossingUt` (any body, either direction) |
| `swe_mooncross_node`, `_ut` | `moonNodeCrossing`, `moonNodeCrossingUt` |
| `swe_helio_cross`, `_ut` | `helioCrossing`, `helioCrossingUt` |
| **Sidereal** | |
| `swe_set_sid_mode` | `setSidMode`; also `setStarSidMode` for any star |
| `swe_get_ayanamsa` and its `_ex`, `_ut` forms | `getAyanamsa`, `getAyanamsaUt` |
| `swe_get_ayanamsa_name` | `sidModeName` |
| **Houses** | |
| `swe_houses`, `_ex`, `_ex2` | `houses` |
| `swe_houses_armc`, `_ex2` | `housesArmc` |
| `swe_house_pos` | `housePos` |
| `swe_house_name` | `houseSystemName` |
| `swe_gauquelin_sector` | `gauquelinSector` |
| **Eclipses and occultations** | |
| `swe_sol_eclipse_when_glob`, `_when_loc` | `solarEclipse`, `solarEclipseAt` |
| `swe_sol_eclipse_where`, `_how` | `solarEclipseWhere`, `solarEclipseAspect` |
| `swe_lun_occult_when_glob`, `_when_loc`, `_where` | `lunarOccultation`, `occultationAt`, `occultationWhere` (and `occultationAspect`) |
| `swe_lun_eclipse_when`, `_when_loc`, `_how` | `lunarEclipse`, `lunarEclipseAt`, `lunarEclipseAspect` |
| **Horizon** | |
| `swe_rise_trans`, `swe_rise_trans_true_hor` | `riseTrans` |
| `swe_azalt`, `swe_azalt_rev` | `azalt`, `azaltRev` |
| `swe_refrac`, `swe_refrac_extended` | `refrac`, `refracExtended` |
| `swe_set_lapse_rate` | the `lapseRate` argument of `refracExtended` |
| **Visibility** | |
| `swe_heliacal_ut`, `swe_heliacal_pheno_ut` | `heliacalEvent`, `heliacalDetails` |
| `swe_vis_limit_mag` | `visualLimit` |
| `swe_topo_arcus_visionis`, `swe_heliacal_angle` | `SkyModel.arcusVisionis`, `SkyModel.heliacalAngle` |
| **Time** | |
| `swe_julday`, `swe_revjul`, `swe_date_conversion` | `julday`, `revjul`, `isValidDate` |
| `swe_utc_to_jd`, `swe_jdet_to_utc`, `swe_jdut1_to_utc` | `utcToJd`, `ttToUtc`, `ut1ToUtc` |
| `swe_utc_time_zone` | `utcTimeZone` |
| `swe_deltat`, `swe_deltat_ex` | `deltaT` |
| `swe_set_delta_t_userdef` | `setDeltaT` |
| `swe_set_tid_acc`, `swe_get_tid_acc` | `setTidalAcceleration`, `tidalAcceleration` |
| `swe_time_equ`, `swe_lmt_to_lat`, `swe_lat_to_lmt` | `equationOfTime`, `localMeanToApparent`, `localApparentToMean` |
| `swe_sidtime`, `swe_sidtime0` | `siderealTime`, `siderealTimeWith` |
| `swe_day_of_week` | `dayOfWeek` |
| **Arithmetic** | |
| `swe_cotrans`, `swe_cotrans_sp` | `cotrans` |
| `swe_degnorm`, `swe_difdeg2n`, `swe_deg_midp` | `norm360`, `angleDifference`, `angleMidpoint` |
| `swe_split_deg` | `splitSexagesimal` |
| **Data** | |
| `swe_set_ephe_path`, `swe_set_jpl_file` | `VjEphemeris.fromBytes`, `VjeStore.add`, `addKernel` |
| `seorbel.txt` | `defineFictitious` |

No counterpart, on purpose:

- `swe_close`, `swe_get_library_path`, `swe_get_current_file_data`, `swe_version`: about C files and
  handles; a `VjEphemeris` is an ordinary object.
- `swe_set_astro_models`, `swe_get_astro_models`, `swe_set_interpolate_nut`, and the flags for JPL
  Horizons' 1980 nutation: older models. This package has one set of current ones.
- The centisecond and radian helpers (`swe_csnorm`, `swe_difcs2n`, `swe_cs2degstr`, `swe_radnorm`, …):
  integer storage and text formats of C programs.
- Moshier's ephemeris (`SEFLG_MOSEPH`): `VjEphemeris.fromFormulas` and `FormulaUse` do the same with formulas of
  our own; results carry the same bit, as `SeFlag.approximate`.
- The reading of `.se1` files.
