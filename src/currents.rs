// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

//! Global surface & equatorial subsurface ocean circulation catalog, calm RK2 ribbon engine,
//! and spherical RK4 Lagrangian drifter trajectory & dispersion analyzer.

use crate::coastlines::WorldLandMask;
use crate::enso::{climatological_sst_c, spatial_sst_anomaly_historical};
use crate::spilhaus::lonlat_to_spilhaus_norm;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ThermalRegime {
    Warm,
    Cold,
    SubsurfaceEquatorial,
    Circumpolar,
}

#[derive(Debug, Clone)]
pub struct MajorCurrent {
    pub id: &'static str,
    pub name: &'static str,
    pub basin: &'static str,
    pub regime: ThermalRegime,
    pub transport_sv: &'static str,
    pub peak_speed_ms: f64,
    pub focus_lon_deg: f64,
    pub focus_lat_deg: f64,
    pub enso_response: &'static str,
    pub source_title: &'static str,
    pub source_url: &'static str,
    /// Polyline spine `(lon_deg, lat_deg)` driving ribbon jet intensification.
    pub waypoints: &'static [(f64, f64)],
}

pub const MAJOR_CURRENTS: &[MajorCurrent] = &[
    MajorCurrent {
        id: "acc",
        name: "Antarctic Circumpolar Current (ACC)",
        basin: "Southern Ocean",
        regime: ThermalRegime::Circumpolar,
        transport_sv: "135 Sv (Drake Passage) – 147 Sv (S. of Tasmania)",
        peak_speed_ms: 1.05,
        focus_lon_deg: -65.0,
        focus_lat_deg: -58.0,
        enso_response: "Southern Annular Mode & Rossby wave teleconnection shifts frontal meanders.",
        source_title: "Antarctic Circumpolar Current — Orsi et al. / Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Antarctic_Circumpolar_Current",
        waypoints: &[
            (-180.0, -56.0), (-120.0, -58.0), (-65.0, -58.5), (-20.0, -53.0),
            (30.0, -50.0), (90.0, -52.0), (147.0, -54.0), (180.0, -56.0),
        ],
    },
    MajorCurrent {
        id: "gulf_stream",
        name: "Gulf Stream & North Atlantic Drift",
        basin: "North Atlantic",
        regime: ThermalRegime::Warm,
        transport_sv: "30 Sv (Florida Strait) – 150 Sv (55°W)",
        peak_speed_ms: 2.50,
        focus_lon_deg: -72.0,
        focus_lat_deg: 35.5,
        enso_response: "Subtle winter jet-stream & NAO modulation following strong Pacific El Niño winters.",
        source_title: "NOAA National Ocean Service — Boundary Currents",
        source_url: "https://oceanservice.noaa.gov/education/tutorial_currents/04currents3.html",
        waypoints: &[
            (-81.0, 25.0), (-79.0, 30.0), (-74.0, 35.5), (-63.0, 40.0), (-45.0, 44.5), (-20.0, 52.0), (4.0, 62.0),
        ],
    },
    MajorCurrent {
        id: "kuroshio",
        name: "Kuroshio Current & Extension",
        basin: "North Pacific",
        regime: ThermalRegime::Warm,
        transport_sv: "25 Sv (Luzon) – 65 Sv (SE of Japan)",
        peak_speed_ms: 2.20,
        focus_lon_deg: 138.0,
        focus_lat_deg: 33.0,
        enso_response: "NEC bifurcation latitude shifts northward during El Niño, modulating Kuroshio intrusion.",
        source_title: "Kuroshio Current — Wikipedia / JMA",
        source_url: "https://en.wikipedia.org/wiki/Kuroshio_Current",
        waypoints: &[
            (123.0, 18.0), (124.5, 24.0), (131.0, 30.5), (139.5, 34.8), (152.0, 36.0), (172.0, 38.0),
        ],
    },
    MajorCurrent {
        id: "agulhas",
        name: "Agulhas Current & Retroflection",
        basin: "Southwest Indian",
        regime: ThermalRegime::Warm,
        transport_sv: "70 Sv net (95–136 Sv peak at Agulhas Bank)",
        peak_speed_ms: 2.45,
        focus_lon_deg: 27.0,
        focus_lat_deg: -35.0,
        enso_response: "Coupled to Indian Ocean Dipole & Indonesian Throughflow heat supply.",
        source_title: "Agulhas Current — Bryden et al. / Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Agulhas_Current",
        waypoints: &[
            (38.0, -20.0), (33.0, -28.0), (27.5, -34.0), (20.5, -38.5), (26.0, -40.5), (42.0, -41.0),
        ],
    },
    MajorCurrent {
        id: "necc_pacific",
        name: "Pacific North Equatorial Countercurrent (NECC)",
        basin: "Equatorial Pacific",
        regime: ThermalRegime::Warm,
        transport_sv: "20–25 Sv (21 Sv West, 14.2 Sv Central, 12 Sv East)",
        peak_speed_ms: 1.15,
        focus_lon_deg: -145.0,
        focus_lat_deg: 6.5,
        enso_response: "STRONGLY INTENSIFIES (+45% to +80%) during El Niño, surging warm pool water east.",
        source_title: "Equatorial Counter Current — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Equatorial_Counter_Current",
        waypoints: &[
            (132.0, 6.5), (160.0, 6.8), (-170.0, 7.0), (-140.0, 7.2), (-110.0, 7.5), (-85.0, 7.2),
        ],
    },
    MajorCurrent {
        id: "cromwell_euc",
        name: "Cromwell Current (Equatorial Undercurrent)",
        basin: "Equatorial Pacific (91–200 m depth)",
        regime: ThermalRegime::SubsurfaceEquatorial,
        transport_sv: "Up to 30 Sv along 20°C thermocline core",
        peak_speed_ms: 1.50,
        focus_lon_deg: -125.0,
        focus_lat_deg: 0.0,
        enso_response: "Weakens sharply when eastern Pacific sea-level slope flattens during peak El Niño.",
        source_title: "Cromwell Current — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Cromwell_Current",
        waypoints: &[
            (152.0, 0.0), (180.0, 0.0), (-150.0, 0.0), (-120.0, 0.0), (-92.0, -0.3),
        ],
    },
    MajorCurrent {
        id: "sec_pacific",
        name: "Pacific South Equatorial Current (SEC)",
        basin: "Tropical Pacific",
        regime: ThermalRegime::Warm,
        transport_sv: "25–55 Sv westward trade-wind limb",
        peak_speed_ms: 1.10,
        focus_lon_deg: -140.0,
        focus_lat_deg: -3.5,
        enso_response: "WEAKENS & REVERSES in central-western Pacific under El Niño westerly wind bursts; accelerates in La Niña.",
        source_title: "NOAA PMEL — ENSO & South Equatorial Current",
        source_url: "https://www.pmel.noaa.gov/elnino/featured-publication/enso-and-short-term-variability-south-equatorial-current-entering-coral-sea/",
        waypoints: &[
            (-86.0, -4.0), (-115.0, -3.5), (-145.0, -3.0), (-175.0, -3.5), (158.0, -6.0),
        ],
    },
    MajorCurrent {
        id: "nec_pacific",
        name: "Pacific North Equatorial Current (NEC)",
        basin: "North Pacific",
        regime: ThermalRegime::Warm,
        transport_sv: "30–45 Sv westward (>12,000 km span)",
        peak_speed_ms: 0.75,
        focus_lon_deg: -155.0,
        focus_lat_deg: 14.0,
        enso_response: "Bifurcates off Luzon into Kuroshio and Mindanao (13–39 Sv); shifts north during El Niño.",
        source_title: "Mindanao & North Equatorial Current — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Mindanao_Current",
        waypoints: &[
            (-112.0, 15.0), (-145.0, 14.5), (-178.0, 14.0), (152.0, 13.8), (127.0, 14.2),
        ],
    },
    MajorCurrent {
        id: "humboldt",
        name: "Humboldt (Peru) Current",
        basin: "Southeast Pacific",
        regime: ThermalRegime::Cold,
        transport_sv: "15–20 Sv broad coastal upwelling (~900 km wide)",
        peak_speed_ms: 0.65,
        focus_lon_deg: -78.0,
        focus_lat_deg: -18.0,
        enso_response: "UPWELLING COLLAPSES during strong El Niño as warm water deepens the 20°C isotherm off Peru.",
        source_title: "NOAA National Ocean Service — Boundary Currents",
        source_url: "https://oceanservice.noaa.gov/education/tutorial_currents/04currents3.html",
        waypoints: &[
            (-75.0, -42.0), (-73.5, -30.0), (-77.0, -18.0), (-81.5, -6.0),
        ],
    },
    MajorCurrent {
        id: "california",
        name: "California Current",
        basin: "Northeast Pacific (Oregon to Baja)",
        regime: ThermalRegime::Cold,
        transport_sv: "10–14 Sv eastern boundary limb",
        peak_speed_ms: 0.55,
        focus_lon_deg: -125.5,
        focus_lat_deg: 41.0,
        enso_response: "Coastally trapped El Niño Kelvin waves raise sea level (~15 cm) and suppress cold PNW/California upwelling.",
        source_title: "NOAA Fisheries — West Coast El Niño Ocean Indicators",
        source_url: "https://www.fisheries.noaa.gov/feature-story/ocean-indicators-were-tracking-el-ninos-arrival-west-coast",
        waypoints: &[
            (-130.0, 48.0), (-125.8, 44.0), (-123.5, 37.0), (-119.5, 31.0), (-114.0, 23.0),
        ],
    },
    MajorCurrent {
        id: "itf",
        name: "Indonesian Throughflow (ITF)",
        basin: "Maritime Continent (Pacific -> Indian)",
        regime: ThermalRegime::Warm,
        transport_sv: "~15 Sv (12.7 Sv Makassar + Lifamatola per INSTANT)",
        peak_speed_ms: 1.20,
        focus_lon_deg: 118.5,
        focus_lat_deg: -8.5,
        enso_response: "Decreases during El Niño as Western Pacific sea surface height drops; strengthens in La Niña.",
        source_title: "Indonesian Throughflow — INSTANT / Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Indonesian_Throughflow",
        waypoints: &[
            (126.0, 4.0), (119.0, -2.0), (116.5, -9.0), (105.0, -13.0), (80.0, -15.0),
        ],
    },
    MajorCurrent {
        id: "eac",
        name: "East Australian Current (EAC)",
        basin: "Southwest Pacific",
        regime: ThermalRegime::Warm,
        transport_sv: "22–30 Sv (vigorous Tasman eddy shedding)",
        peak_speed_ms: 1.80,
        focus_lon_deg: 154.0,
        focus_lat_deg: -29.0,
        enso_response: "Separation latitude (~31°S–33°S) and Tasman Sea heatwaves covary with ENSO.",
        source_title: "Ocean Gyres & Boundary Currents — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Ocean_gyre",
        waypoints: &[
            (153.0, -16.0), (154.2, -25.0), (152.5, -33.0), (158.0, -37.0), (170.0, -38.0),
        ],
    },
    MajorCurrent {
        id: "brazil",
        name: "Brazil Current",
        basin: "South Atlantic",
        regime: ThermalRegime::Warm,
        transport_sv: "16.2 Sv (meets Malvinas Current at 38°S)",
        peak_speed_ms: 1.10,
        focus_lon_deg: -44.0,
        focus_lat_deg: -26.0,
        enso_response: "Modulated by South Atlantic subtropical high anomalies during extreme ENSO events.",
        source_title: "Western Boundary Transport Comparison — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/Agulhas_Current",
        waypoints: &[
            (-34.5, -8.0), (-38.0, -18.0), (-45.0, -27.0), (-53.0, -37.5), (-35.0, -40.0),
        ],
    },
    MajorCurrent {
        id: "benguela",
        name: "Benguela Current",
        basin: "Southeast Atlantic",
        regime: ThermalRegime::Cold,
        transport_sv: "15–20 Sv upwelling + Agulhas Rings (3–9 Sv)",
        peak_speed_ms: 0.65,
        focus_lon_deg: 12.0,
        focus_lat_deg: -24.0,
        enso_response: "Receives warm-core Agulhas Rings and feeds the Atlantic South Equatorial Current.",
        source_title: "South Atlantic Gyre — Wikipedia",
        source_url: "https://en.wikipedia.org/wiki/South_Atlantic_Gyre",
        waypoints: &[
            (17.0, -34.0), (13.0, -25.0), (10.0, -15.0), (-5.0, -8.0), (-25.0, -5.0),
        ],
    },
];

/// Evaluates the ENSO-coupled surface velocity `(u_east_ms, v_north_ms)` at `(lon_deg, lat_deg)`.
///
/// Excludes subsurface currents (`ThermalRegime::SubsurfaceEquatorial`, such as the
/// Cromwell Equatorial Undercurrent at `91–200 m`) so surface drifters and maps remain
/// physically faithful to the mixed-layer surface ocean.
pub fn sample_velocity_ms(lon_deg: f64, lat_deg: f64, oni: f64) -> (f64, f64) {
    sample_velocity_at_depth_ms(lon_deg, lat_deg, oni, false)
}

/// Evaluates the ENSO-coupled velocity `(u_east_ms, v_north_ms)` at `(lon_deg, lat_deg)`
/// with optional inclusion of equatorial subsurface undercurrents (`include_subsurface`).
pub fn sample_velocity_at_depth_ms(
    lon_deg: f64,
    lat_deg: f64,
    oni: f64,
    include_subsurface: bool,
) -> (f64, f64) {
    let mut u = 0.0;
    let mut v = 0.0;

    // Broad planetary wind-driven background bands (trades, westerlies, ACC)
    let lat_rad = lat_deg.to_radians();
    if lat_deg < -42.0 && lat_deg > -66.0 {
        let acc = (-0.5 * ((lat_deg + 54.0) / 6.5).powi(2)).exp();
        u += 0.72 * acc;
    } else if lat_deg.abs() < 44.0 {
        // Trade winds & mid-latitude westerly drift
        u += -0.28 * (3.2 * lat_rad).cos() * lat_rad.cos();
    }

    // Add Gaussian jet filaments along major currents (taking minimum-distance segment per current
    // to eliminate shared-vertex Gaussian double-counting, with cos(lat) spherical metric weighting).
    for cur in MAJOR_CURRENTS {
        if !include_subsurface && cur.regime == ThermalRegime::SubsurfaceEquatorial {
            continue;
        }
        let mut scale = 1.0;
        if cur.id == "sec_pacific" {
            // Weakens & reverses in western/central Pacific during strong El Niño
            scale = (1.0 - 0.52 * oni).clamp(-0.65, 1.85);
        } else if cur.id == "necc_pacific" {
            scale = (1.0 + 0.32 * oni).clamp(0.35, 2.1);
        } else if cur.id == "humboldt" || cur.id == "california" {
            scale = (1.0 - 0.22 * oni).clamp(0.35, 1.5);
        } else if cur.id == "itf" {
            scale = (1.0 - 0.18 * oni).clamp(0.45, 1.45);
        }

        let mut best_seg: Option<(f64, f64, f64)> = None;
        for seg in cur.waypoints.windows(2) {
            let (mut x0, y0) = seg[0];
            let (mut x1, y1) = seg[1];
            // Unwrap dateline
            if (x1 - x0).abs() > 180.0 {
                if x1 < x0 {
                    x1 += 360.0;
                } else {
                    x0 += 360.0;
                }
            }
            let mut px = lon_deg;
            if (px - 0.5 * (x0 + x1)) > 180.0 {
                px -= 360.0;
            } else if (px - 0.5 * (x0 + x1)) < -180.0 {
                px += 360.0;
            }

            let dx = x1 - x0;
            let dy = y1 - y0;
            let mid_cos = (0.5 * (y0 + y1)).to_radians().cos().max(0.15);
            let dx_m = dx * mid_cos;
            let dy_m = dy;
            let len2_m = dx_m * dx_m + dy_m * dy_m + 1.0e-6;
            let t = (((px - x0) * mid_cos * dx_m + (lat_deg - y0) * dy_m) / len2_m).clamp(0.0, 1.0);
            let cx = x0 + t * dx;
            let cy = y0 + t * dy;
            let dist2 = ((px - cx) * lat_rad.cos()).powi(2) + (lat_deg - cy).powi(2);

            if best_seg.map(|(bd, _, _)| dist2 < bd).unwrap_or(true) {
                best_seg = Some((dist2, dx_m, dy_m));
            }
        }

        if let Some((dist2, dx_m, dy_m)) = best_seg {
            let sigma2 = 34.0; // ~5.8 deg jet half-width
            if dist2 < 4.5 * sigma2 {
                let w = (-0.5 * dist2 / sigma2).exp();
                let norm_m = (dx_m * dx_m + dy_m * dy_m).sqrt().max(1.0e-4);
                let speed = 0.62 * cur.peak_speed_ms * scale * w;
                u += speed * (dx_m / norm_m);
                v += speed * (dy_m / norm_m);
            }
        }
    }

    (u.clamp(-2.6, 2.6), v.clamp(-2.6, 2.6))
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CurrentModulationRow {
    pub id: String,
    pub name: String,
    pub basin: String,
    pub regime: String,
    pub focus_lon_deg: f64,
    pub focus_lat_deg: f64,
    pub neutral_speed_ms: f64,
    pub active_speed_ms: f64,
    pub speed_delta_ms: f64,
    pub speed_ratio_pct: f64,
    pub active_u_ms: f64,
    pub active_v_ms: f64,
    pub specific_ke_m2_s2: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CurrentEnsoBudget {
    pub oni_celsius: f64,
    pub mean_surface_speed_ms: f64,
    pub total_surface_ke_m2_s2: f64,
    pub rows: Vec<CurrentModulationRow>,
}

fn regime_label(r: ThermalRegime) -> &'static str {
    match r {
        ThermalRegime::Warm => "Warm",
        ThermalRegime::Cold => "Cold",
        ThermalRegime::SubsurfaceEquatorial => "Subsurface",
        ThermalRegime::Circumpolar => "Circumpolar",
    }
}

/// Evaluates core velocity, ENSO modulation delta vs. neutral (`ONI = 0.0`), and
/// specific kinetic energy `0.5 * |V|^2` across all 14 `MAJOR_CURRENTS`.
pub fn compute_current_enso_budget(oni: f64) -> CurrentEnsoBudget {
    let mut rows = Vec::with_capacity(MAJOR_CURRENTS.len());
    let mut surf_speed_sum = 0.0_f64;
    let mut surf_ke_sum = 0.0_f64;
    let mut surf_count = 0_usize;

    for cur in MAJOR_CURRENTS {
        let include_sub = cur.regime == ThermalRegime::SubsurfaceEquatorial;
        let (nu, nv) = sample_velocity_at_depth_ms(cur.focus_lon_deg, cur.focus_lat_deg, 0.0, include_sub);
        let (au, av) = sample_velocity_at_depth_ms(cur.focus_lon_deg, cur.focus_lat_deg, oni, include_sub);
        let n_spd = nu.hypot(nv);
        let a_spd = au.hypot(av);
        let ke = 0.5 * (au * au + av * av);
        if !include_sub {
            surf_speed_sum += a_spd;
            surf_ke_sum += ke;
            surf_count += 1;
        }
        rows.push(CurrentModulationRow {
            id: cur.id.to_string(),
            name: cur.name.to_string(),
            basin: cur.basin.to_string(),
            regime: regime_label(cur.regime).to_string(),
            focus_lon_deg: cur.focus_lon_deg,
            focus_lat_deg: cur.focus_lat_deg,
            neutral_speed_ms: (n_spd * 1000.0).round() / 1000.0,
            active_speed_ms: (a_spd * 1000.0).round() / 1000.0,
            speed_delta_ms: ((a_spd - n_spd) * 1000.0).round() / 1000.0,
            speed_ratio_pct: (((a_spd / n_spd.max(1e-6)) * 100.0) * 10.0).round() / 10.0,
            active_u_ms: (au * 1000.0).round() / 1000.0,
            active_v_ms: (av * 1000.0).round() / 1000.0,
            specific_ke_m2_s2: (ke * 10000.0).round() / 10000.0,
        });
    }

    CurrentEnsoBudget {
        oni_celsius: oni,
        mean_surface_speed_ms: if surf_count > 0 {
            ((surf_speed_sum / surf_count as f64) * 1000.0).round() / 1000.0
        } else {
            0.0
        },
        total_surface_ke_m2_s2: (surf_ke_sum * 10000.0).round() / 10000.0,
        rows,
    }
}

impl CurrentEnsoBudget {
    pub fn to_json_pretty(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "id,name,basin,regime,focus_lon_deg,focus_lat_deg,neutral_speed_ms,active_speed_ms,speed_delta_ms,speed_ratio_pct,active_u_ms,active_v_ms,specific_ke_m2_s2\n",
        );
        for r in &self.rows {
            out.push_str(&format!(
                "{},\"{}\",\"{}\",{},{:.1},{:.1},{:.3},{:.3},{:+.3},{:.1},{:+.3},{:+.3},{:.4}\n",
                r.id,
                r.name.replace('"', "\"\""),
                r.basin.replace('"', "\"\""),
                r.regime,
                r.focus_lon_deg,
                r.focus_lat_deg,
                r.neutral_speed_ms,
                r.active_speed_ms,
                r.speed_delta_ms,
                r.speed_ratio_pct,
                r.active_u_ms,
                r.active_v_ms,
                r.specific_ke_m2_s2,
            ));
        }
        out
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LagrangianDrifterReport {
    pub label: String,
    pub year: i32,
    pub season_index: usize,
    pub oni_celsius: f64,
    pub start_lon_deg: f64,
    pub start_lat_deg: f64,
    pub final_lon_deg: f64,
    pub final_lat_deg: f64,
    pub spilhaus_start_uv: [f64; 2],
    pub spilhaus_end_uv: [f64; 2],
    pub requested_days: f64,
    pub elapsed_days: f64,
    pub beached: bool,
    pub total_distance_km: f64,
    pub net_displacement_km: f64,
    pub tortuosity: f64,
    pub mean_speed_ms: f64,
    pub peak_speed_ms: f64,
    pub sst_start_c: f64,
    pub sst_final_c: f64,
    pub delta_sst_c: f64,
    pub waypoints: Vec<[f64; 2]>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LagrangianEnsembleRow {
    pub id: String,
    pub name: String,
    pub basin: String,
    pub start_lon_deg: f64,
    pub start_lat_deg: f64,
    pub final_lon_deg: f64,
    pub final_lat_deg: f64,
    pub neutral_distance_km: f64,
    pub active_distance_km: f64,
    pub distance_delta_km: f64,
    pub active_net_displacement_km: f64,
    pub active_mean_speed_ms: f64,
    pub active_delta_sst_c: f64,
    pub elapsed_days: f64,
    pub beached: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LagrangianEnsembleReport {
    pub year: i32,
    pub season_index: usize,
    pub oni_celsius: f64,
    pub requested_days: f64,
    pub dt_hours: f64,
    pub mean_active_distance_km: f64,
    pub mean_neutral_distance_km: f64,
    pub rows: Vec<LagrangianEnsembleRow>,
}

fn wrap_lon_180(lon: f64) -> f64 {
    (lon + 180.0).rem_euclid(360.0) - 180.0
}

/// Great-circle Haversine distance (`km`) on a spherical Earth (`R = 6,371.0 km`).
pub fn haversine_km(lon1_deg: f64, lat1_deg: f64, lon2_deg: f64, lat2_deg: f64) -> f64 {
    let r_km = 6_371.0_f64;
    let p1 = lat1_deg.to_radians();
    let p2 = lat2_deg.to_radians();
    let dp = (lat2_deg - lat1_deg).to_radians();
    let dl = (lon2_deg - lon1_deg).to_radians();
    let a = (0.5 * dp).sin().powi(2) + p1.cos() * p2.cos() * (0.5 * dl).sin().powi(2);
    2.0 * r_km * a.clamp(0.0, 1.0).sqrt().asin()
}

fn spherical_deg_per_sec(lon_deg: f64, lat_deg: f64, oni: f64) -> (f64, f64, f64) {
    let (u, v) = sample_velocity_ms(lon_deg, lat_deg, oni);
    let speed = (u * u + v * v).sqrt();
    let deg_per_m = 180.0 / (std::f64::consts::PI * 6_371_000.0);
    let cos_lat = lat_deg.to_radians().cos().max(0.15);
    ((u * deg_per_m) / cos_lat, v * deg_per_m, speed)
}

fn eval_total_sst_c(lon_deg: f64, lat_deg: f64, year: i32, season_index: usize, oni: f64) -> f64 {
    climatological_sst_c(lon_deg, lat_deg, season_index)
        + spatial_sst_anomaly_historical(lon_deg, lat_deg, year, season_index, oni)
}

/// Integrates a spherical 4th-order Runge-Kutta (`RK4`) Lagrangian surface drifter trajectory
/// over `days` at step `dt_hours`, halting cleanly upon coastal grounding (`WorldLandMask`).
#[allow(clippy::too_many_arguments)]
pub fn trace_lagrangian_drifter(
    label: &str,
    start_lon_deg: f64,
    start_lat_deg: f64,
    year: i32,
    season_index: usize,
    oni_celsius: f64,
    days: f64,
    dt_hours: f64,
    mask: &WorldLandMask,
) -> LagrangianDrifterReport {
    let req_days = days.clamp(1.0, 365.0);
    let dt_h = dt_hours.clamp(0.5, 24.0);
    let dt_s = dt_h * 3600.0;
    let total_steps = ((req_days * 24.0) / dt_h).round().max(1.0) as usize;
    let sample_every = ((24.0 / dt_h).round() as usize).max(1);

    let mut lon = wrap_lon_180(start_lon_deg);
    let mut lat = start_lat_deg.clamp(-84.0, 84.0);
    let (su, sv) = lonlat_to_spilhaus_norm(lon, lat);
    let sst_start = eval_total_sst_c(lon, lat, year, season_index, oni_celsius);

    let mut waypoints = vec![[(lon * 1000.0).round() / 1000.0, (lat * 1000.0).round() / 1000.0]];
    let mut total_dist_km = 0.0_f64;
    let mut peak_speed_ms = 0.0_f64;
    let mut elapsed_steps = 0_usize;
    let mut beached = mask.is_land(lon, lat);

    if !beached {
        for step in 1..=total_steps {
            let (k1_x, k1_y, s1) = spherical_deg_per_sec(lon, lat, oni_celsius);
            let (k2_x, k2_y, _) = spherical_deg_per_sec(
                wrap_lon_180(lon + 0.5 * dt_s * k1_x),
                (lat + 0.5 * dt_s * k1_y).clamp(-84.0, 84.0),
                oni_celsius,
            );
            let (k3_x, k3_y, _) = spherical_deg_per_sec(
                wrap_lon_180(lon + 0.5 * dt_s * k2_x),
                (lat + 0.5 * dt_s * k2_y).clamp(-84.0, 84.0),
                oni_celsius,
            );
            let (k4_x, k4_y, _) = spherical_deg_per_sec(
                wrap_lon_180(lon + dt_s * k3_x),
                (lat + dt_s * k3_y).clamp(-84.0, 84.0),
                oni_celsius,
            );

            let mut next_lon = wrap_lon_180(lon + (dt_s / 6.0) * (k1_x + 2.0 * k2_x + 2.0 * k3_x + k4_x));
            let mut next_lat = (lat + (dt_s / 6.0) * (k1_y + 2.0 * k2_y + 2.0 * k3_y + k4_y)).clamp(-84.0, 84.0);

            if mask.is_land(next_lon, next_lat) {
                // Attempt tangential free-slip coastal deflection before grounding
                if !mask.is_land(next_lon, lat) && (next_lon - lon).abs() > 1e-5 {
                    next_lat = lat;
                } else if !mask.is_land(lon, next_lat) && (next_lat - lat).abs() > 1e-5 {
                    next_lon = lon;
                } else {
                    beached = true;
                    break;
                }
            }

            let step_km = haversine_km(lon, lat, next_lon, next_lat);
            total_dist_km += step_km;
            if s1 > peak_speed_ms {
                peak_speed_ms = s1;
            }
            lon = next_lon;
            lat = next_lat;
            elapsed_steps = step;

            if step % sample_every == 0 || step == total_steps {
                waypoints.push([(lon * 1000.0).round() / 1000.0, (lat * 1000.0).round() / 1000.0]);
            }
        }
    }

    let elapsed_days = (elapsed_steps as f64 * dt_h) / 24.0;
    let net_disp_km = haversine_km(start_lon_deg, start_lat_deg, lon, lat);
    let tortuosity = if net_disp_km > 1.0 {
        total_dist_km / net_disp_km
    } else {
        1.0
    };
    let mean_speed_ms = if elapsed_days > 1e-6 {
        (total_dist_km * 1000.0) / (elapsed_days * 86_400.0)
    } else {
        0.0
    };
    let (eu, ev) = lonlat_to_spilhaus_norm(lon, lat);
    let sst_final = eval_total_sst_c(lon, lat, year, season_index, oni_celsius);

    LagrangianDrifterReport {
        label: label.to_string(),
        year,
        season_index,
        oni_celsius,
        start_lon_deg: (start_lon_deg * 1000.0).round() / 1000.0,
        start_lat_deg: (start_lat_deg * 1000.0).round() / 1000.0,
        final_lon_deg: (lon * 1000.0).round() / 1000.0,
        final_lat_deg: (lat * 1000.0).round() / 1000.0,
        spilhaus_start_uv: [(su * 100000.0).round() / 100000.0, (sv * 100000.0).round() / 100000.0],
        spilhaus_end_uv: [(eu * 100000.0).round() / 100000.0, (ev * 100000.0).round() / 100000.0],
        requested_days: req_days,
        elapsed_days: (elapsed_days * 100.0).round() / 100.0,
        beached,
        total_distance_km: (total_dist_km * 10.0).round() / 10.0,
        net_displacement_km: (net_disp_km * 10.0).round() / 10.0,
        tortuosity: (tortuosity * 1000.0).round() / 1000.0,
        mean_speed_ms: (mean_speed_ms * 1000.0).round() / 1000.0,
        peak_speed_ms: (peak_speed_ms * 1000.0).round() / 1000.0,
        sst_start_c: (sst_start * 100.0).round() / 100.0,
        sst_final_c: (sst_final * 100.0).round() / 100.0,
        delta_sst_c: ((sst_final - sst_start) * 100.0).round() / 100.0,
        waypoints,
    }
}

/// Evaluates 60-day (or user-configured) RK4 Lagrangian surface drift ensembles across all
/// 13 surface `MAJOR_CURRENTS`, comparing Neutral (`ONI = 0.0`) vs. active ENSO transport.
pub fn compute_lagrangian_ensemble_report(
    year: i32,
    season_index: usize,
    oni_celsius: f64,
    days: f64,
    dt_hours: f64,
) -> LagrangianEnsembleReport {
    let mask = WorldLandMask::build();
    let req_days = days.clamp(1.0, 365.0);
    let dt_h = dt_hours.clamp(0.5, 24.0);
    let mut rows = Vec::new();
    let mut sum_active = 0.0_f64;
    let mut sum_neutral = 0.0_f64;

    for cur in MAJOR_CURRENTS {
        if cur.regime == ThermalRegime::SubsurfaceEquatorial {
            continue;
        }
        let is_open_ocean = |x: f64, y: f64| -> bool {
            !mask.is_land(x, y)
                && !mask.is_land(x + 1.0, y)
                && !mask.is_land(x - 1.0, y)
                && !mask.is_land(x, y + 1.0)
                && !mask.is_land(x, y - 1.0)
        };
        let (seed_lon, seed_lat) = if is_open_ocean(cur.focus_lon_deg, cur.focus_lat_deg) {
            (cur.focus_lon_deg, cur.focus_lat_deg)
        } else if let Some(wp) = cur.waypoints.iter().copied().find(|&(wx, wy)| is_open_ocean(wx, wy)) {
            wp
        } else if !mask.is_land(cur.focus_lon_deg, cur.focus_lat_deg) {
            (cur.focus_lon_deg, cur.focus_lat_deg)
        } else {
            cur.waypoints
                .iter()
                .copied()
                .find(|&(wx, wy)| !mask.is_land(wx, wy))
                .unwrap_or((cur.focus_lon_deg, cur.focus_lat_deg))
        };

        let neutral = trace_lagrangian_drifter(
            cur.id, seed_lon, seed_lat, year, season_index, 0.0, req_days, dt_h, &mask,
        );
        let active = trace_lagrangian_drifter(
            cur.id, seed_lon, seed_lat, year, season_index, oni_celsius, req_days, dt_h, &mask,
        );
        sum_active += active.total_distance_km;
        sum_neutral += neutral.total_distance_km;
        rows.push(LagrangianEnsembleRow {
            id: cur.id.to_string(),
            name: cur.name.to_string(),
            basin: cur.basin.to_string(),
            start_lon_deg: active.start_lon_deg,
            start_lat_deg: active.start_lat_deg,
            final_lon_deg: active.final_lon_deg,
            final_lat_deg: active.final_lat_deg,
            neutral_distance_km: neutral.total_distance_km,
            active_distance_km: active.total_distance_km,
            distance_delta_km: ((active.total_distance_km - neutral.total_distance_km) * 10.0)
                .round()
                / 10.0,
            active_net_displacement_km: active.net_displacement_km,
            active_mean_speed_ms: active.mean_speed_ms,
            active_delta_sst_c: active.delta_sst_c,
            elapsed_days: active.elapsed_days,
            beached: active.beached,
        });
    }

    let denom = rows.len().max(1) as f64;
    LagrangianEnsembleReport {
        year,
        season_index,
        oni_celsius,
        requested_days: req_days,
        dt_hours: dt_h,
        mean_active_distance_km: ((sum_active / denom) * 10.0).round() / 10.0,
        mean_neutral_distance_km: ((sum_neutral / denom) * 10.0).round() / 10.0,
        rows,
    }
}

impl LagrangianEnsembleReport {
    pub fn to_json_pretty(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "id,name,basin,start_lon_deg,start_lat_deg,final_lon_deg,final_lat_deg,neutral_distance_km,active_distance_km,distance_delta_km,active_net_displacement_km,active_mean_speed_ms,active_delta_sst_c,elapsed_days,beached\n",
        );
        for r in &self.rows {
            out.push_str(&format!(
                "{},\"{}\",\"{}\",{:.3},{:.3},{:.3},{:.3},{:.1},{:.1},{:+.1},{:.1},{:.3},{:+.2},{:.2},{}\n",
                r.id,
                r.name.replace('"', "\"\""),
                r.basin.replace('"', "\"\""),
                r.start_lon_deg,
                r.start_lat_deg,
                r.final_lon_deg,
                r.final_lat_deg,
                r.neutral_distance_km,
                r.active_distance_km,
                r.distance_delta_km,
                r.active_net_displacement_km,
                r.active_mean_speed_ms,
                r.active_delta_sst_c,
                r.elapsed_days,
                r.beached
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sec_reverses_and_necc_accelerates_under_super_el_nino() {
        let (u_sec_lanina, _) = sample_velocity_ms(-150.0, -3.2, -1.8);
        let (u_sec_super, _) = sample_velocity_ms(-150.0, -3.2, 2.5);
        assert!(u_sec_lanina < -0.5, "SEC should flow strongly west in La Niña");
        assert!(u_sec_super > u_sec_lanina + 0.6, "SEC should weaken/reverse in Super El Niño");

        let (u_necc_neutral, _) = sample_velocity_ms(-145.0, 7.0, 0.0);
        let (u_necc_super, _) = sample_velocity_ms(-145.0, 7.0, 2.5);
        assert!(u_necc_super > u_necc_neutral, "NECC must intensify eastward in El Niño");
    }

    #[test]
    fn surface_velocity_excludes_cromwell_euc_and_gives_westward_sec() {
        let (u_surf, _v_surf) = sample_velocity_ms(-150.0, -3.0, 0.0);
        assert!(
            u_surf < -0.35,
            "Surface sample at (-150, -3, 0.0) must exclude Cromwell EUC and yield net westward SEC (got u={u_surf:.3})"
        );
        let (u_sub, _) = sample_velocity_at_depth_ms(-150.0, 0.0, 0.0, true);
        let (u_eq_surf, _) = sample_velocity_ms(-150.0, 0.0, 0.0);
        assert!(
            u_sub > u_eq_surf + 0.5,
            "Including subsurface Cromwell EUC should add strong eastward velocity on equator"
        );
    }

    #[test]
    fn current_enso_budget_tracks_all_14_currents_and_exports_csv_json() {
        let el_nino = compute_current_enso_budget(2.5);
        let neutral = compute_current_enso_budget(0.0);
        assert_eq!(el_nino.rows.len(), MAJOR_CURRENTS.len());
        assert_eq!(el_nino.rows.len(), 14);
        assert!(el_nino.mean_surface_speed_ms > 0.0);
        assert!(el_nino.total_surface_ke_m2_s2 > 0.0);

        let necc_en = el_nino.rows.iter().find(|r| r.id == "necc_pacific").expect("necc");
        let necc_0 = neutral.rows.iter().find(|r| r.id == "necc_pacific").expect("necc");
        assert!(necc_en.active_speed_ms > necc_0.active_speed_ms);
        assert!(necc_en.speed_delta_ms > 0.0);

        let csv = el_nino.to_csv();
        assert!(csv.starts_with("id,name,basin,regime,"));
        assert_eq!(csv.lines().count(), 15);
        let json = el_nino.to_json_pretty().expect("serialize current budget");
        let parsed: CurrentEnsoBudget =
            serde_json::from_str(&json).expect("deserialize current budget");
        assert_eq!(parsed.rows.len(), 14);
    }

    #[test]
    fn lagrangian_rk4_drifter_advects_nino34_westward_in_la_nina_and_eastward_in_super_el_nino() {
        let mask = WorldLandMask::build();
        let ln = trace_lagrangian_drifter("nino34_ln", -145.0, -2.5, 1973, 11, -2.0, 30.0, 6.0, &mask);
        let en = trace_lagrangian_drifter("nino34_en", -145.0, -2.5, 1997, 11, 2.4, 30.0, 6.0, &mask);
        assert!(!ln.beached);
        assert!(!en.beached);
        assert!(ln.total_distance_km > 800.0);
        assert!(ln.final_lon_deg < -145.0, "La Nina SEC should carry drifter west (got {})", ln.final_lon_deg);
        assert!(en.final_lon_deg > ln.final_lon_deg + 10.0, "Super El Nino should shift drifter east relative to La Nina");
    }

    #[test]
    fn lagrangian_ensemble_covers_13_surface_currents_and_exports_csv_json() {
        let rep = compute_lagrangian_ensemble_report(2015, 11, 2.6, 45.0, 6.0);
        assert_eq!(rep.rows.len(), 13);
        assert!(rep.mean_active_distance_km > 500.0);
        for r in &rep.rows {
            assert!(
                r.neutral_distance_km > 50.0 && r.active_distance_km > 5.0 && r.elapsed_days > 1.0,
                "Expected {} ({}, {}) to advect cleanly (neutral={:.1} km, active={:.1} km, days={:.1}, beached={})",
                r.id,
                r.start_lon_deg,
                r.start_lat_deg,
                r.neutral_distance_km,
                r.active_distance_km,
                r.elapsed_days,
                r.beached
            );
        }

        let csv = rep.to_csv();
        assert!(csv.starts_with("id,name,basin,start_lon_deg,"));
        assert_eq!(csv.lines().count(), 14);
        let json = rep.to_json_pretty().expect("serialize lagrangian ensemble");
        let parsed: LagrangianEnsembleReport =
            serde_json::from_str(&json).expect("deserialize lagrangian ensemble");
        assert_eq!(parsed.rows.len(), 13);
    }
}
