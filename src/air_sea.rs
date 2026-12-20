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

//! Surface Wind-Driven Ekman Upwelling, Bakun Coastal Upwelling Index (CUI),
//! Sverdrup Interior Meridional Transport, and COARE-style Bulk Air-Sea Heat
//! & Buoyancy Flux Diagnostics in 100% safe Rust.

use crate::enso::{
    climatological_sst_c, spatial_sst_anomaly_historical, EnsoPhase, SEASONS,
};
use serde::{Deserialize, Serialize};

const RHO_WATER_KG_M3: f64 = 1025.0;
const CP_WATER_J_KG_K: f64 = 3985.0;
const RHO_AIR_KG_M3: f64 = 1.225;
const CP_AIR_J_KG_K: f64 = 1004.67;
const LATENT_HEAT_J_KG: f64 = 2.45e6;
const CD_DRAG: f64 = 1.3e-3;
const CE_LATENT: f64 = 1.15e-3;
const CH_SENSIBLE: f64 = 1.05e-3;
const GRAVITY_M_S2: f64 = 9.80665;
const THERMAL_EXPANSION_K: f64 = 2.6e-4;
const EARTH_RADIUS_M: f64 = 6_371_000.0;
const EARTH_OMEGA_RAD_S: f64 = 7.292_115_9e-5;
const EQUATORIAL_RAYLEIGH_S: f64 = 1.5e-5; // Equatorial Ekman friction regularization
const SECONDS_PER_DAY: f64 = 86_400.0;
const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PointAirSeaDiagnostic {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub year: i32,
    pub season_label: String,
    pub oni_celsius: f64,
    pub sst_celsius: f64,
    pub sst_anomaly_celsius: f64,
    pub wind_u10_ms: f64,
    pub wind_v10_ms: f64,
    pub wind_speed_ms: f64,
    pub tau_x_n_m2: f64,
    pub tau_y_n_m2: f64,
    pub ekman_transport_x_m2_s: f64,
    pub ekman_transport_y_m2_s: f64,
    pub ekman_depth_m: f64,
    pub ekman_pumping_m_day: f64,
    pub latent_heat_loss_w_m2: f64,
    pub sensible_heat_loss_w_m2: f64,
    pub net_surface_heat_flux_w_m2: f64,
    pub bowen_ratio: f64,
    pub thermal_buoyancy_flux_1e8_m2_s3: f64,
    pub upwelling_regime: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UpwellingSystemRow {
    pub id: String,
    pub name: String,
    pub system_class: String,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub sst_celsius: f64,
    pub sst_anomaly_celsius: f64,
    pub wind_speed_ms: f64,
    pub tau_x_n_m2: f64,
    pub tau_y_n_m2: f64,
    pub ekman_pumping_m_day: f64,
    pub neutral_ekman_pumping_m_day: f64,
    pub delta_ekman_pumping_m_day: f64,
    pub bakun_cui_m3_s_100m: f64,
    pub neutral_bakun_cui_m3_s_100m: f64,
    pub latent_heat_loss_w_m2: f64,
    pub sensible_heat_loss_w_m2: f64,
    pub net_surface_heat_flux_w_m2: f64,
    pub upwelling_regime: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SverdrupGyreRow {
    pub basin: String,
    pub latitude_deg: f64,
    pub lon_west_deg: f64,
    pub lon_east_deg: f64,
    pub mean_wind_stress_curl_1e7_n_m3: f64,
    pub sverdrup_transport_sv: f64,
    pub neutral_sverdrup_sv: f64,
    pub delta_sverdrup_sv: f64,
    pub gyre_sense: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AirSeaEkmanReport {
    pub schema_version: String,
    pub year: i32,
    pub season_label: String,
    pub oni_celsius: f64,
    pub phase_label: String,
    pub ebus_mean_cui_m3_s_100m: f64,
    pub ebus_mean_delta_cui_m3_s_100m: f64,
    pub cold_tongue_ekman_pumping_m_day: f64,
    pub cold_tongue_delta_pumping_m_day: f64,
    pub mean_tropical_latent_loss_w_m2: f64,
    pub upwelling_systems: Vec<UpwellingSystemRow>,
    pub sverdrup_gyres: Vec<SverdrupGyreRow>,
}

fn wrap_lon(lon: f64) -> f64 {
    let mut x = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if x < -180.0 {
        x += 360.0;
    }
    x
}

fn gaussian_2d(lon: f64, lat: f64, lon0: f64, lat0: f64, sig_lon: f64, sig_lat: f64) -> f64 {
    let mut dlon = (lon - lon0).rem_euclid(360.0);
    if dlon > 180.0 {
        dlon -= 360.0;
    }
    let dlat = lat - lat0;
    (-0.5 * ((dlon / sig_lon).powi(2) + (dlat / sig_lat).powi(2))).exp()
}

/// Parametric 10 m ocean surface wind vector `(u10, v10)` in m/s combining:
/// 1) Global Hadley/Ferrel zonal belts (tropical easterlies, mid-latitude westerlies, polar easterlies),
/// 2) ENSO Walker-circulation modulation (westerly wind bursts / relaxed trades under El Niño;
///    intensified trades under La Niña), and
/// 3) Four Eastern Boundary Upwelling System (EBUS) alongshore equatorward coastal jets.
pub fn surface_wind_10m_ms(lon_deg: f64, lat_deg: f64, oni_celsius: f64) -> (f64, f64) {
    let lon = wrap_lon(lon_deg);
    let lat = lat_deg.clamp(-85.0, 85.0);
    let lat_rad = lat.to_radians();
    let oni_c = oni_celsius.clamp(-3.5, 3.5);

    // Base zonal wind belts: Easterlies (|lat| < 30°), Westerlies (30°–62°), Polar Easterlies (>62°)
    let zonal_trades = -7.2 * (3.0 * lat_rad).cos() * (-((lat / 58.0).powi(4))).exp();
    let southern_roaring = 5.4 * (-(((lat + 52.0) / 11.0).powi(2))).exp();
    let northern_westerlies = 3.6 * (-(((lat - 46.0) / 11.0).powi(2))).exp();
    let mut u10 = zonal_trades + southern_roaring + northern_westerlies;

    // Subtle subtropical convergence / Hadley meridional return flow
    let mut v10 = -2.2 * (2.0 * lat_rad).sin() * (-((lat / 36.0).powi(2))).exp();

    // Equatorial Pacific Walker-circulation ENSO modulation (140°E to 95°W)
    let lon360 = lon.rem_euclid(360.0);
    let pac_eq_env = (-(((lon360 - 205.0) / 52.0).powi(2))).exp()
        * (-((lat / 11.0).powi(2))).exp();
    // Positive ONI (El Niño) weakens easterly trades (+u10 westerly anomaly); La Niña strengthens trades (-u10)
    u10 += 1.65 * oni_c * pac_eq_env;

    // 4 Eastern Boundary Upwelling System (EBUS) equatorward coastal low-level jets
    // 1. Humboldt / Peru-Chile (SH -> pole-to-equator is northward +v10; weakened during El Niño)
    let humboldt = gaussian_2d(lon, lat, -78.0, -14.0, 12.0, 11.0);
    let humboldt_mod = (1.0 - 0.16 * oni_c).clamp(0.45, 1.55);
    v10 += 6.2 * humboldt * humboldt_mod;
    u10 -= 2.4 * humboldt * humboldt_mod;

    // 2. California Current EBUS (NH -> equatorward is southward -v10; relaxed during El Niño)
    let california = gaussian_2d(lon, lat, -124.5, 38.0, 10.0, 9.0);
    let california_mod = (1.0 - 0.11 * oni_c).clamp(0.55, 1.45);
    v10 -= 6.4 * california * california_mod;
    u10 += 1.4 * california * california_mod;

    // 3. Benguela EBUS (SH -> equatorward is northward +v10)
    let benguela = gaussian_2d(lon, lat, 12.0, -23.5, 10.0, 10.0);
    v10 += 6.8 * benguela;
    u10 -= 1.8 * benguela;

    // 4. Canary EBUS (NH -> equatorward is southward -v10)
    let canary = gaussian_2d(lon, lat, -17.5, 24.5, 10.0, 9.5);
    v10 -= 6.3 * canary;
    u10 -= 2.0 * canary;

    (u10, v10)
}

/// Bulk wind stress `(tau_x, tau_y)` in N/m² via `tau = rho_a * C_D * |U10| * U10`.
pub fn wind_stress_n_m2(lon_deg: f64, lat_deg: f64, oni_celsius: f64) -> (f64, f64) {
    let (u10, v10) = surface_wind_10m_ms(lon_deg, lat_deg, oni_celsius);
    let speed = u10.hypot(v10);
    let scale = RHO_AIR_KG_M3 * CD_DRAG * speed;
    (scale * u10, scale * v10)
}

fn regularized_coriolis(lat_deg: f64) -> f64 {
    let f = 2.0 * EARTH_OMEGA_RAD_S * lat_deg.to_radians().sin();
    let mag = (f * f + EQUATORIAL_RAYLEIGH_S * EQUATORIAL_RAYLEIGH_S).sqrt();
    if f >= 0.0 {
        mag
    } else {
        -mag
    }
}

/// Ekman volume transport `(M_x, M_y)` in m²/s regularized smoothly across the equator.
fn ekman_transport_m2_s(lon_deg: f64, lat_deg: f64, oni_celsius: f64) -> (f64, f64) {
    let (tx, ty) = wind_stress_n_m2(lon_deg, lat_deg, oni_celsius);
    let f_eff = regularized_coriolis(lat_deg);
    let denom = RHO_WATER_KG_M3 * f_eff;
    (ty / denom, -tx / denom)
}

/// Spherical divergence of Ekman transport `w_E = div(M_E)` in m/s (positive = upwelling/suction).
/// Outside the equator this equals `curl(tau / (rho0 * f))`; on the equator easterly trades
/// drive poleward Ekman divergence in both hemispheres, producing equatorial upwelling (`w_E > 0`).
fn ekman_pumping_m_s(lon_deg: f64, lat_deg: f64, oni_celsius: f64) -> f64 {
    let lat_c = lat_deg.clamp(-82.0, 82.0);
    let d_deg = 1.0_f64;
    let d_rad = d_deg.to_radians();
    let cos_lat = lat_c.to_radians().cos().max(0.15);

    let (mx_e, _) = ekman_transport_m2_s(lon_deg + d_deg, lat_c, oni_celsius);
    let (mx_w, _) = ekman_transport_m2_s(lon_deg - d_deg, lat_c, oni_celsius);
    let dmx_dx = (mx_e - mx_w) / (2.0 * EARTH_RADIUS_M * cos_lat * d_rad);

    let lat_n = (lat_c + d_deg).min(84.0);
    let lat_s = (lat_c - d_deg).max(-84.0);
    let (_, my_n) = ekman_transport_m2_s(lon_deg, lat_n, oni_celsius);
    let (_, my_s) = ekman_transport_m2_s(lon_deg, lat_s, oni_celsius);
    let c_n = lat_n.to_radians().cos();
    let c_s = lat_s.to_radians().cos();
    let d_lat_rad = (lat_n - lat_s).to_radians().max(1e-6);
    let dmy_dy = (my_n * c_n - my_s * c_s) / (EARTH_RADIUS_M * cos_lat * d_lat_rad);

    dmx_dx + dmy_dy
}

/// Spherical vertical component of wind-stress curl `(curl tau)_z` in N/m³.
fn wind_stress_curl_n_m3(lon_deg: f64, lat_deg: f64, oni_celsius: f64) -> f64 {
    let lat_c = lat_deg.clamp(-82.0, 82.0);
    let d_deg = 1.0_f64;
    let d_rad = d_deg.to_radians();
    let cos_lat = lat_c.to_radians().cos().max(0.15);

    let (_, ty_e) = wind_stress_n_m2(lon_deg + d_deg, lat_c, oni_celsius);
    let (_, ty_w) = wind_stress_n_m2(lon_deg - d_deg, lat_c, oni_celsius);
    let dty_dx = (ty_e - ty_w) / (2.0 * EARTH_RADIUS_M * cos_lat * d_rad);

    let lat_n = (lat_c + d_deg).min(84.0);
    let lat_s = (lat_c - d_deg).max(-84.0);
    let (tx_n, _) = wind_stress_n_m2(lon_deg, lat_n, oni_celsius);
    let (tx_s, _) = wind_stress_n_m2(lon_deg, lat_s, oni_celsius);
    let c_n = lat_n.to_radians().cos();
    let c_s = lat_s.to_radians().cos();
    let d_lat_rad = (lat_n - lat_s).to_radians().max(1e-6);
    let dtx_dy = (tx_n * c_n - tx_s * c_s) / (EARTH_RADIUS_M * cos_lat * d_lat_rad);

    dty_dx - dtx_dy
}

/// Bolton (1980) saturation vapor pressure in hPa for temperature `t_c` in °C.
fn bolton_es_hpa(t_c: f64) -> f64 {
    6.112 * ((17.67 * t_c) / (t_c + 243.5)).exp()
}

/// Specific humidity `q` (kg/kg) from vapor pressure `e_hpa` at standard sea-level pressure `1013.25 hPa`.
fn specific_humidity(e_hpa: f64) -> f64 {
    let p_hpa = 1013.25;
    (0.622 * e_hpa) / (p_hpa - 0.378 * e_hpa).max(100.0)
}

fn classify_upwelling_regime(w_m_day: f64) -> &'static str {
    if w_m_day >= 0.45 {
        "Strong Upwelling (Ekman Suction)"
    } else if w_m_day >= 0.10 {
        "Moderate Upwelling"
    } else if w_m_day <= -0.25 {
        "Subtropical Downwelling (Ekman Pumping)"
    } else {
        "Weak / Transitional Ekman Convergence"
    }
}

/// Evaluates surface wind stress, Ekman transport/depth/pumping, COARE-style bulk latent &
/// sensible heat fluxes, net radiative-turbulent heat balance, and buoyancy flux at `(lon, lat)`.
pub fn evaluate_point_air_sea(
    lon_deg: f64,
    lat_deg: f64,
    year: i32,
    season_index: usize,
    oni_celsius: f64,
) -> PointAirSeaDiagnostic {
    let lon_w = wrap_lon(lon_deg);
    let lat_c = lat_deg.clamp(-82.0, 82.0);
    let s_idx = season_index.min(11);
    let clim = climatological_sst_c(lon_w, lat_c, s_idx);
    let anom = spatial_sst_anomaly_historical(lon_w, lat_c, year, s_idx, oni_celsius);
    let sst = (clim + anom).clamp(-1.9, 34.5);

    let (u10, v10) = surface_wind_10m_ms(lon_w, lat_c, oni_celsius);
    let speed = u10.hypot(v10).max(0.5);
    let (tx, ty) = wind_stress_n_m2(lon_w, lat_c, oni_celsius);
    let (mx, my) = ekman_transport_m2_s(lon_w, lat_c, oni_celsius);

    // Wind-scaled vertical eddy viscosity A_z ~ 4.3e-4 * U10^2 (m^2/s) -> Ekman depth D_E
    let f_abs = regularized_coriolis(lat_c).abs();
    let az = (4.3e-4 * speed * speed).clamp(5e-3, 0.12);
    let ekman_depth = (std::f64::consts::PI * (2.0 * az / f_abs).sqrt()).clamp(15.0, 140.0);

    let w_e_m_day = ekman_pumping_m_s(lon_w, lat_c, oni_celsius) * SECONDS_PER_DAY;

    // Marine boundary layer air temperature & relative humidity (typical tropical/mid-lat RH ~ 79%)
    let t_air = sst - (1.1 + 0.35 * (lat_c.abs() / 60.0).min(1.0));
    let rh = (0.78 + 0.04 * (-((lat_c / 15.0).powi(2))).exp()).clamp(0.70, 0.86);
    let q_s = 0.98 * specific_humidity(bolton_es_hpa(sst));
    let q_a = specific_humidity(rh * bolton_es_hpa(t_air));

    let q_latent = (RHO_AIR_KG_M3 * LATENT_HEAT_J_KG * CE_LATENT * speed * (q_s - q_a)).max(0.0);
    let q_sensible = RHO_AIR_KG_M3 * CP_AIR_J_KG_K * CH_SENSIBLE * speed * (sst - t_air);
    let bowen = if q_latent > 1.0 {
        q_sensible / q_latent
    } else {
        0.0
    };

    // Annual/seasonal clear-sky-modulated net shortwave & Berliand net longwave approximation
    let season_angle = ((s_idx as f64) / 12.0) * std::f64::consts::TAU;
    let decl_deg = -23.44 * season_angle.cos();
    let cos_zenith = ((lat_c - decl_deg).to_radians().cos()).max(0.08);
    let q_sw = 255.0 * cos_zenith;
    let t_k = sst + 273.15;
    let e_a = rh * bolton_es_hpa(t_air);
    let q_lw = 0.97 * STEFAN_BOLTZMANN * t_k.powi(4) * (0.39 - 0.05 * e_a.sqrt()) * 0.72;
    let q_net = q_sw - q_lw - q_latent - q_sensible;

    // Thermal buoyancy flux B_0 = (g * alpha / (rho0 * cp)) * Q_net (positive = stabilizing warming)
    let b0_1e8 = ((GRAVITY_M_S2 * THERMAL_EXPANSION_K) / (RHO_WATER_KG_M3 * CP_WATER_J_KG_K))
        * q_net
        * 1e8;

    PointAirSeaDiagnostic {
        lon_deg: lon_w,
        lat_deg: lat_c,
        year,
        season_label: SEASONS[s_idx].to_string(),
        oni_celsius,
        sst_celsius: sst,
        sst_anomaly_celsius: anom,
        wind_u10_ms: u10,
        wind_v10_ms: v10,
        wind_speed_ms: speed,
        tau_x_n_m2: tx,
        tau_y_n_m2: ty,
        ekman_transport_x_m2_s: mx,
        ekman_transport_y_m2_s: my,
        ekman_depth_m: ekman_depth,
        ekman_pumping_m_day: w_e_m_day,
        latent_heat_loss_w_m2: q_latent,
        sensible_heat_loss_w_m2: q_sensible,
        net_surface_heat_flux_w_m2: q_net,
        bowen_ratio: bowen,
        thermal_buoyancy_flux_1e8_m2_s3: b0_1e8,
        upwelling_regime: classify_upwelling_regime(w_e_m_day).to_string(),
    }
}

struct UpwellingSiteSpec {
    id: &'static str,
    name: &'static str,
    system_class: &'static str,
    lon_deg: f64,
    lat_deg: f64,
    /// Unit outward-normal (offshore) azimuth vector `(ox, oy)` for Bakun CUI projection;
    /// `None` for open-ocean equatorial/ACC reference regimes.
    offshore_unit: Option<(f64, f64)>,
}

const UPWELLING_SITES: [UpwellingSiteSpec; 7] = [
    UpwellingSiteSpec {
        id: "humboldt_peru",
        name: "Humboldt / Peru-Chile EBUS",
        system_class: "EBUS",
        lon_deg: -77.5,
        lat_deg: -12.5,
        offshore_unit: Some((-0.88, -0.47)), // WSW offshore from Peruvian coast
    },
    UpwellingSiteSpec {
        id: "california_ebus",
        name: "California Current EBUS",
        system_class: "EBUS",
        lon_deg: -124.5,
        lat_deg: 38.0,
        offshore_unit: Some((-0.95, -0.31)), // WSW offshore from Northern California
    },
    UpwellingSiteSpec {
        id: "benguela_ebus",
        name: "Benguela Current EBUS",
        system_class: "EBUS",
        lon_deg: 12.5,
        lat_deg: -23.5,
        offshore_unit: Some((-0.96, -0.28)), // Westward offshore from Namibian coast
    },
    UpwellingSiteSpec {
        id: "canary_ebus",
        name: "Canary Current EBUS",
        system_class: "EBUS",
        lon_deg: -17.5,
        lat_deg: 24.5,
        offshore_unit: Some((-0.92, 0.39)), // WNW offshore from NW Africa
    },
    UpwellingSiteSpec {
        id: "eq_cold_tongue",
        name: "Equatorial Pacific Cold Tongue",
        system_class: "Equatorial",
        lon_deg: -130.0,
        lat_deg: 0.0,
        offshore_unit: None,
    },
    UpwellingSiteSpec {
        id: "west_pac_warm_pool",
        name: "Western Pacific Warm Pool",
        system_class: "Equatorial",
        lon_deg: 150.0,
        lat_deg: 0.0,
        offshore_unit: None,
    },
    UpwellingSiteSpec {
        id: "southern_ocean_acc",
        name: "Southern Ocean ACC Ekman Belt",
        system_class: "Polar",
        lon_deg: -60.0,
        lat_deg: -55.0,
        offshore_unit: None,
    },
];

/// Bakun Coastal Upwelling Index (`m^3 s^-1` per `100 m` of coastline) = `100 * (M_E · n_offshore)`.
fn bakun_cui_100m(mx: f64, my: f64, offshore_unit: Option<(f64, f64)>) -> f64 {
    match offshore_unit {
        Some((ox, oy)) => 100.0 * (mx * ox + my * oy),
        None => 0.0,
    }
}

struct GyreSpec {
    basin: &'static str,
    lat_deg: f64,
    lon_west_deg: f64,
    lon_east_deg: f64,
}

const SVERDRUP_GYRES: [GyreSpec; 3] = [
    GyreSpec {
        basin: "North Pacific Subtropical Gyre (Kuroshio)",
        lat_deg: 28.0,
        lon_west_deg: 130.0,
        lon_east_deg: 240.0,
    },
    GyreSpec {
        basin: "South Pacific Subtropical Gyre (EAC)",
        lat_deg: -28.0,
        lon_west_deg: 155.0,
        lon_east_deg: 285.0,
    },
    GyreSpec {
        basin: "North Atlantic Subtropical Gyre (Gulf Stream)",
        lat_deg: 28.0,
        lon_west_deg: -80.0,
        lon_east_deg: -15.0,
    },
];

fn integrate_sverdrup_sv(spec: &GyreSpec, oni_celsius: f64) -> (f64, f64) {
    let n_steps = 48_usize;
    let dlon_deg = (spec.lon_east_deg - spec.lon_west_deg) / (n_steps as f64);
    let cos_lat = spec.lat_deg.to_radians().cos().max(0.2);
    let beta = (2.0 * EARTH_OMEGA_RAD_S * cos_lat) / EARTH_RADIUS_M;
    let dx_m = dlon_deg.to_radians() * EARTH_RADIUS_M * cos_lat;

    let mut sum_curl = 0.0_f64;
    let mut sum_sv = 0.0_f64;
    for i in 0..n_steps {
        let lon = spec.lon_west_deg + (i as f64 + 0.5) * dlon_deg;
        let curl = wind_stress_curl_n_m3(lon, spec.lat_deg, oni_celsius);
        sum_curl += curl;
        // Meridional Sverdrup interior transport V_S = integral((curl tau)_z / (rho0 * beta) dx)
        let v_int = (curl / (RHO_WATER_KG_M3 * beta)) * dx_m;
        sum_sv += v_int * 1e-6;
    }
    let mean_curl_1e7 = (sum_curl / (n_steps as f64)) * 1e7;
    (mean_curl_1e7, sum_sv)
}

/// Computes the global EBUS Bakun Upwelling, Equatorial Ekman Pumping, Sverdrup Gyre Transport,
/// and Bulk Air-Sea Heat Flux audit comparing the active ENSO state against Neutral (`ONI = 0`).
pub fn compute_air_sea_ekman_report(
    year: i32,
    season_index: usize,
    oni_celsius: f64,
) -> AirSeaEkmanReport {
    let s_idx = season_index.min(11);
    let mut rows = Vec::with_capacity(UPWELLING_SITES.len());
    let mut ebus_cui_sum = 0.0_f64;
    let mut ebus_delta_cui_sum = 0.0_f64;
    let mut ebus_n = 0_usize;
    let mut trop_latent_sum = 0.0_f64;
    let mut trop_n = 0_usize;
    let mut cold_tongue_w = 0.0_f64;
    let mut cold_tongue_dw = 0.0_f64;

    for site in &UPWELLING_SITES {
        let active = evaluate_point_air_sea(site.lon_deg, site.lat_deg, year, s_idx, oni_celsius);
        let neutral = evaluate_point_air_sea(site.lon_deg, site.lat_deg, 1990, s_idx, 0.0);
        let cui_act = bakun_cui_100m(
            active.ekman_transport_x_m2_s,
            active.ekman_transport_y_m2_s,
            site.offshore_unit,
        );
        let cui_neu = bakun_cui_100m(
            neutral.ekman_transport_x_m2_s,
            neutral.ekman_transport_y_m2_s,
            site.offshore_unit,
        );
        let dw = active.ekman_pumping_m_day - neutral.ekman_pumping_m_day;
        if site.system_class == "EBUS" {
            ebus_cui_sum += cui_act;
            ebus_delta_cui_sum += cui_act - cui_neu;
            ebus_n += 1;
        }
        if site.lat_deg.abs() <= 25.0 {
            trop_latent_sum += active.latent_heat_loss_w_m2;
            trop_n += 1;
        }
        if site.id == "eq_cold_tongue" {
            cold_tongue_w = active.ekman_pumping_m_day;
            cold_tongue_dw = dw;
        }

        rows.push(UpwellingSystemRow {
            id: site.id.to_string(),
            name: site.name.to_string(),
            system_class: site.system_class.to_string(),
            lon_deg: site.lon_deg,
            lat_deg: site.lat_deg,
            sst_celsius: active.sst_celsius,
            sst_anomaly_celsius: active.sst_anomaly_celsius,
            wind_speed_ms: active.wind_speed_ms,
            tau_x_n_m2: active.tau_x_n_m2,
            tau_y_n_m2: active.tau_y_n_m2,
            ekman_pumping_m_day: active.ekman_pumping_m_day,
            neutral_ekman_pumping_m_day: neutral.ekman_pumping_m_day,
            delta_ekman_pumping_m_day: dw,
            bakun_cui_m3_s_100m: cui_act,
            neutral_bakun_cui_m3_s_100m: cui_neu,
            latent_heat_loss_w_m2: active.latent_heat_loss_w_m2,
            sensible_heat_loss_w_m2: active.sensible_heat_loss_w_m2,
            net_surface_heat_flux_w_m2: active.net_surface_heat_flux_w_m2,
            upwelling_regime: active.upwelling_regime,
        });
    }

    let mut gyres = Vec::with_capacity(SVERDRUP_GYRES.len());
    for g in &SVERDRUP_GYRES {
        let (mean_curl, sv_act) = integrate_sverdrup_sv(g, oni_celsius);
        let (_, sv_neu) = integrate_sverdrup_sv(g, 0.0);
        let gyre_sense = if g.lat_deg > 0.0 && sv_act < 0.0 {
            "Anticyclonic Subtropical (Southward Interior)"
        } else if g.lat_deg < 0.0 && sv_act > 0.0 {
            "Anticyclonic Subtropical (Northward Interior)"
        } else {
            "Cyclonic / Transitional"
        };
        gyres.push(SverdrupGyreRow {
            basin: g.basin.to_string(),
            latitude_deg: g.lat_deg,
            lon_west_deg: g.lon_west_deg,
            lon_east_deg: g.lon_east_deg,
            mean_wind_stress_curl_1e7_n_m3: mean_curl,
            sverdrup_transport_sv: sv_act,
            neutral_sverdrup_sv: sv_neu,
            delta_sverdrup_sv: sv_act - sv_neu,
            gyre_sense: gyre_sense.to_string(),
        });
    }

    AirSeaEkmanReport {
        schema_version: "pelagic_globe.air_sea_ekman.v1".to_string(),
        year,
        season_label: SEASONS[s_idx].to_string(),
        oni_celsius,
        phase_label: EnsoPhase::from_oni(oni_celsius).label().to_string(),
        ebus_mean_cui_m3_s_100m: if ebus_n > 0 {
            ebus_cui_sum / (ebus_n as f64)
        } else {
            0.0
        },
        ebus_mean_delta_cui_m3_s_100m: if ebus_n > 0 {
            ebus_delta_cui_sum / (ebus_n as f64)
        } else {
            0.0
        },
        cold_tongue_ekman_pumping_m_day: cold_tongue_w,
        cold_tongue_delta_pumping_m_day: cold_tongue_dw,
        mean_tropical_latent_loss_w_m2: if trop_n > 0 {
            trop_latent_sum / (trop_n as f64)
        } else {
            0.0
        },
        upwelling_systems: rows,
        sverdrup_gyres: gyres,
    }
}

impl AirSeaEkmanReport {
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "id,name,class,lon_deg,lat_deg,sst_c,sst_anom_c,wind_ms,tau_x_n_m2,tau_y_n_m2,ekman_w_m_day,neutral_w_m_day,delta_w_m_day,bakun_cui_m3_s_100m,neutral_cui_m3_s_100m,latent_w_m2,sensible_w_m2,net_heat_w_m2,regime\n",
        );
        for r in &self.upwelling_systems {
            out.push_str(&format!(
                "{},\"{}\",{},{:.2},{:.2},{:.2},{:+.2},{:.2},{:+.4},{:+.4},{:+.4},{:+.4},{:+.4},{:+.1},{:+.1},{:.1},{:+.1},{:+.1},\"{}\"\n",
                r.id,
                r.name,
                r.system_class,
                r.lon_deg,
                r.lat_deg,
                r.sst_celsius,
                r.sst_anomaly_celsius,
                r.wind_speed_ms,
                r.tau_x_n_m2,
                r.tau_y_n_m2,
                r.ekman_pumping_m_day,
                r.neutral_ekman_pumping_m_day,
                r.delta_ekman_pumping_m_day,
                r.bakun_cui_m3_s_100m,
                r.neutral_bakun_cui_m3_s_100m,
                r.latent_heat_loss_w_m2,
                r.sensible_heat_loss_w_m2,
                r.net_surface_heat_flux_w_m2,
                r.upwelling_regime
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equatorial_cold_tongue_upwelling_weakens_under_el_nino() {
        let lanina = evaluate_point_air_sea(-130.0, 0.0, 1973, 11, -2.0);
        let neutral = evaluate_point_air_sea(-130.0, 0.0, 1990, 0, 0.0);
        let elnino = evaluate_point_air_sea(-130.0, 0.0, 1997, 11, 2.4);

        assert!(
            neutral.ekman_pumping_m_day > 0.2,
            "Neutral equatorial cold tongue should exhibit positive Ekman upwelling, got {}",
            neutral.ekman_pumping_m_day
        );
        assert!(
            lanina.ekman_pumping_m_day > neutral.ekman_pumping_m_day
                && neutral.ekman_pumping_m_day > elnino.ekman_pumping_m_day,
            "La Niña ({:.3}) > Neutral ({:.3}) > El Niño ({:.3}) equatorial upwelling expected",
            lanina.ekman_pumping_m_day,
            neutral.ekman_pumping_m_day,
            elnino.ekman_pumping_m_day
        );
        assert!(neutral.latent_heat_loss_w_m2 > 40.0);
        assert!(neutral.ekman_depth_m >= 15.0 && neutral.ekman_depth_m <= 140.0);
    }

    #[test]
    fn ebus_bakun_upwelling_and_sverdrup_gyre_signs_are_physical() {
        let rep_el = compute_air_sea_ekman_report(1997, 11, 2.4);
        let rep_la = compute_air_sea_ekman_report(1973, 11, -2.0);

        assert_eq!(rep_el.upwelling_systems.len(), 7);
        assert_eq!(rep_el.sverdrup_gyres.len(), 3);

        // All four EBUS sites must exhibit positive offshore Ekman transport (Bakun CUI > 0)
        for row in rep_la
            .upwelling_systems
            .iter()
            .filter(|r| r.system_class == "EBUS")
        {
            assert!(
                row.bakun_cui_m3_s_100m > 15.0,
                "EBUS {} should have positive offshore Bakun CUI, got {}",
                row.id,
                row.bakun_cui_m3_s_100m
            );
        }

        // Humboldt EBUS Bakun CUI should be suppressed during super El Niño vs La Niña
        let hum_el = rep_el
            .upwelling_systems
            .iter()
            .find(|r| r.id == "humboldt_peru")
            .expect("humboldt row");
        let hum_la = rep_la
            .upwelling_systems
            .iter()
            .find(|r| r.id == "humboldt_peru")
            .expect("humboldt row");
        assert!(
            hum_la.bakun_cui_m3_s_100m > hum_el.bakun_cui_m3_s_100m,
            "Humboldt CUI should drop in El Niño ({:.1}) vs La Niña ({:.1})",
            hum_el.bakun_cui_m3_s_100m,
            hum_la.bakun_cui_m3_s_100m
        );

        // Subtropical gyre Sverdrup transport: southward (< 0) in NH, northward (> 0) in SH
        let npac = &rep_el.sverdrup_gyres[0];
        let spac = &rep_el.sverdrup_gyres[1];
        assert!(
            npac.sverdrup_transport_sv < -5.0,
            "North Pacific subtropical interior Sverdrup transport should be southward, got {}",
            npac.sverdrup_transport_sv
        );
        assert!(
            spac.sverdrup_transport_sv > 5.0,
            "South Pacific subtropical interior Sverdrup transport should be northward, got {}",
            spac.sverdrup_transport_sv
        );

        let csv = rep_el.to_csv();
        assert!(csv.starts_with("id,name,class,lon_deg,"));
        assert!(csv.contains("humboldt_peru"));
        assert!(csv.contains("eq_cold_tongue"));
    }
}
