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

//! Spherical Surface Ocean Kinematics, Relative Vorticity (`ζ`), Horizontal Divergence (`∇·u`),
//! Okubo–Weiss Eddy/Strain Parameter (`W = s_n² + s_s² - ζ²`), Local Rossby Number (`Ro = |ζ|/|f|`),
//! and Equatorial Pacific Cold-Tongue Divergence / Upwelling Proxy Diagnostics in 100% safe Rust.

use crate::coastlines::WorldLandMask;
use crate::currents::{sample_velocity_ms, ThermalRegime, MAJOR_CURRENTS};
use serde::{Deserialize, Serialize};

const EARTH_RADIUS_M: f64 = 6_371_000.0;
const EARTH_OMEGA_RAD_S: f64 = 7.292_115_9e-5;
const MIXED_LAYER_DEPTH_M: f64 = 50.0;
const SECONDS_PER_DAY: f64 = 86_400.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OkuboWeissRegime {
    VorticityDominated,
    StrainDominated,
    BackgroundShear,
}

impl OkuboWeissRegime {
    pub fn label(self) -> &'static str {
        match self {
            Self::VorticityDominated => "Vorticity-Dominated (Eddy)",
            Self::StrainDominated => "Strain-Dominated (Filament)",
            Self::BackgroundShear => "Background Shear",
        }
    }

    pub fn code(self) -> &'static str {
        match self {
            Self::VorticityDominated => "vorticity",
            Self::StrainDominated => "strain",
            Self::BackgroundShear => "background",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PointKinematicsDiagnostic {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub oni_celsius: f64,
    pub u_ms: f64,
    pub v_ms: f64,
    pub speed_ms: f64,
    pub relative_vorticity_s: f64,
    pub divergence_s: f64,
    pub normal_strain_s: f64,
    pub shear_strain_s: f64,
    pub okubo_weiss_s2: f64,
    pub enstrophy_s2: f64,
    pub coriolis_f_s: f64,
    pub rossby_number: Option<f64>,
    pub implied_upwelling_m_day: f64,
    pub regime: OkuboWeissRegime,
    pub regime_label: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CurrentKinematicsRow {
    pub current_id: String,
    pub current_name: String,
    pub basin: String,
    pub focus_lon_deg: f64,
    pub focus_lat_deg: f64,
    pub speed_ms: f64,
    pub relative_vorticity_s: f64,
    pub divergence_s: f64,
    pub okubo_weiss_s2: f64,
    pub enstrophy_s2: f64,
    pub neutral_enstrophy_s2: f64,
    pub enstrophy_delta_pct: f64,
    pub rossby_number: Option<f64>,
    pub regime: OkuboWeissRegime,
    pub regime_label: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SurfaceKinematicsReport {
    pub schema_version: String,
    pub oni_celsius: f64,
    pub current_count: usize,
    pub vorticity_dominated_count: usize,
    pub strain_dominated_count: usize,
    pub mean_enstrophy_s2: f64,
    pub max_abs_vorticity_s: f64,
    pub eq_pac_mean_divergence_active_s: f64,
    pub eq_pac_mean_divergence_neutral_s: f64,
    pub eq_pac_mean_divergence_lanina_s: f64,
    pub eq_pac_implied_upwelling_active_m_day: f64,
    pub rows: Vec<CurrentKinematicsRow>,
}

fn wrap_lon(lon: f64) -> f64 {
    let mut x = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if x < -180.0 {
        x += 360.0;
    }
    x
}

/// Evaluates spherical velocity-gradient kinematics (`ζ`, `∇·u`, `s_n`, `s_s`, Okubo–Weiss `W`,
/// enstrophy `0.5 ζ²`, Coriolis `f`, and local Rossby number `Ro = |ζ|/|f|`) at `(lon_deg, lat_deg)`.
pub fn evaluate_point_kinematics(
    lon_deg: f64,
    lat_deg: f64,
    oni_celsius: f64,
) -> PointKinematicsDiagnostic {
    let lat_clamped = lat_deg.clamp(-84.0, 84.0);
    let lon_wrapped = wrap_lon(lon_deg);
    let d_deg = 0.25_f64;
    let d_rad = d_deg.to_radians();
    let lat_rad = lat_clamped.to_radians();
    let cos_lat = lat_rad.cos().max(0.08);
    let tan_lat = lat_rad.sin() / cos_lat;

    let (u0, v0) = sample_velocity_ms(lon_wrapped, lat_clamped, oni_celsius);
    let (u_e, v_e) = sample_velocity_ms(wrap_lon(lon_wrapped + d_deg), lat_clamped, oni_celsius);
    let (u_w, v_w) = sample_velocity_ms(wrap_lon(lon_wrapped - d_deg), lat_clamped, oni_celsius);
    let (u_n, v_n) = sample_velocity_ms(lon_wrapped, (lat_clamped + d_deg).min(85.0), oni_celsius);
    let (u_s, v_s) = sample_velocity_ms(lon_wrapped, (lat_clamped - d_deg).max(-85.0), oni_celsius);

    let dx = 2.0 * EARTH_RADIUS_M * cos_lat * d_rad;
    let dy = 2.0 * EARTH_RADIUS_M * d_rad;

    let du_dx = (u_e - u_w) / dx;
    let dv_dx = (v_e - v_w) / dx;
    let du_dy = (u_n - u_s) / dy;
    let dv_dy = (v_n - v_s) / dy;

    let metric_u = (u0 * tan_lat) / EARTH_RADIUS_M;
    let metric_v = (v0 * tan_lat) / EARTH_RADIUS_M;

    let zeta = dv_dx - du_dy + metric_u;
    let div = du_dx + dv_dy - metric_v;
    let sn = du_dx - dv_dy + metric_v;
    let ss = dv_dx + du_dy - metric_u;

    let ow = sn * sn + ss * ss - zeta * zeta;
    let enstrophy = 0.5 * zeta * zeta;
    let f_cor = 2.0 * EARTH_OMEGA_RAD_S * lat_rad.sin();
    let rossby_number = if lat_clamped.abs() >= 2.0 && f_cor.abs() > 1e-10 {
        Some(zeta.abs() / f_cor.abs())
    } else {
        None
    };

    let scale_sq = sn * sn + ss * ss + zeta * zeta;
    let regime = if scale_sq > 1e-22 && ow < -0.2 * scale_sq {
        OkuboWeissRegime::VorticityDominated
    } else if scale_sq > 1e-22 && ow > 0.2 * scale_sq {
        OkuboWeissRegime::StrainDominated
    } else {
        OkuboWeissRegime::BackgroundShear
    };

    // Continuity in a 50 m surface mixed layer: w_bottom ≈ H * (∇·u)
    let implied_upwelling_m_day = div * MIXED_LAYER_DEPTH_M * SECONDS_PER_DAY;

    PointKinematicsDiagnostic {
        lon_deg: lon_wrapped,
        lat_deg: lat_clamped,
        oni_celsius,
        u_ms: u0,
        v_ms: v0,
        speed_ms: u0.hypot(v0),
        relative_vorticity_s: zeta,
        divergence_s: div,
        normal_strain_s: sn,
        shear_strain_s: ss,
        okubo_weiss_s2: ow,
        enstrophy_s2: enstrophy,
        coriolis_f_s: f_cor,
        rossby_number,
        implied_upwelling_m_day,
        regime,
        regime_label: regime.label().to_string(),
    }
}

fn mean_equatorial_pacific_divergence(oni_celsius: f64, mask: &WorldLandMask) -> f64 {
    let mut sum = 0.0_f64;
    let mut count = 0_usize;
    for i in 0..17 {
        let lon = -170.0 + (i as f64) * 5.0;
        for j in 0..5 {
            let lat = -2.0 + (j as f64) * 1.0;
            if mask.is_land(lon, lat) {
                continue;
            }
            let pt = evaluate_point_kinematics(lon, lat, oni_celsius);
            if pt.divergence_s.is_finite() {
                sum += pt.divergence_s;
                count += 1;
            }
        }
    }
    if count > 0 {
        sum / count as f64
    } else {
        0.0
    }
}

/// Computes the 13-surface-current Okubo–Weiss vorticity/strain audit and Equatorial Pacific
/// cold-tongue surface divergence comparison across active ONI, Neutral (0°C), and La Niña (-1.5°C).
pub fn compute_surface_kinematics_report(oni_celsius: f64) -> SurfaceKinematicsReport {
    let mask = WorldLandMask::build();
    let mut rows = Vec::new();
    let mut vort_count = 0_usize;
    let mut strain_count = 0_usize;
    let mut enstrophy_sum = 0.0_f64;
    let mut max_abs_vort = 0.0_f64;

    for cur in MAJOR_CURRENTS {
        if cur.regime == ThermalRegime::SubsurfaceEquatorial {
            continue;
        }
        let active = evaluate_point_kinematics(cur.focus_lon_deg, cur.focus_lat_deg, oni_celsius);
        let neutral = evaluate_point_kinematics(cur.focus_lon_deg, cur.focus_lat_deg, 0.0);
        let enstrophy_delta_pct = if neutral.enstrophy_s2 > 1e-22 {
            ((active.enstrophy_s2 - neutral.enstrophy_s2) / neutral.enstrophy_s2) * 100.0
        } else {
            0.0
        };
        match active.regime {
            OkuboWeissRegime::VorticityDominated => vort_count += 1,
            OkuboWeissRegime::StrainDominated => strain_count += 1,
            OkuboWeissRegime::BackgroundShear => {}
        }
        enstrophy_sum += active.enstrophy_s2;
        if active.relative_vorticity_s.abs() > max_abs_vort {
            max_abs_vort = active.relative_vorticity_s.abs();
        }
        rows.push(CurrentKinematicsRow {
            current_id: cur.id.to_string(),
            current_name: cur.name.to_string(),
            basin: cur.basin.to_string(),
            focus_lon_deg: cur.focus_lon_deg,
            focus_lat_deg: cur.focus_lat_deg,
            speed_ms: active.speed_ms,
            relative_vorticity_s: active.relative_vorticity_s,
            divergence_s: active.divergence_s,
            okubo_weiss_s2: active.okubo_weiss_s2,
            enstrophy_s2: active.enstrophy_s2,
            neutral_enstrophy_s2: neutral.enstrophy_s2,
            enstrophy_delta_pct,
            rossby_number: active.rossby_number,
            regime: active.regime,
            regime_label: active.regime_label,
        });
    }

    let eq_active = mean_equatorial_pacific_divergence(oni_celsius, &mask);
    let eq_neutral = mean_equatorial_pacific_divergence(0.0, &mask);
    let eq_lanina = mean_equatorial_pacific_divergence(-1.5, &mask);
    let current_count = rows.len();

    SurfaceKinematicsReport {
        schema_version: "pelagic_globe.kinematics.v1".to_string(),
        oni_celsius,
        current_count,
        vorticity_dominated_count: vort_count,
        strain_dominated_count: strain_count,
        mean_enstrophy_s2: enstrophy_sum / current_count.max(1) as f64,
        max_abs_vorticity_s: max_abs_vort,
        eq_pac_mean_divergence_active_s: eq_active,
        eq_pac_mean_divergence_neutral_s: eq_neutral,
        eq_pac_mean_divergence_lanina_s: eq_lanina,
        eq_pac_implied_upwelling_active_m_day: eq_active * MIXED_LAYER_DEPTH_M * SECONDS_PER_DAY,
        rows,
    }
}

impl SurfaceKinematicsReport {
    pub fn to_csv(&self) -> String {
        let mut out = String::from(
            "current_id,current_name,basin,focus_lon_deg,focus_lat_deg,speed_ms,relative_vorticity_s,divergence_s,okubo_weiss_s2,enstrophy_s2,neutral_enstrophy_s2,enstrophy_delta_pct,rossby_number,regime\n",
        );
        for r in &self.rows {
            let ro_str = r
                .rossby_number
                .map(|v| format!("{v:.6}"))
                .unwrap_or_default();
            out.push_str(&format!(
                "{},\"{}\",\"{}\",{:.2},{:.2},{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:+.2},{},{}\n",
                r.current_id,
                r.current_name.replace('"', "\"\""),
                r.basin.replace('"', "\"\""),
                r.focus_lon_deg,
                r.focus_lat_deg,
                r.speed_ms,
                r.relative_vorticity_s,
                r.divergence_s,
                r.okubo_weiss_s2,
                r.enstrophy_s2,
                r.neutral_enstrophy_s2,
                r.enstrophy_delta_pct,
                ro_str,
                r.regime.code()
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn point_kinematics_satisfies_okubo_weiss_and_coriolis_sign_identities() {
        let gs = evaluate_point_kinematics(-72.0, 35.5, 0.0);
        let expected_ow = gs.normal_strain_s.powi(2) + gs.shear_strain_s.powi(2)
            - gs.relative_vorticity_s.powi(2);
        assert!((gs.okubo_weiss_s2 - expected_ow).abs() < 1e-24);
        assert!((gs.enstrophy_s2 - 0.5 * gs.relative_vorticity_s.powi(2)).abs() < 1e-24);
        assert!(gs.coriolis_f_s > 0.0, "Northern Hemisphere Coriolis f must be positive");
        assert!(gs.rossby_number.is_some());

        let acc = evaluate_point_kinematics(-65.0, -58.0, 0.0);
        assert!(acc.coriolis_f_s < 0.0, "Southern Hemisphere Coriolis f must be negative");

        let eq = evaluate_point_kinematics(-140.0, 0.0, 0.0);
        assert!(eq.rossby_number.is_none(), "Equatorial Rossby number must be None within |lat|<2");
    }

    #[test]
    fn surface_kinematics_report_covers_all_13_surface_currents_and_csv() {
        let rep = compute_surface_kinematics_report(2.5);
        assert_eq!(rep.current_count, 13);
        assert_eq!(rep.rows.len(), 13);
        assert!(rep.mean_enstrophy_s2.is_finite() && rep.mean_enstrophy_s2 >= 0.0);
        assert!(rep.max_abs_vorticity_s.is_finite() && rep.max_abs_vorticity_s >= 0.0);
        assert!(rep.eq_pac_mean_divergence_active_s.is_finite());
        assert!(rep.eq_pac_mean_divergence_neutral_s.is_finite());
        assert!(rep.eq_pac_mean_divergence_lanina_s.is_finite());
        let csv = rep.to_csv();
        assert_eq!(csv.lines().count(), 14);
        let json = serde_json::to_string(&rep).expect("serialize kinematics report");
        assert!(json.contains("\"okubo_weiss_s2\""));
    }
}
