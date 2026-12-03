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

//! 1950–2026 NOAA CPC ERSSTv6 Oceanic Niño Index (ONI) Spectral Periodogram,
//! AR(1) Red-Noise Significance Ratio, Official CPC Episode Catalog Extractor
//! (≥5 consecutive overlapping seasons at |ONI| ≥ 0.5°C), and El Niño / La Niña
//! Asymmetry & Empirical Return-Period Climatology.

use crate::enso::{ONI_TABLE_1950_2026, SEASONS, START_YEAR};
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EpisodePolarity {
    ElNino,
    LaNina,
}

impl EpisodePolarity {
    pub fn label(self) -> &'static str {
        match self {
            Self::ElNino => "El Niño",
            Self::LaNina => "La Niña",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnsoEpisodeRecord {
    pub episode_index: usize,
    pub polarity: EpisodePolarity,
    pub intensity_tier: String,
    pub start_label: String,
    pub end_label: String,
    pub peak_label: String,
    pub start_year: i32,
    pub end_year: i32,
    pub duration_seasons: usize,
    pub is_multi_year: bool,
    pub peak_oni_c: f64,
    pub mean_oni_c: f64,
    pub integrated_oni_c_seasons: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectralBandPoint {
    pub period_years: f64,
    pub frequency_cpy: f64,
    pub normalized_power: f64,
    pub ar1_red_noise_power: f64,
    pub red_noise_ratio: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnsoClimatologyReport {
    pub schema_version: String,
    pub total_seasons: usize,
    pub span_years: f64,
    pub mean_oni_c: f64,
    pub std_dev_oni_c: f64,
    pub skewness: f64,
    pub excess_kurtosis: f64,
    pub lag1_autocorrelation: f64,
    pub dominant_period_years: f64,
    pub dominant_red_noise_ratio: f64,
    pub enso_2_to_7yr_power_share_pct: f64,
    pub decadal_gt_7yr_power_share_pct: f64,
    pub el_nino_episode_count: usize,
    pub la_nina_episode_count: usize,
    pub multi_year_el_nino_count: usize,
    pub multi_year_la_nina_count: usize,
    pub mean_el_nino_duration_seasons: f64,
    pub mean_la_nina_duration_seasons: f64,
    pub strong_el_nino_return_years: Option<f64>,
    pub super_el_nino_return_years: Option<f64>,
    pub strong_la_nina_return_years: Option<f64>,
    pub spectrum: Vec<SpectralBandPoint>,
    pub episodes: Vec<EnsoEpisodeRecord>,
}

fn season_label(year: i32, season_idx: usize) -> String {
    let s = SEASONS.get(season_idx).copied().unwrap_or("DJF");
    format!("{year} {s}")
}

fn classify_intensity(polarity: EpisodePolarity, peak_oni: f64) -> &'static str {
    let mag = peak_oni.abs();
    match polarity {
        EpisodePolarity::ElNino => {
            if mag >= 2.0 {
                "Very Strong (Super)"
            } else if mag >= 1.5 {
                "Strong"
            } else if mag >= 1.0 {
                "Moderate"
            } else {
                "Weak"
            }
        }
        EpisodePolarity::LaNina => {
            if mag >= 1.5 {
                "Strong"
            } else if mag >= 1.0 {
                "Moderate"
            } else {
                "Weak"
            }
        }
    }
}

/// Computes the 1950–2026 NOAA CPC ERSSTv6 ONI spectral periodogram (Hann-windowed DFT
/// evaluated against the theoretical AR(1) red-noise spectrum), official CPC episode catalog
/// (≥5 consecutive overlapping seasons at |ONI| ≥ 0.5°C), and El Niño/La Niña asymmetry metrics.
pub fn compute_enso_climatology_report() -> EnsoClimatologyReport {
    let mut series: Vec<(i32, usize, f64)> = Vec::with_capacity(77 * 12);
    for (yi, row) in ONI_TABLE_1950_2026.iter().enumerate() {
        let year = START_YEAR + (yi as i32);
        for (si, &val) in row.iter().enumerate() {
            if val.is_finite() {
                series.push((year, si, f64::from(val)));
            }
        }
    }

    let n = series.len();
    let span_years = (n as f64) / 12.0;
    let mean = if n > 0 {
        series.iter().map(|s| s.2).sum::<f64>() / (n as f64)
    } else {
        0.0
    };

    let mut m2 = 0.0_f64;
    let mut m3 = 0.0_f64;
    let mut m4 = 0.0_f64;
    for &(_, _, x) in &series {
        let d = x - mean;
        let d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
        m4 += d2 * d2;
    }
    let var = if n > 1 { m2 / (n as f64) } else { 0.0 };
    let std_dev = var.sqrt();
    let skewness = if n > 2 && std_dev > 1e-12 {
        (m3 / (n as f64)) / std_dev.powi(3)
    } else {
        0.0
    };
    let excess_kurtosis = if n > 3 && var > 1e-12 {
        (m4 / (n as f64)) / (var * var) - 3.0
    } else {
        0.0
    };

    // Lag-1 autocorrelation rho_1 for AR(1) red-noise null spectrum
    let mut cov1 = 0.0_f64;
    if n > 2 {
        for i in 0..(n - 1) {
            cov1 += (series[i].2 - mean) * (series[i + 1].2 - mean);
        }
    }
    let lag1 = if n > 2 && m2 > 1e-12 {
        (cov1 / m2).clamp(-0.99, 0.99)
    } else {
        0.0
    };

    // Hann-windowed DFT periodogram evaluated at canonical periods (1.5..=12.0 yr)
    let mut windowed = Vec::with_capacity(n);
    let mut win_sq_sum = 0.0_f64;
    for (i, &(_, _, x)) in series.iter().enumerate() {
        let w = if n > 1 {
            0.5 * (1.0 - (TAU * (i as f64) / ((n - 1) as f64)).cos())
        } else {
            1.0
        };
        win_sq_sum += w * w;
        windowed.push((x - mean) * w);
    }

    // Evaluate power across dense frequency bins from 1.2 yr to 16.0 yr (step 0.25 yr in period grid)
    let period_grid: Vec<f64> = (6..=48).map(|k| (k as f64) * 0.25).collect(); // 1.50 .. 12.00 yr
    let mut raw_powers = Vec::with_capacity(period_grid.len());
    let mut raw_ar1 = Vec::with_capacity(period_grid.len());

    for &period_yr in &period_grid {
        let freq_cycles_per_season = 1.0 / (period_yr * 12.0);
        let omega = TAU * freq_cycles_per_season;
        let mut re = 0.0_f64;
        let mut im = 0.0_f64;
        for (i, &xw) in windowed.iter().enumerate() {
            let phase = omega * (i as f64);
            re += xw * phase.cos();
            im -= xw * phase.sin();
        }
        let psd = if win_sq_sum > 1e-12 {
            (re * re + im * im) / win_sq_sum
        } else {
            0.0
        };
        // Theoretical AR(1) red-noise spectral density: S_ar1(w) = (1 - r^2) / (1 - 2r cos(w) + r^2)
        let ar1_val = (1.0 - lag1 * lag1) / (1.0 - 2.0 * lag1 * omega.cos() + lag1 * lag1).max(1e-9);
        raw_powers.push(psd);
        raw_ar1.push(ar1_val);
    }

    let sum_p: f64 = raw_powers.iter().sum::<f64>().max(1e-12);
    let sum_ar1: f64 = raw_ar1.iter().sum::<f64>().max(1e-12);

    let mut spectrum = Vec::with_capacity(period_grid.len());
    let mut dom_idx = 0_usize;
    let mut dom_power = -1.0_f64;
    let mut enso_band_sum = 0.0_f64;
    let mut decadal_band_sum = 0.0_f64;

    for (idx, &period_yr) in period_grid.iter().enumerate() {
        let norm_p = raw_powers[idx] / sum_p;
        let norm_ar1 = raw_ar1[idx] / sum_ar1;
        let ratio = if norm_ar1 > 1e-12 {
            norm_p / norm_ar1
        } else {
            0.0
        };
        if (2.0..=7.0).contains(&period_yr) {
            enso_band_sum += norm_p;
        } else if period_yr > 7.0 {
            decadal_band_sum += norm_p;
        }
        if norm_p > dom_power {
            dom_power = norm_p;
            dom_idx = idx;
        }
        spectrum.push(SpectralBandPoint {
            period_years: period_yr,
            frequency_cpy: 1.0 / period_yr,
            normalized_power: norm_p,
            ar1_red_noise_power: norm_ar1,
            red_noise_ratio: ratio,
        });
    }

    let dominant_period_years = spectrum.get(dom_idx).map_or(0.0, |p| p.period_years);
    let dominant_red_noise_ratio = spectrum.get(dom_idx).map_or(0.0, |p| p.red_noise_ratio);

    // Official NOAA CPC Episode Extractor: >=5 consecutive seasons with ONI >= +0.5 or <= -0.5
    let mut episodes = Vec::new();
    let mut idx = 0_usize;
    while idx < n {
        let val = series[idx].2;
        let pol_opt = if val >= 0.5 {
            Some(EpisodePolarity::ElNino)
        } else if val <= -0.5 {
            Some(EpisodePolarity::LaNina)
        } else {
            None
        };
        let Some(polarity) = pol_opt else {
            idx += 1;
            continue;
        };
        let start = idx;
        while idx < n {
            let v = series[idx].2;
            let matches = match polarity {
                EpisodePolarity::ElNino => v >= 0.5,
                EpisodePolarity::LaNina => v <= -0.5,
            };
            if matches {
                idx += 1;
            } else {
                break;
            }
        }
        let len = idx - start;
        if len >= 5 {
            let slice = &series[start..idx];
            let mut peak_idx = 0_usize;
            let mut peak_mag = -1.0_f64;
            let mut sum_v = 0.0_f64;
            for (k, &(_, _, v)) in slice.iter().enumerate() {
                sum_v += v;
                if v.abs() > peak_mag {
                    peak_mag = v.abs();
                    peak_idx = k;
                }
            }
            let first = slice[0];
            let last = slice[len - 1];
            let peak = slice[peak_idx];
            let is_multi_year = len >= 18; // >= 18 overlapping seasons (~1.5+ years)
            episodes.push(EnsoEpisodeRecord {
                episode_index: episodes.len() + 1,
                polarity,
                intensity_tier: classify_intensity(polarity, peak.2).to_string(),
                start_label: season_label(first.0, first.1),
                end_label: season_label(last.0, last.1),
                peak_label: season_label(peak.0, peak.1),
                start_year: first.0,
                end_year: last.0,
                duration_seasons: len,
                is_multi_year,
                peak_oni_c: peak.2,
                mean_oni_c: sum_v / (len as f64),
                integrated_oni_c_seasons: sum_v,
            });
        }
    }

    let el_ninos: Vec<&EnsoEpisodeRecord> = episodes
        .iter()
        .filter(|e| e.polarity == EpisodePolarity::ElNino)
        .collect();
    let la_ninas: Vec<&EnsoEpisodeRecord> = episodes
        .iter()
        .filter(|e| e.polarity == EpisodePolarity::LaNina)
        .collect();

    let mean_dur = |slice: &[&EnsoEpisodeRecord]| -> f64 {
        if slice.is_empty() {
            0.0
        } else {
            slice.iter().map(|e| e.duration_seasons as f64).sum::<f64>() / (slice.len() as f64)
        }
    };

    let strong_en = el_ninos.iter().filter(|e| e.peak_oni_c >= 1.5).count();
    let super_en = el_ninos.iter().filter(|e| e.peak_oni_c >= 2.0).count();
    let strong_ln = la_ninas.iter().filter(|e| e.peak_oni_c <= -1.5).count();

    EnsoClimatologyReport {
        schema_version: "pelagic_globe_enso_climatology_v1".to_string(),
        total_seasons: n,
        span_years,
        mean_oni_c: mean,
        std_dev_oni_c: std_dev,
        skewness,
        excess_kurtosis,
        lag1_autocorrelation: lag1,
        dominant_period_years,
        dominant_red_noise_ratio,
        enso_2_to_7yr_power_share_pct: enso_band_sum * 100.0,
        decadal_gt_7yr_power_share_pct: decadal_band_sum * 100.0,
        el_nino_episode_count: el_ninos.len(),
        la_nina_episode_count: la_ninas.len(),
        multi_year_el_nino_count: el_ninos.iter().filter(|e| e.is_multi_year).count(),
        multi_year_la_nina_count: la_ninas.iter().filter(|e| e.is_multi_year).count(),
        mean_el_nino_duration_seasons: mean_dur(&el_ninos),
        mean_la_nina_duration_seasons: mean_dur(&la_ninas),
        strong_el_nino_return_years: (strong_en > 0).then(|| span_years / (strong_en as f64)),
        super_el_nino_return_years: (super_en > 0).then(|| span_years / (super_en as f64)),
        strong_la_nina_return_years: (strong_ln > 0).then(|| span_years / (strong_ln as f64)),
        spectrum,
        episodes,
    }
}

impl EnsoClimatologyReport {
    pub fn to_json_pretty(&self) -> Result<String, serde_json::Error> {
        serde_json::to_string_pretty(self)
    }

    pub fn episodes_to_csv(&self) -> String {
        let mut out = String::from(
            "episode_index,polarity,intensity_tier,start_label,end_label,peak_label,duration_seasons,is_multi_year,peak_oni_c,mean_oni_c,integrated_oni_c_seasons\n",
        );
        for e in &self.episodes {
            out.push_str(&format!(
                "{},{},{},{},{},{},{},{},{:+.2},{:+.3},{:+.2}\n",
                e.episode_index,
                e.polarity.label(),
                e.intensity_tier,
                e.start_label,
                e.end_label,
                e.peak_label,
                e.duration_seasons,
                e.is_multi_year,
                e.peak_oni_c,
                e.mean_oni_c,
                e.integrated_oni_c_seasons
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn enso_climatology_detects_canonical_episodes_and_positive_skewness() {
        let rep = compute_enso_climatology_report();
        assert!(rep.total_seasons >= 915);
        assert!(
            rep.skewness > 0.15,
            "ENSO ONI must exhibit positive El Nino peak skewness, got {}",
            rep.skewness
        );
        assert!(
            rep.lag1_autocorrelation > 0.85 && rep.lag1_autocorrelation < 0.995,
            "Unexpected lag-1 autocorrelation: {}",
            rep.lag1_autocorrelation
        );
        assert!(
            (2.0..=7.0).contains(&rep.dominant_period_years),
            "Dominant ENSO spectral period should lie in 2-7 yr band, got {:.2} yr",
            rep.dominant_period_years
        );
        assert!(rep.enso_2_to_7yr_power_share_pct > 50.0);
        // Must detect landmark Super El Ninos (1982-83, 1997-98, 2015-16, 2023-24, 2026)
        let super_count = rep
            .episodes
            .iter()
            .filter(|e| e.polarity == EpisodePolarity::ElNino && e.peak_oni_c >= 2.0)
            .count();
        assert!(
            super_count >= 4,
            "Expected at least 4 Super El Nino episodes, found {super_count}"
        );
        assert!(rep.el_nino_episode_count >= 20);
        assert!(rep.la_nina_episode_count >= 18);
        assert!(rep.multi_year_la_nina_count >= 2);
    }

    #[test]
    fn enso_climatology_exports_json_and_episodes_csv() {
        let rep = compute_enso_climatology_report();
        let json = rep.to_json_pretty().expect("serialize climatology json");
        assert!(json.contains("\"dominant_period_years\""));
        assert!(json.contains("\"lag1_autocorrelation\""));
        let csv = rep.episodes_to_csv();
        assert_eq!(csv.lines().count(), rep.episodes.len() + 1);
    }
}
