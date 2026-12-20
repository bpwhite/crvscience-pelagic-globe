# PelagicGlobe (`pelagic-globe` v1.1.0)

Native `#![forbid(unsafe_code)]` Rust 3D ocean circulation, conformal **Spilhaus World Ocean Map in a Square** (`ESRI:54099` / `PROJ +proj=spilhaus`), and **NOAA ENSO (El Niño / La Niña)** desktop workstation built on `eframe`/`egui` `0.31`, `wgpu` `24.0` WGSL shaders, `glam` `0.29`, `rusqlite` `0.32` (WAL mode), and `clap` `4.5`.

![PelagicGlobe Workbench](validation/headless_screenshot.png)

## Documentation

- [User Guide](docs/USER_GUIDE.md) — Workspace walkthrough, interactive controls, live ERDDAP ingestion, bookmarking, and CSV/SVG exports.
- [Scientific Methods & Equations](docs/SCIENTIFIC_METHODS.md) — Mathematical formulation of the conformal Spilhaus projection, Jacobian velocity rotation, spherical RK2 Lagrangian advection, historical ENSO flavors, and tropical Pacific `20°C` thermocline masking.

## Scientific Summary

- **High-Fidelity 3D Rotating Ocean Globe & Seamless Spilhaus Morph**:
  - Parameterizes a conformal Spilhaus square mesh `(u, v) ∈ [-1, 1]²` mapped onto the 3D sphere via the Bulirsch AGM Jacobi elliptic inverse (`sn, cn, dn`), enabling continuous `0% ↔ 100%` morphing along the East Asia–Bering Strait–South America cut seam.
  - Renders solar directional shading, ocean Blinn-Phong specular sun-glint, Rayleigh atmospheric Fresnel limb glow, bathymetric/thermal color ramps, and an optional synchronized bottom-right Spilhaus inset (`Docked Square`, `3×3 Periodic Mosaic`, or `Hidden`).
- **Exact Conformal Spilhaus Engine (`src/spilhaus.rs`)**:
  - Implements the oblique Adams World in a Square II formulation (`lon_0 = 66.94970198°E`, `lat_0 = 49.56371678°S`, `azimuth = 40.17823482°`, `K(1/2) = 1.854074677301372`) with sub-arcsecond (`< 10⁻⁷ deg`) round-trip inversion, unclamped `3×3` periodic mosaic continuation, and local forward Jacobian `∂(u, v)/∂(East, North)` rotation for exported SVG current vectors.
- **Complete 1950–2026 NOAA CPC ERSSTv6 El Niño / La Niña Dataset (`src/enso.rs`)**:
  - Embeds the 3-month running mean Oceanic Niño Index (ONI) in Niño 3.4 from `1950 DJF` through `2026 ASO (+2.5°C)` across 11 landmark historical episodes (`super-2026` through `neutral-1990` at `1990 DJF +0.2°C`).
  - Differentiates Canonical Eastern Pacific (`1997–98`), Central Pacific Modoki (`2009–10`), Mixed Super + NE Pacific Warm Blob (`2015–16`), and Global Heatwave (`2023–24`) flavors, and evaluates tropical Pacific `20°C` isotherm thermocline depth (`120°E–80°W`, `|lat| ≤ 20°`, masked cleanly outside the tropical Pacific).
- **Spherical Surface Lagrangian Drifters & 14 Major Currents (`src/currents.rs`)**:
  - Advects 4,200 RK2 drifters with `1 / cos(lat)` spherical zonal scaling across 14 verified ocean currents (`acc`, `gulf_stream`, `kuroshio`, `agulhas`, `necc_pacific`, `cromwell_euc`, `sec_pacific`, `nec_pacific`, `humboldt`, `california`, `itf`, `eac`, `brazil`, `benguela`).
  - Excludes `ThermalRegime::SubsurfaceEquatorial` (`cromwell_euc`, `91–200 m`) from surface velocity sampling, eliminates shared-vertex polyline double-counting by selecting the closest segment per current, normalizes tangent directions with `cos(lat)` metric weighting, and splits dateline-crossing (`|Δlon| > 180°`) tracks cleanly across `±180°`.
- **Live NOAA CoastWatch ERDDAP & Local Satellite Raster Ingestion (`src/raster.rs`)**:
  - Fetches live HTTPS NOAA OISST v2.1 (`ncdcOisst21Agg` / `ncdcOisst21NrtAgg`, `0.25°`) and NESDIS altimetry currents (`nesdisSSH1day`, `ugos`/`vgos`, 2017–present) with selectable grid stride (`2`–`16`) and SQLite WAL tile caching, or imports local ERDDAP `.json`, gridded `.csv` (`lat,lon,sst,anom,u,v`), and equirectangular `.png`/`.jpg` maps.

## Controls & Hotkeys

All keyboard shortcuts are guarded by `!ctx.wants_keyboard_input()` so typing in bookmark or export text fields never triggers viewport actions.

| Input | Action | Notes |
| --- | --- | --- |
| `Left Drag` | Orbit 3D globe / Pan 2D map | Disables auto-rotate on globe orbit |
| `Scroll Wheel` | Zoom in / out (`0.55×`–`2.8×`) | Smoothly scales globe, 2D map, or Spilhaus square |
| `Double Click` | Reset camera & zoom | Restores default Pacific camera framing |
| `Hover Cursor` | Live telemetry readout | Displays `lon/lat`, surface class, SST, `ΔSST`, `u/v`, `\|V\|`, and `20°C` depth |
| `Space` | Play / Pause timeline | Steps `1950 DJF → 2026 ASO` chronologically |
| `Left` / `Right` | Step 1 season back / forward | Advances or rewinds 3-month ONI window |
| `1` / `2` / `3` | Switch view mode | `1` = 3D Globe, `2` = 2D World Map, `3` = Spilhaus Square |
| `R` | Reset camera | Resets yaw (`2.55 rad`), pitch (`0.14 rad`), pan, and zoom |
| `Ctrl+K` | Open fuzzy Command Palette | Quick-jump (`Up`/`Down`/`Enter`/`Esc`) across Globe/Spilhaus morph, ENSO flavors, thermocline, Niño-box budget & exports |
| `F1` / `Esc` | Toggle / Close modals | Dismisses Command Palette (`Ctrl+K`) or About dialog (`F1`) |

## CLI Flags

| Flag | Default | Description |
| --- | --- | --- |
| `--episode <slug>` | — | Load a historical ENSO preset (`super-2026`, `strong-2023`, `lanina-2020`, `super-2015`, `modoki-2009`, `lanina-1999`, `super-1997`, `lanina-1988`, `super-1982`, `lanina-1973`, `neutral-1990`) |
| `--oni <celsius>` | — | Override active ONI value (`°C`, hyphen values supported) |
| `--self-test` | `false` | Run headless Spilhaus, mesh, and thermocline diagnostic checks and exit |
| `--project-coord <lon,lat>` | — | Project `lon,lat` into normalized Spilhaus `(u, v)` and round-trip inverse |
| `--dump-oni-csv <path>` | — | Write embedded 1950–2026 NOAA CPC ERSSTv6 ONI table as CSV and exit |
| `--dump-enso-digest-csv <path>` | — | Export comparative Niño-3.4 / eastern-Pacific `20°C` thermocline anomaly digest across historical ENSO events as CSV |
| `--dump-enso-digest-json <path>` | — | Export comparative Niño-3.4 / thermocline anomaly digest across historical ENSO events as JSON |
| `--dump-currents-csv <path>` | — | Export 14-current ENSO velocity modulation (`Δ\|V\|`) & specific kinetic energy (`0.5\|V\|²`) budget as CSV |
| `--dump-currents-json <path>` | — | Export 14-current ENSO velocity modulation & specific kinetic energy budget as JSON |
| `--dump-basin-diagnostic-json <path>` | — | Export Niño 1+2/3/3.4/4, Trans-Niño Index (`TNI`), and zonal `20°C` thermocline tilt JSON |
| `--trace-drifter <lon,lat>` | — | Trace a spherical RK4 Lagrangian surface drifter trajectory with coastal masking and print JSON summary |
| `--drift-days <days>` | `60.0` | Drift integration duration in days for `--trace-drifter` and `--dump-drifter-*` |
| `--dump-drifter-csv <path>` | — | Export 13-surface-current RK4 Lagrangian ENSO dispersion ensemble as CSV |
| `--dump-drifter-json <path>` | — | Export 13-surface-current RK4 Lagrangian ENSO dispersion ensemble as JSON |
| `--dump-enso-climatology-json <path>` | — | Export 1950–2026 NOAA CPC ONI Hann-windowed spectral periodogram, AR(1) red-noise ratio, skewness, return periods & episode catalog as JSON |
| `--dump-enso-episodes-csv <path>` | — | Export 1950–2026 official NOAA CPC El Niño / La Niña episode catalog (`≥5` consecutive seasons at `|ONI| ≥ 0.5°C`) as CSV |
| `--kinematics-at <lon,lat>` | — | Evaluate spherical relative vorticity (`ζ`), horizontal divergence (`∇·u`), Okubo–Weiss `W`, Coriolis `f`, and local Rossby number (`Ro`) at `lon,lat` as JSON |
| `--dump-kinematics-json <path>` | — | Export 13-surface-current Okubo–Weiss vorticity/strain audit & Equatorial Pacific cold-tongue divergence comparison as JSON |
| `--dump-kinematics-csv <path>` | — | Export 13-surface-current Okubo–Weiss vorticity/strain & local Rossby number audit as CSV |
| `--ohc-at <lon,lat>` | — | Evaluate point upper-ocean heat content (`0–300 m` `OHC`), Tropical Cyclone Heat Potential (`TCHP` > `26°C`), reduced gravity `g'`, and 1st-baroclinic wave speed `c₁` as JSON |
| `--dump-thermodynamics-json <path>` | — | Export Equatorial Pacific Meinen–McPhaden Warm Water Volume (`WWV`), `0–300 m` `OHC`, Kelvin/Rossby wave transit & Bjerknes coupling audit across active + 11 ENSO presets as JSON |
| `--dump-thermodynamics-csv <path>` | — | Export Equatorial Pacific `WWV`, `OHC_300`, Kelvin/Rossby wave transit & Bjerknes air-sea coupling audit as CSV |
| `--air-sea-at <lon,lat>` | — | Evaluate surface wind stress (`τ_x, τ_y`), Ekman transport/depth/pumping (`w_E`), COARE bulk latent/sensible/net heat fluxes & thermal buoyancy flux at `lon,lat` as JSON |
| `--dump-air-sea-json <path>` | — | Export 4 Eastern Boundary Upwelling Systems (Humboldt, California, Benguela, Canary) Bakun CUI, Equatorial Ekman pumping, Subtropical Gyre Sverdrup transport (`Sv`) & COARE heat budget as JSON |
| `--dump-air-sea-csv <path>` | — | Export EBUS Bakun CUI, Equatorial/ACC Ekman pumping & bulk air-sea heat flux audit as CSV |
| `--export-spilhaus-svg <path>` | — | Export Jacobian-rotated Spilhaus World Ocean SVG (`ESRI:54099`) and exit |
| `--fetch-erddap <date\|last>` | — | Fetch live NOAA OISST v2.1 + NESDIS currents for `YYYY-MM-DD` or `last` |
| `--erddap-stride <2..16>` | `8` | Subsampling stride on `0.25°` ERDDAP grids (`4` = `1.0°`, `8` = `2.0°`) |
| `--import-raster <path>` | — | Import local ERDDAP `.json`, gridded `.csv` (`lat,lon,sst,anom,u,v`), or `.png`/`.jpg` |
| `--headless-screenshot <path>` | — | Render offscreen `1600×1000` RGBA PNG without opening a GUI window |
| `--screenshot-view <1\|2\|3>` | `1` | Headless capture preset (`1` = 3D Globe 1997, `2` = 2D Map 2015, `3` = Spilhaus 1973) |

## Quickstart

```bash
# Run full unit & CLI test suite
cargo test --all-targets

# Launch the interactive 3D wgpu + egui desktop globe workstation
cargo run --release

# Run headless diagnostics, CSV/SVG export, and offscreen GPU captures
cargo run --release -- --self-test
cargo run --release -- --episode super-2026 --project-coord=-125.0,44.6
cargo run --release -- --dump-oni-csv oni_1950_2026.csv
cargo run --release -- --episode super-2015 --export-spilhaus-svg spilhaus_enso_2015.svg
cargo run --release -- --fetch-erddap 2023-12-15 --erddap-stride 8
cargo run --release -- --headless-screenshot validation/headless_screenshot.png --screenshot-view 1
```

## Validation & Quality Metrics

- **Automated Tests (`cargo test --release`)**: `46/46` passing (`37` library unit tests + `9` CLI parser tests; `0` failed, `0` ignored), covering Spilhaus origin/seam/round-trip accuracy, Jacobian velocity vector rotation & unclamped `3×3` mosaic continuity, historical ENSO flavor spatial separation & Niño 1+2/3/3.4/4 / Trans-Niño Index (`TNI`) / thermocline comparative digest CSV/JSON export, 1950–2026 ONI spectral periodogram / AR(1) red-noise / official episode catalog & asymmetry climatology CSV/JSON export, 14-current ENSO velocity modulation & EKE budget CSV/JSON export, spherical RK4 Lagrangian drifter trajectory & 13-current ENSO dispersion ensemble CSV/JSON export, spherical relative vorticity / divergence / Okubo–Weiss `W` & local Rossby number kinematics CSV/JSON export, Equatorial Pacific Warm Water Volume (`WWV`) / `0–300 m` Upper-Ocean Heat Content (`OHC`) / `TCHP` / 1st-baroclinic Kelvin-Rossby transit & Bjerknes feedback CSV/JSON export, surface wind-driven Ekman upwelling / Bakun Coastal Upwelling Index (`CUI`) across 4 EBUS / Subtropical Gyre Sverdrup transport (`Sv`) & COARE bulk air-sea heat/buoyancy flux CSV/JSON export, tropical Pacific `20°C` thermocline masking & `neutral-1990` preset consistency, Cromwell EUC surface exclusion (`u < -0.35 m/s` at `(-150°, -3°)`), `Ctrl+K` fuzzy command palette with `ArrowUp`/`ArrowDown` navigation, ERDDAP `0–360°` & CSV `u,v` raster ingestion (`has_velocity == true`), WGSL shader layer dispatch, and SQLite WAL bookmark CRUD.
- **Validation Artifacts**: See [validation/pelagic_globe_validation_summary.json](validation/pelagic_globe_validation_summary.json), `1600×1000` headless renders in `validation/`, companion preprint [`Preprints/`](Preprints/README.md) (`APP-PREPRINT-22`, Zenodo Concept DOI [`10.5281/zenodo.24442089`](https://doi.org/10.5281/zenodo.24442089)), and [`CITATION.cff`](CITATION.cff).

## License & Attribution

Licensed under the **GNU General Public License v3.0 or later (`GPL-3.0-or-later`)**. See [LICENSE](LICENSE) for full terms.

- **Repository**: <https://github.com/bpwhite/crvscience-pelagic-globe>
- **Zenodo Concept DOI**: <https://doi.org/10.5281/zenodo.24442089>
- **CRV Science Open-Source Apps**: <https://crvscience.com/apps>
- **Copyright**: Copyright CRV Science Network (<https://crvscience.com>)
