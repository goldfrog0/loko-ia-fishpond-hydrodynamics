# Loko Iʻa Fishpond Hydrodynamics

MATLAB analysis of tidal exchange through the *makaha* (sluice gate) of Mokauea
fishpond, Oʻahu. The pond is modelled as a **Helmholtz resonator**: the basin
acts as a reservoir and the makaha channel as the neck, so the pond's water
level tracks the ocean tide with a reduced amplitude and a phase lag.

The analysis estimates discharge two independent ways and asks how well they
agree:

1. **Modelled** — from the rate of change of pond water level, `Q = A_basin · dh/dt`
2. **Measured** — from Sontek Argonaut velocity × cross-sectional area in the channel

Agreement is scored with RMSE (normalised by the standard deviation of the
measurement) and the Willmott skill score.

Research conducted 2020–2021 at the University of Hawaiʻi–West Oʻahu.
Observation period: **10 June – 9 July 2019**.

## Running it

Open MATLAB in the project root and run:

```matlab
MAINDRIVER
```

`MAINDRIVER.m` puts `src/` and its subfolders on the path, then runs every
stage in order. Requires the Statistics/Curve Fitting toolboxes for
`smoothdata` and `findpeaks`.

> **The stages are scripts, not functions.** Each one leaves variables in the
> base workspace that later stages read — `sontekcleaning` needs
> `noaaheight_Smooth` and `daterval` from `DataCleaning_Extraction`,
> `dischargeoverTimePArt2` needs `Q` and `SontekNew`. Running them out of order,
> or calling `clear` between them, will fail with undefined-variable errors.

## Pipeline

| Stage | Script | Produces |
|---|---|---|
| 1. Import | `src/import/{noaa,sontek,mokd2w}import.m` | `noaadata`, `SontekArgonautFlow1`, `mokd2w` |
| 2. Clean | `src/preprocess/DataCleaning_Extraction.m` | `Lokoia_data`, `daterval` (5-min grid) |
| 3. Clean | `src/preprocess/sontekcleaning.m` | `SontekNew` (measured discharge) |
| 4. Model | `src/analysis/ModelComparison1.m` | Helmholtz Γ, r, phase shift |
| 5. Discharge | `src/analysis/dischargeoverTime.m` | `Q` (modelled discharge) |
| 6. Score | `src/analysis/dischargeoverTimePArt2.m` | RMSE, Willmott skill, residuals |

Step 2 converts NOAA feet to millimetres (×304.8), smooths both series, and
interpolates them onto a shared 5-minute grid via `dateMInterp1`, which is what
makes the two records comparable at all.

## Layout

```
MAINDRIVER.m       entry point; sets up the path
src/
  fishpondRoot.m   resolves the project root so data paths survive relocation
  import/          readtable wrappers for each raw source
  preprocess/      smoothing, interpolation, inflow/outflow splitting
  model/           Manning discharge, Helmholtz ODE and resonator algebra
  analysis/        the comparison and curve-fitting scripts
  metrics/         RMSE, Willmott skill, HH, mean-centring
  legacy/          superseded drivers, kept for reference (see Known issues)
data/raw/          untouched sensor and tide-gauge exports
data/derived/      cleaned, matched and interpolated intermediates
results/figures/   exported plots (.png) and MATLAB figures (.fig)
results/sessions/  saved .mat workspace snapshots
docs/              project write-ups
```

## Data

### Raw

| File | Contents |
|---|---|
| `noaadata.csv` | NOAA tide gauge — predicted / preliminary / verified height (ft), 6-min |
| `CO-OPS_1612340_wl.csv` | Same series, quoted CO-OPS export. Station 1612340 = Honolulu |
| `SontekArgonautFlow.csv` | Sontek Argonaut: velocity X/Y (cm/s), water level (m), SNR, signal amplitude, temperature |
| `mokd2w.txt` | Mokauea distance-to-water sensor (mm) with timestamps |
| `node-009_d2w.csv` | Raw sensor node feed — POSIX timestamp, distance (mm) |
| `makahaVel.csv` | Single-column makaha velocity series |

### Derived

`SontekClean.txt` and `SontekData_cleanmatch_.txt` are cleaned/time-matched
Sontek records; `WaterLevelData_combined_20190610_20190709.csv` holds the
interpolated NOAA/Mokauea pair; `peaksdata.csv` holds peak indices used for
frequency estimation.

> Distance-to-water is **not** water level — it is measured downward from the
> sensor. `ModelComparison1.m` inverts it with a sensor height of 700 mm
> (`heightofsensor - d2w`). Any reanalysis has to keep that sign convention
> straight.

## Physical constants

Scattered through the scripts; collected here because they are easy to miss:

| Quantity | Value | Where |
|---|---|---|
| Channel length | 37.5 m | `ModelComparison1.m`, `myode.m` |
| Channel width | 1.65 m | `ModelComparison1.m`, `sontekcleaning.m` |
| Basin area `Ab` | 50 × 112.471 m² | `ModelComparison1.m` (from CFD presentation) |
| Basin area (discharge) | 5.6236e+03 | `dischargeoverTime.m` |
| Manning's n | 0.012 | `openChannel.m`, `outflow.m` |
| Sensor height | 700 mm | `ModelComparison1.m` |
| Ocean amplitude | 166 mm | `ModelComparison1.m` (curve fit) |
| Grid resolution | 5 min | `DataCleaning_Extraction.m` |

## Known issues

Carried over from the original archive, left as-is to preserve behaviour:

- **`metrics/normalize.m` shadows the MATLAB built-in.** It subtracts the mean;
  the built-in `normalize` computes a z-score. Because local functions win on
  the path the scripts get the intended mean-centring, but the name is a trap —
  the results silently change if this file ever leaves the path. Rename it
  (and its call sites in `ModelComparison1.m` and `dischargeoverTime.m`) before
  trusting it in new code.
- **Hand-patched segments.** `sontekcleaning.m` overwrites four index ranges of
  `SontekNew` with constants to paper over bad sensor stretches. These are
  magic numbers tied to this exact dataset.
- **Hard-coded alignment offsets.** `dischargeoverTime.m` uses `shift = 99` and
  `dischargeoverTimePArt2.m` uses `shft = 111` to line the two series up. The
  scores depend on these, and they were tuned by hand.
- **`legacy/driver.m` no longer runs.** It calls `openChannel(level, 2)` with
  two arguments, but `openChannel.m` now takes three (slope added). Use
  `outflow.m` for the two-argument form.
- **`model/oceanfunction.m` is incomplete** — references an undefined `TAU`.
  `myode.m` is the working ODE.

## References

See [REFERENCES.md](REFERENCES.md). The source PDFs are kept outside this
repository for copyright reasons.

## License and data use

The **code** in this repository is licensed under the
[GNU General Public License v3.0](LICENSE). Copyright © 2026 Xavier Garrido.
Derivative works must remain under the GPL.

The **data is a separate matter** — the GPL is a software license and does not
govern the datasets in `data/`:

- `data/raw/noaadata.csv` and `data/raw/CO-OPS_1612340_wl.csv` come from the
  **NOAA CO-OPS** tide gauge at station 1612340 (Honolulu) and are US
  Government works in the public domain.
- The **Mokauea fishpond measurements** — the Sontek Argonaut record, the
  distance-to-water sensor feed, and everything derived from them — were
  collected at a working loko iʻa that is cared for by its community. They are
  published here to support the research, not as an open dataset. If you want
  to reuse them, please get in touch first so the appropriate stewards can be
  credited and consulted.

Please cite the write-ups in `docs/` if this work informs your own.
