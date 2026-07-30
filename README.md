# Loko Iʻa Fishpond Hydrodynamics

Modelling tidal exchange through the *makaha* (sluice gate) of Mokauea fishpond
in Keʻehi, Oʻahu — how much water moves in and out of the pond, and how well
that can be predicted from tide data alone.

Loko iʻa are a Native Hawaiian aquaculture system that fed communities for
centuries. Mokauea suffers from restricted circulation, which drives up
salinity and traps sediment. Cultural practitioners have proposed adding a
second channel to improve flow. Being able to model how channel geometry
governs exchange is what makes that question answerable.

Research conducted 2019–2021 at the University of Hawaiʻi–West Oʻahu.
Observation period: **10 June – 9 July 2019**.

## The model

The pond basin fills and drains through a narrow channel, so it cannot follow
the ocean instantly. It lags the tide, and never reaches the full tidal range.
That is a **first-order relaxation**:

$$\tau\frac{d\zeta_b}{dt} + \zeta_b(t) = \zeta_s(t)$$

with $\zeta_b$ the pond surface elevation, $\zeta_s$ the sea surface forcing
it, and $\tau$ a time constant set by the channel geometry:

$$\tau \equiv \frac{8}{3\pi}\chi\frac{A_b}{gA_c^2}\hat{Q}$$

For a sinusoidal tide $\zeta_s(t) = \hat{\zeta_s}\cos(\omega t)$ the transient
decays and the solution converges to

$$\zeta_b(t) = r\hat{\zeta_s}\cos(\omega t - \theta), \qquad
r = \frac{1}{\sqrt{1+(\omega\tau)^2}}, \qquad \tan\theta = \omega\tau$$

The pond reproduces the tide with amplitude cut by $r$ and delayed by $\theta$.
Both follow from $\tau$ alone — one parameter predicts both the damping and the
lag, which is what makes the model worth fitting. Derivation in
[`docs/Fishpond_ODE.pdf`](docs/Fishpond_ODE.pdf).

### The Helmholtz resonator (alternate model)

We also tested a second-order formulation, treating the basin as a resonator
cavity and the channel as its neck, following van de Berg's tidal-resonator
experiments (see [REFERENCES.md](REFERENCES.md)):

$$\frac{l}{g}\frac{A_b}{A_c}\frac{d^2\eta_b}{dt^2} + \tau\frac{d\eta_b}{dt} + \eta_b = \eta_s$$

The second-derivative term gives the system a natural frequency, so unlike the
first-order model it can *amplify* the tide near resonance rather than only
damping it. It lives in `lokoia/helmholtz.py` and is kept for comparison. **The
first-order model above is the primary one for this project.**

### Discharge

Discharge is estimated two independent ways and the two are compared:

- **Modelled** — from the rate of change of pond level, $Q = A_b\,dh/dt$
- **Measured** — Sontek Argonaut velocity × channel cross-section, $Q = CV$

scored by RMSE (normalised by the measurement's standard deviation) and the
Willmott skill score.

## Status

The project is being ported from MATLAB to Python. The original MATLAB is
preserved under `legacy/` and still runs; new work happens in `lokoia/`.

| Component | State |
|---|---|
| First-order model (`lokoia/model.py`) | Ported, 24 tests passing |
| Helmholtz model (`lokoia/helmholtz.py`) | Ported, not yet validated against legacy output |
| τ calibration (`notebooks/tau_calibration.ipynb`) | Done — see Porting notes |
| Data ingestion | Prototyped in the notebook, not yet a module |
| grogdata query support | Not started |
| Legacy MATLAB (`legacy/`) | Frozen reference |

## Install

```bash
python3 -m venv venv
./venv/bin/pip install -r requirements.txt -r requirements-dev.txt
./venv/bin/pip install -e .
./venv/bin/python -m pytest tests/ -q
```

```python
from lokoia import Makaha, simulate, amplitude_ratio

pond = Makaha()                      # Mokauea geometry
basin = simulate(t, ocean, tau_=pond.tau)
```

`simulate` integrates against real measured tide series — uneven sampling and
all — using an exponential integrator that is exact for piecewise-linear
forcing. That matters because tide records are sampled every 5–6 minutes, coarse
relative to $\tau$, and a naive explicit step visibly damps the result.

## Porting notes

Three things found while porting that affect how results should be read.

**1. Operator precedence in $\tau$ and $\Gamma$ — FIXED.** The thesis defines
the coefficient as $8/(3\pi) \approx 0.849$. The MATLAB wrote `8/3*pi`, which
evaluates left-to-right as $(8/3)\pi \approx 8.378$ — too large by $\pi^2$.
It appeared in `rcalc.m`, `phasecalc.m`, `myode.m`, `ModelComparison1.m`,
`numericCompPt2.m` and `AnalyticComp.m`.

`myode.m` and `numericCompPt2.m` compounded it with `Ab/g*(Ac^2)`, which is
$(A_b/g)A_c^2$ rather than $A_b/(gA_c^2)$ — a further factor of $A_c^4$. The
combined error in $\tau$ was about $1.4\times10^8$.

That these were typos and not intent is settled by `AnalyticComp.m:60`, which
already wrote the same quantity **correctly** as `(Ab/(g*Ac^2)*Qh)`.

All six sites now read `8/(3*pi)`, and the two compounded ones read
`Ab/(g*Ac^2)`, matching the thesis and the Python. `tests/test_model.py`
keeps a regression test that fails if the old form is ever reintroduced.

> This changes the numbers the legacy MATLAB produces. Every figure currently
> in `results/` predates commit `6bb5209` and was generated with the
> uncorrected constants.

**2. The hand-tuned offsets are not phase lag.** `dischargeoverTime.m` uses
`shift = 99` and `dischargeoverTimePArt2.m` uses `shft = 111` samples on the
5-minute grid — 8.25 h and 9.25 h. A first-order model cannot produce those:
$\theta \le \pi/2$ caps the lag at a quarter period, which for the M2 tide is
3.1 h. So these are **dataset alignment offsets** between instruments, not the
model's $\theta$. Do not fit one to the other.

**3. $\tau$ — calibrated, and the geometric formula reconciled.** Calibrated against
the 2019 record in
[`notebooks/tau_calibration.ipynb`](notebooks/tau_calibration.ipynb):

- **Empirically $\tau \approx 10{,}000$ s** (2.8 h), $R^2 = 0.74$, versus
  118 mm RMSE for the null "pond equals ocean". Per-window fitting reaches
  $R^2 \approx 0.85$ at spring tides.
- **The formula is correct; the substitution was not — RESOLVED.** Re-derived
  from Battjes & Labeur (2017) §6.2–6.3. Their Eq. (6.19) is exactly the
  thesis expression, $\tau \equiv \frac{8}{3\pi}\chi\frac{A_b}{gA_c^2}\hat{Q}$
  — the channel length $l$ is absorbed into $\chi$ by Eq. (6.9), so it
  correctly does not appear separately.

  The error was that **$A_c$ is the channel cross-section, width × depth
  (≈0.27 m²), and the code used width × length (61.9 m²)** — the channel's
  plan area. That is a factor of 228 in $A_c$, and since $\tau \propto
  1/A_c^2$, a factor of ~52,000 in $\tau$. With the cross-section restored,
  Eq. (6.19) gives $\tau \approx 9{,}800$ s at the shallow end of the tidal
  range against the fitted 10,046 s — within 3%, from geometry alone.

  $\hat{Q} = 0.073$ m³/s turns out to be right, corroborated three ways: the
  legacy value, $A_b\omega\hat{\zeta_b}$ from the fitted M2 pond amplitude
  (0.0730), and the mean $|Q|$ measured by the Sontek (0.0735).

  Fixed in `myode.m`, `ModelComparison1.m`, `AnalyticComp.m` and in
  `lokoia.Makaha`, which now derives $A_c$, $R$, $c_f$ and $\chi$ from depth
  rather than hard-coding them.
- **One $\tau$ is not consistent across constituents.** For a first-order
  filter $r = \cos\theta$, so $\tau$ from amplitude must equal $\tau$ from
  phase. K1 agrees to 2% (12,209 s vs 12,471 s); M2 and N2 are off by 8× and
  21×. The diurnal band is well described, the semidiurnal band is not.
- **$\tau$ falls as the tide grows** — Pearson $\approx -0.75$ against tidal
  range, robust across quality filters. This initially looked like it
  contradicted the theory, which appears to predict $\tau \propto \hat{Q}$.
  It does not: $A_c$ is the *instantaneous* cross-section, so deeper water at
  springs means larger $A_c$ and, through $\tau \propto 1/A_c^2$, a smaller
  $\tau$. That term dominates the $\hat{Q}$ growth. Freezing $A_c$ at a
  constant — as both the legacy MATLAB and the first version of the Python
  did — hides this entirely. The measured anti-correlation is the theory
  behaving correctly.

Ruled out along the way: a GMT/HST clock mismatch (a ±10 h shift makes the fit
much worse) and sensor clipping (the d2w distribution is smooth at both rails).

Note the legacy `rcalc.m` computes $\chi = 0.5 + 0.75\,l/R$ rather than the
flat `0.5` in `myode.m`.

Separately, `rcalc.m` forms `(1 - w^2/natF)^2` where `natF` is a frequency, so
the bracket is not dimensionless — it should likely be `natF^2`.
`lokoia/helmholtz.py` reproduces the legacy expression as written so the
Python matches the original numbers, with the discrepancy flagged in-place.

## Roadmap

- [x] Jupyter prototyping in `notebooks/`
- [x] Calibrate $\tau$ against the 2019 record — done, and it rules the single-$\tau$
      first-order model out for the semidiurnal band
- [x] Re-derive the geometric $\tau$ from Battjes & Labeur — done, the error was
      $A_c$ as plan area instead of cross-section
- [ ] Try the second-order Helmholtz model against the same record, or drop the
      linearization and integrate quadratic drag with a depth-dependent $A_c$
- [ ] Ingest d2w data from [grogdata](https://grogdata.soest.hawaii.edu/)
      (the smartcoastlines.org sensor network) and add query support
- [ ] Promote the notebook's loaders into a `lokoia.data` module with tests
- [ ] Validate the Python against the legacy MATLAB outputs in `results/`
- [ ] Retire the MATLAB once parity is demonstrated

## Layout

```
lokoia/            Python package (current work)
  model.py         first-order relaxation model  <- primary
  helmholtz.py     second-order resonator        <- alternate
tests/             pytest suite
notebooks/         Jupyter prototyping
legacy/            the original MATLAB, frozen
  MAINDRIVER.m     entry point; sets up the path
  src/             import, preprocess, model, analysis, metrics, superseded
data/raw/          untouched sensor and tide-gauge exports
data/derived/      cleaned, matched and interpolated intermediates
results/figures/   exported plots (.png) and MATLAB figures (.fig)
results/sessions/  saved .mat workspace snapshots
docs/              project write-ups
```

### Running the legacy MATLAB

Open MATLAB in `legacy/` and run `MAINDRIVER`. The stages are **scripts, not
functions**: each leaves variables in the base workspace that later stages
read, so they must run in order, and `clear` between them will break the
pipeline.

| Stage | Script | Produces |
|---|---|---|
| 1. Import | `src/import/{noaa,sontek,mokd2w}import.m` | `noaadata`, `SontekArgonautFlow1`, `mokd2w` |
| 2. Clean | `src/preprocess/DataCleaning_Extraction.m` | `Lokoia_data`, `daterval` (5-min grid) |
| 3. Clean | `src/preprocess/sontekcleaning.m` | `SontekNew` (measured discharge) |
| 4. Model | `src/analysis/ModelComparison1.m` | Helmholtz Γ, r, phase shift |
| 5. Discharge | `src/analysis/dischargeoverTime.m` | `Q` (modelled discharge) |
| 6. Score | `src/analysis/dischargeoverTimePArt2.m` | RMSE, Willmott skill, residuals |

Other known issues in the legacy code: `metrics/normalize.m` shadows the
MATLAB built-in (it mean-centres; the built-in computes a z-score);
`sontekcleaning.m` overwrites four index ranges with constants to patch bad
sensor stretches; `src/superseded/driver.m` no longer runs because it calls
`openChannel` with two arguments where the current version takes three.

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

| Quantity | Value | Where |
|---|---|---|
| Channel length $l$ | 37.5 m | `ModelComparison1.m`, `myode.m` |
| Channel width | 1.65 m | `ModelComparison1.m`, `sontekcleaning.m` |
| Basin area $A_b$ | 50 × 112.471 m² | `ModelComparison1.m` (from CFD presentation) |
| Basin area (discharge) | 5.6236e+03 | `dischargeoverTime.m` |
| Manning's $n$ | 0.012 | `openChannel.m`, `outflow.m` |
| Sensor height | 700 mm | `ModelComparison1.m` |
| Ocean amplitude $\hat{\zeta_s}$ | 166 mm | `ModelComparison1.m` (curve fit) |
| Discharge amplitude $\hat{Q}$ | 0.073 m³/s | `myode.m` |
| Grid resolution | 5 min | `DataCleaning_Extraction.m` |

## Use of AI assistance

Claude (Anthropic) was used for two things on this repository:

- **Organizing the original files.** The 2020–2021 MATLAB archive was a single
  flat directory. Claude sorted it into the structure now under `legacy/`,
  removed duplicated and dead files, and fixed hard-coded absolute paths that
  prevented the code from running. The numerical content of the MATLAB was not
  altered.
- **Porting functionality to Python.** The `lokoia/` package and its tests were
  written with Claude's assistance, working from the equations in `docs/`.

The research, the derivations in `docs/`, and the written papers are the
author's own work.

## References

See [REFERENCES.md](REFERENCES.md). The source PDFs are kept outside this
repository for copyright reasons.

## License and data use

The **code** is licensed under the [GNU General Public License v3.0](LICENSE).
Copyright © 2026 Xavier Garrido. Derivative works must remain under the GPL.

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
