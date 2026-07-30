# References

The background reading for this project is **third-party copyrighted material**
and is deliberately not tracked in this repository. The PDFs live outside the
repo, alongside it:

```
/home/ziz/development/Fishpond Reference/
```

Keeping them out of version control matters because git history is permanent —
once a copyrighted file is committed, removing it later requires rewriting
history, not just deleting the file.

## Theory

- **Battjes, J. A. & Labeur, R. J.** *Unsteady Flow in Open Channels.*
  Cambridge University Press, 2017. ISBN 978-1-107-15029-4.
  — Governing equations for the channel/makaha flow.

- **Battjes, J. A.** *CTB3350: Open Channel Flow.* TU Delft course reader, 2014.
  — Manning's equation and the open-channel discharge relations used in
  `src/model/openChannel.m` and `src/model/outflow.m`.

- *Mass-Spring-Damper Theory* (`reading-3b.pdf`).
  — The damped-oscillator analogy behind the Helmholtz resonator treatment:
  the amplitude ratio `r` and phase lag `θ` in `src/model/rcalc.m` and
  `src/model/phasecalc.m` are the standard forced-oscillator results.

## Tidal resonators and inlets

- **van de Berg, Willem Jan.** *Laboratory experiments with tidal Helmholtz
  resonators.* 3 September 2003.
  — Direct precedent: the Helmholtz-resonator model of a basin connected to the
  sea through a narrow channel, which is the framing this project applies to a
  loko iʻa.

- **Willems, Joost.** *Investigation of the sand losses which occur during
  construction of a closure dam in a tidal inlet.* MSc thesis, TU Delft,
  8 November 2013. Committee: M. J. F. Stive, R. J. Labeur,
  G. L. M. van der Schrieck, C. Langeveld, J. Kroon.
  — Tidal inlet hydrodynamics.

## This project's own write-ups

Tracked in `docs/`:

- **Garrido, Xavier.** *Hawaiian Fishpond Analysis.* BS Natural Science
  (Applied Mathematics), University of Hawaiʻi–West Oʻahu, 29 April 2019.
  Supervisor: Esther Widiasih, PhD.
- **Garrido, Xavier.** *Preliminary Results and Theorems for Future Loko Iʻa
  Research*, 29 April 2021. — Derives the ODE solution and the
  amplitude/phase relations the code implements.

## Data sources

- **NOAA CO-OPS**, station **1612340** (Honolulu, HI) — tide gauge, public domain.
- **Sontek Argonaut** acoustic Doppler current meter — in-channel deployment.
- **Mokauea distance-to-water sensor node** (`node-009`) — pond-side water level.
