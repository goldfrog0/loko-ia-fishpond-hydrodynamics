"""The Helmholtz-resonator model -- the alternate formulation we tested.

Where :mod:`lokoia.model` treats the pond as a first-order relaxation, this
treats it as a second-order resonator: the basin is the cavity and the makaha
channel is the neck, exactly as in van de Berg's tidal-resonator experiments
(see ``REFERENCES.md``). The thesis (§3.2) writes it as

.. math::

    \\frac{l}{g}\\frac{A_b}{A_c}\\frac{d^2\\eta_b}{dt^2}
    + \\tau\\frac{d\\eta_b}{dt} + \\eta_b = \\eta_s

The extra second-derivative term admits a natural frequency, so unlike the
first-order model this one can *amplify* the tide near resonance rather than
only damping it. That is the interesting difference between the two, and the
reason both were carried.

This module is kept for comparison against :mod:`lokoia.model`. The first-order
model is the primary one for this project.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .model import G


def natural_frequency(
    *,
    basin_area: float,
    channel_area: float,
    channel_length: float,
    g: float = G,
) -> float:
    """Undamped natural frequency of the basin-channel resonator, rad/s.

    .. math:: \\omega_0 = \\sqrt{\\frac{g}{l}\\frac{A_c}{A_b}}
    """
    return float(np.sqrt((g / channel_length) * (channel_area / basin_area)))


def gamma(
    *,
    chi: float,
    basin_area: float,
    channel_area: float,
    omega: float,
    ocean_amplitude: float,
    g: float = G,
) -> float:
    """Dimensionless damping parameter :math:`\\Gamma`.

    .. math::

        \\Gamma = \\frac{8}{3\\pi}\\chi
        \\left(\\frac{A_b}{A_c}\\right)^2
        \\frac{\\omega^2\\hat{\\zeta_s}}{g}

    Note:
        As with :func:`lokoia.model.tau`, the legacy MATLAB used to write the
        leading coefficient as ``8/3*pi``, which evaluates to :math:`(8/3)\\pi`
        rather than :math:`8/(3\\pi)`. That has been corrected in the MATLAB;
        both now follow the thesis.
    """
    return (
        (8.0 / (3.0 * np.pi))
        * chi
        * (basin_area / channel_area) ** 2
        * (omega**2 * ocean_amplitude)
        / g
    )


def amplitude_ratio(*, gamma_: float, omega: float, omega_0: float) -> float:
    """Amplitude ratio ``r`` for the resonator.

    Ported from ``legacy/src/model/rcalc.m``:

    .. math::

        r = \\frac{1}{\\sqrt{2}\\Gamma}
        \\sqrt{-u + \\sqrt{u^4 + 4\\Gamma^2}}, \\quad
        u = \\left(1 - \\frac{\\omega^2}{\\omega_0}\\right)^2

    Warning:
        The ``u`` term reproduces the legacy MATLAB literally, including its
        dimensional inconsistency -- ``rcalc.m`` divides ``w^2`` by ``natF``
        rather than by ``natF^2``, so the bracket is not the dimensionless
        detuning the standard resonator result calls for. Preserved as-is so
        the Python reproduces the original numbers; see the README's "Porting
        notes" before relying on this for new work.
    """
    if gamma_ <= 0:
        raise ValueError(f"gamma_ must be positive, got {gamma_}")
    u = (1.0 - (omega**2) / omega_0) ** 2
    return float(
        (1.0 / (np.sqrt(2.0) * gamma_)) * np.sqrt(-u + np.sqrt(u**4 + 4.0 * gamma_**2))
    )


def phase_lag(*, gamma_: float, omega: float, omega_0: float) -> float:
    """Phase lag ``theta`` for the resonator, in radians.

    Ported from ``legacy/src/model/phasecalc.m``:
    :math:`\\theta = \\arctan(\\Gamma r / u)`. Carries the same caveat about
    ``u`` as :func:`amplitude_ratio`.
    """
    u = (1.0 - (omega**2) / omega_0) ** 2
    r = amplitude_ratio(gamma_=gamma_, omega=omega, omega_0=omega_0)
    return float(np.arctan(gamma_ * r / u))


def simulate(
    t: ArrayLike,
    ocean: ArrayLike,
    *,
    tau_: float,
    basin_area: float,
    channel_area: float,
    channel_length: float,
    g: float = G,
    initial: tuple[float, float] | None = None,
    max_step: float | None = None,
) -> NDArray[np.float64]:
    """Integrate the second-order equation against a measured tide.

    Reduces the ODE to a first-order system and steps it with RK4, subdividing
    each sample interval as needed for stability. Returns basin elevation only.

    Sub-stepping is not optional here. With realistic Mokauea parameters the
    system is stiff: the damping eigenvalue is :math:`\\tau/m` where
    :math:`m = (l/g)(A_b/A_c)`, giving :math:`h\\lambda \\approx 38` on the
    5-minute sampling of the tide records -- far outside RK4's stability
    region of roughly 2.8, so a single step per sample diverges to NaN. The
    natural period (~0.5 h) is also short relative to the sampling.

    Args:
        initial: ``(elevation, velocity)`` at ``t[0]``. Defaults to
            ``(ocean[0], 0.0)``.
        max_step: Longest internal step to take, in seconds. Defaults to
            whatever keeps both the damping and the natural oscillation
            resolved.

    Returns:
        Basin elevation at each time in ``t``.
    """
    t_arr = np.asarray(t, dtype=float)
    ocean_arr = np.asarray(ocean, dtype=float)
    if t_arr.shape != ocean_arr.shape:
        raise ValueError(
            f"t and ocean must have the same shape, got {t_arr.shape} and {ocean_arr.shape}"
        )
    if t_arr.size < 2:
        raise ValueError("need at least two samples to integrate")

    # Coefficient on the second-derivative term.
    m = (channel_length / g) * (basin_area / channel_area)

    def accel(eta: float, deta: float, forcing: float) -> float:
        return (forcing - eta - tau_ * deta) / m

    if max_step is None:
        # Keep well inside RK4's stability region for the damping eigenvalue
        # (tau/m) and resolve the natural period.
        limits = [np.min(np.diff(t_arr))]
        if tau_ > 0:
            limits.append(0.5 * m / tau_)
        omega_0 = np.sqrt(1.0 / m)
        limits.append(0.1 * 2 * np.pi / omega_0)
        max_step = float(min(limits))
    if max_step <= 0:
        raise ValueError(f"max_step must be positive, got {max_step}")

    eta, deta = (ocean_arr[0], 0.0) if initial is None else initial
    out = np.empty_like(ocean_arr)
    out[0] = eta

    for i in range(t_arr.size - 1):
        span = t_arr[i + 1] - t_arr[i]
        n_sub = max(1, int(np.ceil(span / max_step)))
        h = span / n_sub
        s0, s1 = ocean_arr[i], ocean_arr[i + 1]

        for k in range(n_sub):
            # Linear interpolation of the forcing across this sub-step.
            f0 = s0 + (s1 - s0) * (k / n_sub)
            f1 = s0 + (s1 - s0) * ((k + 1) / n_sub)
            fmid = 0.5 * (f0 + f1)

            k1e, k1v = deta, accel(eta, deta, f0)
            k2e, k2v = (
                deta + 0.5 * h * k1v,
                accel(eta + 0.5 * h * k1e, deta + 0.5 * h * k1v, fmid),
            )
            k3e, k3v = (
                deta + 0.5 * h * k2v,
                accel(eta + 0.5 * h * k2e, deta + 0.5 * h * k2v, fmid),
            )
            k4e, k4v = deta + h * k3v, accel(eta + h * k3e, deta + h * k3v, f1)

            eta = eta + (h / 6.0) * (k1e + 2.0 * k2e + 2.0 * k3e + k4e)
            deta = deta + (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)

        out[i + 1] = eta

    return out
