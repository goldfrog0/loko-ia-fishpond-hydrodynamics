"""The first-order tidal-filling model for a loko iʻa.

This is the model derived in ``docs/Fishpond_ODE.pdf``. The pond basin fills
and drains through the makaha channel, and because the channel is narrow the
basin cannot follow the ocean instantly -- it lags, and it never reaches the
full tidal range. That behaviour is a first-order relaxation:

.. math::

    \\tau \\frac{d\\zeta_b}{dt} + \\zeta_b(t) = \\zeta_s(t)

where :math:`\\zeta_b` is the basin (pond) surface elevation, :math:`\\zeta_s`
is the sea surface elevation forcing it, and :math:`\\tau` is the time
constant set by the channel geometry.

For a pure sinusoidal tide :math:`\\zeta_s(t) = \\hat{\\zeta_s}\\cos(\\omega t)`
the transient dies out and the solution converges to

.. math::

    \\zeta_b(t) = r\\hat{\\zeta_s}\\cos(\\omega t - \\theta),
    \\quad r = \\frac{1}{\\sqrt{1 + (\\omega\\tau)^2}},
    \\quad \\tan\\theta = \\omega\\tau

So the pond reproduces the tide with its amplitude cut by ``r`` and delayed by
``theta``. Both fall straight out of ``tau``, which is what makes this model
worth fitting: one parameter predicts both the damping and the lag.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

G = 9.81
"""Gravitational acceleration, m/s^2."""


def tau(
    *,
    chi: float,
    basin_area: float,
    channel_area: float,
    discharge_amplitude: float,
    g: float = G,
) -> float:
    """Time constant of the basin's response to the tide, in seconds.

    Implements the definition from the thesis (§3.2 Analytic Method):

    .. math:: \\tau \\equiv \\frac{8}{3\\pi}\\chi\\frac{A_b}{g A_c^2}\\hat{Q}

    Args:
        chi: Dimensionless friction/entrance-loss coefficient.
        basin_area: Pond surface area :math:`A_b`, m^2.
        channel_area: Makaha cross-sectional area :math:`A_c`, m^2.
        discharge_amplitude: Discharge amplitude :math:`\\hat{Q}`, m^3/s.
        g: Gravitational acceleration, m/s^2.

    Note:
        The legacy MATLAB used to write this coefficient as ``8/3*pi``, which
        evaluates left-to-right as :math:`(8/3)\\pi \\approx 8.378` rather than
        the :math:`8/(3\\pi) \\approx 0.849` the thesis defines -- a factor of
        :math:`\\pi^2` -- and ``myode.m`` compounded it with ``Ab/g*(Ac^2)``
        instead of ``Ab/(g*Ac^2)``. Both were corrected in the MATLAB so it now
        agrees with this function. See the README's "Porting notes".
    """
    if channel_area <= 0:
        raise ValueError(f"channel_area must be positive, got {channel_area}")
    if basin_area <= 0:
        raise ValueError(f"basin_area must be positive, got {basin_area}")
    return (
        (8.0 / (3.0 * np.pi))
        * chi
        * basin_area
        / (g * channel_area**2)
        * discharge_amplitude
    )


def amplitude_ratio(omega: ArrayLike, tau_: float) -> NDArray[np.float64]:
    """Ratio ``r`` of basin tidal amplitude to ocean tidal amplitude.

    ``r`` is 1 when the pond tracks the ocean perfectly and falls toward 0 as
    the channel restricts flow. Always in (0, 1].
    """
    return 1.0 / np.sqrt(1.0 + (np.asarray(omega, dtype=float) * tau_) ** 2)


def phase_lag(omega: ArrayLike, tau_: float) -> NDArray[np.float64]:
    """Phase lag ``theta`` of the basin behind the ocean, in radians.

    Ranges from 0 (instant response) to pi/2 (maximally throttled channel).
    """
    return np.arctan(np.asarray(omega, dtype=float) * tau_)


def lag_seconds(omega: ArrayLike, tau_: float) -> NDArray[np.float64]:
    """Phase lag expressed as a time delay in seconds.

    This is the form to compare against the hand-tuned offsets in the legacy
    MATLAB (``shift = 99``, ``shft = 111`` samples on a 5-minute grid).
    """
    omega_arr = np.asarray(omega, dtype=float)
    return phase_lag(omega_arr, tau_) / omega_arr


def steady_state(
    t: ArrayLike,
    *,
    ocean_amplitude: float,
    omega: float,
    tau_: float,
) -> NDArray[np.float64]:
    """Analytic steady-state basin elevation for a sinusoidal tide.

    The :math:`t \\to \\infty` limit, so the initial condition has washed out.
    Use :func:`simulate` when the transient matters or the forcing is measured
    data rather than a clean sinusoid.
    """
    t_arr = np.asarray(t, dtype=float)
    r = amplitude_ratio(omega, tau_)
    theta = phase_lag(omega, tau_)
    return r * ocean_amplitude * np.cos(omega * t_arr - theta)


def simulate(
    t: ArrayLike,
    ocean: ArrayLike,
    *,
    tau_: float,
    initial: float | None = None,
) -> NDArray[np.float64]:
    """Integrate the ODE against an arbitrary measured tide.

    Solves ``tau * d(zeta_b)/dt + zeta_b = zeta_s`` where ``zeta_s`` is
    sampled at ``t``. This is the function to use with real NOAA or
    smartcoastlines series, which are neither sinusoidal nor evenly spaced.

    Uses the exponential integrator for a piecewise-linear forcing, which is
    exact for linear segments rather than merely convergent. That matters here
    because tide records are coarse (5-6 minute samples) relative to ``tau``,
    and a naive explicit step visibly damps the result.

    Args:
        t: Sample times in seconds, strictly increasing.
        ocean: Sea surface elevation at each time in ``t``.
        tau_: Time constant in seconds.
        initial: Starting basin elevation. Defaults to ``ocean[0]``, which
            starts the pond in equilibrium and avoids an artificial transient.

    Returns:
        Basin elevation at each time in ``t``, same units as ``ocean``.
    """
    t_arr = np.asarray(t, dtype=float)
    ocean_arr = np.asarray(ocean, dtype=float)
    if t_arr.shape != ocean_arr.shape:
        raise ValueError(
            f"t and ocean must have the same shape, got {t_arr.shape} and {ocean_arr.shape}"
        )
    if t_arr.ndim != 1:
        raise ValueError(f"t must be one-dimensional, got {t_arr.ndim} dimensions")
    if t_arr.size < 2:
        raise ValueError("need at least two samples to integrate")
    dt = np.diff(t_arr)
    if np.any(dt <= 0):
        raise ValueError("t must be strictly increasing")
    if tau_ <= 0:
        raise ValueError(f"tau_ must be positive, got {tau_}")

    out = np.empty_like(ocean_arr)
    out[0] = ocean_arr[0] if initial is None else initial

    # Over each step the forcing is taken as linear: s(x) = s0 + slope*x.
    # Then z(dt) = z0*e^-a + s0*(1 - e^-a) + slope*tau*(a - 1 + e^-a),
    # with a = dt/tau. Exact for a linear segment.
    decay = np.exp(-dt / tau_)
    slope = np.diff(ocean_arr) / dt
    for i in range(dt.size):
        a = dt[i] / tau_
        out[i + 1] = (
            out[i] * decay[i]
            + ocean_arr[i] * (1.0 - decay[i])
            + slope[i] * tau_ * (a - 1.0 + decay[i])
        )
    return out


@dataclass(frozen=True)
class Makaha:
    """Geometry of a fishpond and its makaha channel.

    Bundles the parameters that ``tau`` depends on so a site can be described
    once and reused. Defaults are the Mokauea values used in the 2019-2021
    work, collected from the legacy MATLAB.
    """

    basin_area: float = 50 * 112.471
    """Pond surface area A_b in m^2, from the CFD presentation cited in the MATLAB."""

    channel_length: float = 37.5
    """Makaha channel length l in m."""

    channel_width: float = 1.65
    """Makaha channel width in m."""

    channel_depth: float = 0.165
    """Water depth in the makaha, m.

    Mean of the Sontek ``WaterLevel`` record over June-July 2019. This is a
    tidal channel, so the depth swings a lot (p10 0.062 m, p90 0.362 m) and
    :attr:`tau` is very sensitive to it -- see :attr:`channel_area`.
    """

    manning_n: float = 0.012
    """Manning roughness, from ``openChannel.m``. Used to derive ``chi``."""

    discharge_amplitude: float = 0.073
    """Discharge amplitude Q-hat in m^3/s (``Qhat`` in myode.m).

    Corroborated three ways: the legacy value, ``A_b*omega*`` the fitted M2
    pond amplitude (0.0730), and the mean |Q| measured by the Sontek (0.0735).
    """

    @property
    def channel_area(self) -> float:
        """Cross-sectional area A_c of the channel, m^2.

        Width times *depth*. The legacy MATLAB used ``channel_width *
        channel_len``, which is the channel's plan area (61.9 m^2) rather than
        its cross-section (~0.27 m^2) -- a factor of 228, and since ``tau``
        goes as :math:`1/A_c^2`, a factor of ~52,000 in ``tau``. That was the
        bulk of the discrepancy between the formula and the observed record.
        """
        return self.channel_width * self.channel_depth

    @property
    def wetted_perimeter(self) -> float:
        """Wetted perimeter of a rectangular channel, m."""
        return self.channel_width + 2 * self.channel_depth

    @property
    def hydraulic_radius(self) -> float:
        """Hydraulic radius R = A_c / P, m."""
        return self.channel_area / self.wetted_perimeter

    @property
    def friction_coefficient(self) -> float:
        """Dimensionless c_f, from Manning's n via c_f = g n^2 / R^(1/3)."""
        return G * self.manning_n**2 / self.hydraulic_radius ** (1 / 3)

    @property
    def chi(self) -> float:
        """Loss coefficient, Battjes & Labeur Eq. (6.9).

        .. math:: \\chi = \\tfrac{1}{2} + c_f \\frac{l}{R}

        The 1/2 is the expansion loss at the outflow transition; the second
        term is boundary resistance along the channel. Note the legacy MATLAB
        wrote ``0.5 + 0.75*(l/R)``, i.e. a friction coefficient of 0.75 where
        a channel value is nearer 0.003.
        """
        return (
            0.5
            + self.friction_coefficient * self.channel_length / self.hydraulic_radius
        )

    @property
    def tau(self) -> float:
        """Time constant of this geometry, in seconds."""
        return tau(
            chi=self.chi,
            basin_area=self.basin_area,
            channel_area=self.channel_area,
            discharge_amplitude=self.discharge_amplitude,
        )
