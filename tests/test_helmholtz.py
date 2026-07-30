"""Tests for the second-order Helmholtz resonator model."""

from __future__ import annotations

import math

import numpy as np
import pytest

from lokoia import helmholtz, model


@pytest.fixture
def geom():
    m = model.Makaha()
    return {
        "basin_area": m.basin_area,
        "channel_area": m.channel_area,
        "channel_length": m.channel_length,
    }


class TestNaturalFrequency:
    def test_matches_eq_6_13(self, geom):
        """omega_0 = sqrt((g/l)(Ac/Ab)), Battjes & Labeur Eq. 6.13."""
        expected = math.sqrt(
            (9.81 / geom["channel_length"])
            * (geom["channel_area"] / geom["basin_area"])
        )
        assert helmholtz.natural_frequency(**geom) == pytest.approx(expected)

    def test_bigger_basin_oscillates_slower(self, geom):
        small = helmholtz.natural_frequency(**{**geom, "basin_area": 5_000})
        large = helmholtz.natural_frequency(**{**geom, "basin_area": 50_000})
        assert large < small


class TestSimulate:
    def test_undamped_conserves_amplitude(self, geom):
        """With tau=0 there is no dissipation, so a free oscillation persists.

        This is the check that the integrator is not silently bleeding energy;
        an unstable or over-damped scheme fails it immediately.
        """
        t = np.arange(0.0, 20_000.0, 300.0)
        y = helmholtz.simulate(
            t, np.zeros_like(t), tau_=0.0, initial=(1.0, 0.0), **geom
        )
        assert np.all(np.isfinite(y))
        assert np.abs(y).max() == pytest.approx(1.0, rel=1e-3)

    def test_damped_decays(self, geom):
        t = np.arange(0.0, 20_000.0, 300.0)
        y = helmholtz.simulate(
            t, np.zeros_like(t), tau_=1e4, initial=(1.0, 0.0), **geom
        )
        assert np.all(np.isfinite(y))
        assert abs(y[-1]) < abs(y[0])

    def test_stiff_case_does_not_diverge(self, geom):
        """Regression: this configuration used to produce NaN.

        With Mokauea geometry the damping eigenvalue tau/m gives h*lambda ~ 38
        on 5-minute sampling, far outside RK4's stability region (~2.8). One
        RK4 step per sample diverges; the integrator must sub-step.
        """
        t = np.arange(0.0, 28 * 86400.0, 300.0)
        omega = 2 * math.pi / (12.4206 * 3600)
        ocean = 170.0 * np.cos(omega * t)
        y = helmholtz.simulate(t, ocean, tau_=10_083.0, **geom)
        assert np.all(np.isfinite(y)), "integrator diverged"
        assert np.abs(y).max() < 10 * np.abs(ocean).max()

    def test_constant_forcing_settles_there(self, geom):
        t = np.arange(0.0, 200_000.0, 300.0)
        y = helmholtz.simulate(
            t, np.full_like(t, 5.0), tau_=1e4, initial=(0.0, 0.0), **geom
        )
        assert y[-1] == pytest.approx(5.0, abs=1e-2)

    def test_rejects_bad_input(self, geom):
        t = np.array([0.0, 1.0, 2.0])
        with pytest.raises(ValueError, match="same shape"):
            helmholtz.simulate(t, np.array([1.0, 2.0]), tau_=10.0, **geom)
        with pytest.raises(ValueError, match="at least two"):
            helmholtz.simulate(np.array([0.0]), np.array([1.0]), tau_=10.0, **geom)
        with pytest.raises(ValueError, match="max_step must be positive"):
            helmholtz.simulate(t, t, tau_=10.0, max_step=0.0, **geom)


class TestGamma:
    def test_uses_the_thesis_coefficient(self):
        """8/(3pi), not the (8/3)*pi the legacy MATLAB used to compute."""
        g_ = helmholtz.gamma(
            chi=0.5,
            basin_area=5623.55,
            channel_area=0.272,
            omega=1.4e-4,
            ocean_amplitude=0.166,
        )
        expected = (
            (8 / (3 * math.pi))
            * 0.5
            * (5623.55 / 0.272) ** 2
            * (1.4e-4**2 * 0.166)
            / 9.81
        )
        assert g_ == pytest.approx(expected)

    def test_rejects_nonpositive_gamma_in_amplitude_ratio(self):
        with pytest.raises(ValueError, match="gamma_ must be positive"):
            helmholtz.amplitude_ratio(gamma_=0.0, omega=1.4e-4, omega_0=3.6e-3)
