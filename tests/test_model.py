"""Tests for the first-order tidal-filling model.

The load-bearing test here is :func:`test_simulate_converges_to_steady_state`:
it drives the numeric integrator with a sinusoid and checks it reproduces the
closed-form solution from ``docs/Fishpond_ODE.pdf``. Two independent routes to
the same answer -- if the derivation and the integrator disagree, one is wrong.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from lokoia import model


class TestTau:
    def test_matches_thesis_formula(self):
        # tau = (8/3pi) * chi * Ab / (g Ac^2) * Qhat, computed independently.
        chi, ab, ac, qhat, g = 0.5, 5623.55, 61.875, 0.073, 9.81
        expected = (8 / (3 * math.pi)) * chi * ab / (g * ac**2) * qhat
        assert model.tau(
            chi=chi, basin_area=ab, channel_area=ac, discharge_amplitude=qhat
        ) == pytest.approx(expected)

    def test_is_not_the_legacy_matlab_value(self):
        """Guards against reintroducing the operator-precedence bug.

        myode.m used to write ``(8/3*pi)*(1/2)*((Ab/g*(Ac^2)))*Qhat``, which
        MATLAB parses as (8/3)*pi and (Ab/g)*Ac^2. That has been corrected, but
        the shape of the mistake is easy to repeat when transliterating MATLAB,
        so this pins the difference.
        """
        chi, ab, ac, qhat, g = 0.5, 5623.55, 61.875, 0.073, 9.81
        correct = model.tau(
            chi=chi, basin_area=ab, channel_area=ac, discharge_amplitude=qhat
        )
        legacy = (8 / 3 * math.pi) * chi * (ab / g * ac**2) * qhat
        # The two differ by pi^2 * Ac^4 -- eight orders of magnitude.
        assert legacy / correct == pytest.approx(math.pi**2 * ac**4, rel=1e-9)

    def test_wider_channel_responds_faster(self):
        """A bigger channel means a smaller time constant."""
        narrow = model.tau(
            chi=0.5, basin_area=5000, channel_area=30, discharge_amplitude=0.073
        )
        wide = model.tau(
            chi=0.5, basin_area=5000, channel_area=90, discharge_amplitude=0.073
        )
        assert wide < narrow

    @pytest.mark.parametrize("bad", [0.0, -1.0])
    def test_rejects_nonpositive_areas(self, bad):
        with pytest.raises(ValueError):
            model.tau(
                chi=0.5, basin_area=bad, channel_area=60, discharge_amplitude=0.073
            )
        with pytest.raises(ValueError):
            model.tau(
                chi=0.5, basin_area=5000, channel_area=bad, discharge_amplitude=0.073
            )


class TestAmplitudeAndPhase:
    def test_amplitude_ratio_bounded(self):
        r = model.amplitude_ratio(np.linspace(1e-6, 1e-2, 200), 3000.0)
        assert np.all(r > 0) and np.all(r <= 1.0)

    def test_no_lag_when_tau_is_zero(self):
        """An unrestricted channel means the pond tracks the ocean exactly."""
        assert model.amplitude_ratio(1e-4, 0.0) == pytest.approx(1.0)
        assert model.phase_lag(1e-4, 0.0) == pytest.approx(0.0)

    def test_lag_approaches_quarter_cycle(self):
        """A heavily throttled channel lags by at most pi/2."""
        theta = model.phase_lag(1e-4, 1e9)
        assert theta < math.pi / 2
        assert theta == pytest.approx(math.pi / 2, abs=1e-4)

    def test_amplitude_falls_as_channel_throttles(self):
        omega = 2 * math.pi / (12.42 * 3600)  # M2 tide
        r = [model.amplitude_ratio(omega, t) for t in (0.0, 1e3, 1e4, 1e5)]
        assert r == sorted(r, reverse=True)

    def test_r_and_theta_satisfy_the_identity(self):
        """r = cos(theta) follows from r = 1/sqrt(1+(wt)^2), tan(theta) = wt."""
        omega, tau_ = 1.4e-4, 5000.0
        r = model.amplitude_ratio(omega, tau_)
        theta = model.phase_lag(omega, tau_)
        assert r == pytest.approx(math.cos(theta))

    def test_lag_seconds_is_a_sane_fraction_of_the_period(self):
        period = 12.42 * 3600
        omega = 2 * math.pi / period
        lag = model.lag_seconds(omega, 5000.0)
        assert 0 < lag < period / 4


class TestSimulate:
    def test_converges_to_steady_state(self):
        """Numeric integration must reproduce the analytic solution.

        This is the check that the ported model is faithful to the paper.
        """
        period = 12.42 * 3600
        omega = 2 * math.pi / period
        tau_ = 4000.0
        amp = 0.5

        # Ten periods at 5-minute sampling, matching the real data cadence.
        t = np.arange(0.0, 10 * period, 300.0)
        ocean = amp * np.cos(omega * t)
        got = model.simulate(t, ocean, tau_=tau_)
        want = model.steady_state(t, ocean_amplitude=amp, omega=omega, tau_=tau_)

        # Compare only the last two periods, after the transient has decayed.
        tail = t > 8 * period
        assert np.allclose(got[tail], want[tail], atol=1e-4)

    def test_recovers_amplitude_and_lag(self):
        """Measured amplitude ratio and lag should match the predicted r, theta."""
        period = 12.42 * 3600
        omega = 2 * math.pi / period
        tau_ = 6000.0
        amp = 1.0

        t = np.arange(0.0, 20 * period, 60.0)
        ocean = amp * np.cos(omega * t)
        basin = model.simulate(t, ocean, tau_=tau_)

        tail = t > 15 * period
        measured_r = basin[tail].max() / amp
        assert measured_r == pytest.approx(model.amplitude_ratio(omega, tau_), rel=1e-3)

        # Locate the peak of each series in the tail and difference them.
        # The two peaks can land in adjacent cycles, so wrap into one period:
        # a raw difference of -39720 s and a lag of +4992 s are the same thing.
        t_tail, o_tail, b_tail = t[tail], ocean[tail], basin[tail]
        measured_lag = (t_tail[np.argmax(b_tail)] - t_tail[np.argmax(o_tail)]) % period
        assert measured_lag == pytest.approx(model.lag_seconds(omega, tau_), rel=0.02)

    def test_constant_forcing_relaxes_to_that_level(self):
        t = np.arange(0.0, 50_000.0, 100.0)
        ocean = np.full_like(t, 3.0)
        got = model.simulate(t, ocean, tau_=1000.0, initial=0.0)
        assert got[0] == 0.0
        assert got[-1] == pytest.approx(3.0, abs=1e-6)

    def test_exact_for_linear_forcing(self):
        """The integrator is exact on ramps, so a coarse grid must still match.

        A linearly rising tide has closed-form response
        z(t) = s(t) - tau*slope*(1 - e^(-t/tau)) when starting at equilibrium.
        """
        tau_, slope = 900.0, 0.002
        t = np.arange(0.0, 20_000.0, 500.0)  # deliberately coarse
        ocean = slope * t
        got = model.simulate(t, ocean, tau_=tau_, initial=0.0)
        want = ocean - tau_ * slope * (1.0 - np.exp(-t / tau_))
        assert np.allclose(got, want, atol=1e-9)

    def test_handles_uneven_sampling(self):
        """Real tide records have gaps; the integrator must not assume a grid."""
        rng = np.random.default_rng(0)
        t = np.cumsum(rng.uniform(60.0, 900.0, 500))
        omega = 2 * math.pi / (12.42 * 3600)
        ocean = np.cos(omega * t)
        got = model.simulate(t, ocean, tau_=3000.0)
        assert np.all(np.isfinite(got))
        assert np.abs(got).max() <= 1.0 + 1e-9

    def test_rejects_bad_input(self):
        t = np.array([0.0, 1.0, 2.0])
        with pytest.raises(ValueError, match="same shape"):
            model.simulate(t, np.array([1.0, 2.0]), tau_=10.0)
        with pytest.raises(ValueError, match="strictly increasing"):
            model.simulate(np.array([0.0, 2.0, 1.0]), t, tau_=10.0)
        with pytest.raises(ValueError, match="at least two"):
            model.simulate(np.array([0.0]), np.array([1.0]), tau_=10.0)
        with pytest.raises(ValueError, match="tau_ must be positive"):
            model.simulate(t, t, tau_=0.0)


class TestMakaha:
    def test_channel_area_is_the_cross_section_not_the_plan_area(self):
        """The legacy MATLAB used width*length; Eq. 6.19 needs width*depth.

        Getting this wrong inflates A_c by ~228x and, since tau goes as
        1/A_c^2, deflates tau by ~52,000x. It was the bulk of the gap between
        the geometric formula and the observed record.
        """
        m = model.Makaha()
        assert m.channel_area == pytest.approx(1.65 * 0.165)
        assert m.channel_area != pytest.approx(1.65 * 37.5)
        assert m.basin_area == pytest.approx(50 * 112.471)

    def test_tau_reaches_the_observed_order_of_magnitude(self):
        """With the corrected cross-section, Eq. 6.19 reaches the fitted tau.

        The record gives tau ~ 10,046 s. Depth in the makaha swings from about
        0.06 m to 0.36 m over the tide and tau ~ 1/depth^2, so the formula
        spans a wide band. At the shallow end with the legacy Q-hat it reaches
        ~9,800 s -- within 3% -- against the plan-area version's 0.005 s.

        It does not strictly bracket the observation at Q-hat = 0.073; using
        the Sontek-measured Q-hat (0.25 m^3/s) it comfortably does. The claim
        under test is the order of magnitude, not a precise match.
        """
        observed = 10_046.0
        shallow = model.Makaha(channel_depth=0.062).tau
        assert 0.5 < shallow / observed < 2.0, f"tau={shallow} vs observed {observed}"

        # The plan-area substitution the legacy code used, for contrast.
        plan_area = model.Makaha(channel_depth=37.5).tau
        assert plan_area / observed < 1e-4

    def test_chi_follows_battjes_eq_6_9(self):
        """chi = 1/2 + cf*l/R, and must exceed the 1/2 expansion-loss floor."""
        m = model.Makaha()
        assert m.chi > 0.5
        assert m.chi == pytest.approx(
            0.5 + m.friction_coefficient * m.channel_length / m.hydraulic_radius
        )

    def test_hydraulic_radius_is_area_over_perimeter(self):
        m = model.Makaha()
        assert m.wetted_perimeter == pytest.approx(1.65 + 2 * 0.165)
        assert m.hydraulic_radius == pytest.approx(m.channel_area / m.wetted_perimeter)

    def test_tau_falls_as_the_channel_deepens(self):
        """tau ~ 1/Ac^2, so a deeper channel responds faster.

        This is the sign of the spring-neap trend measured in
        notebooks/tau_calibration.ipynb (tau anti-correlated with tidal range).
        """
        taus = [model.Makaha(channel_depth=d).tau for d in (0.06, 0.12, 0.24, 0.36)]
        assert taus == sorted(taus, reverse=True)

    def test_tau_property_matches_the_function(self):
        m = model.Makaha()
        assert m.tau == pytest.approx(
            model.tau(
                chi=m.chi,
                basin_area=m.basin_area,
                channel_area=m.channel_area,
                discharge_amplitude=m.discharge_amplitude,
            )
        )

    def test_is_immutable(self):
        with pytest.raises(Exception):
            model.Makaha().chi = 0.9  # type: ignore[misc]
