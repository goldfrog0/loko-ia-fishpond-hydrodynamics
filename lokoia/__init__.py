"""Loko iʻa fishpond hydrodynamics.

Models tidal exchange through the makaha (sluice gate) of a Hawaiian fishpond.

:mod:`lokoia.model` holds the primary first-order model derived in
``docs/Fishpond_ODE.pdf``. :mod:`lokoia.helmholtz` holds the second-order
resonator formulation kept for comparison.
"""

from .model import Makaha, amplitude_ratio, phase_lag, simulate, steady_state, tau

__all__ = [
    "Makaha",
    "amplitude_ratio",
    "phase_lag",
    "simulate",
    "steady_state",
    "tau",
]

__version__ = "0.1.0"
