"""Descent vehicle model: engine thrust limits, Isp, and usable propellant.

All thrust vectors are in N in the landing-site frame L (docs/CONVENTIONS.md).
Throttle is the thrust magnitude divided by max_thrust_N (dimensionless).
"""

from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

# Direction used when the commanded thrust vector is (near) zero: straight up.
_DEFAULT_DIRECTION = np.array([0.0, 0.0, 1.0])
_ZERO_COMMAND_N = 1e-9


@dataclass(frozen=True)
class Vehicle:
    """Point-mass lander with a single throttleable engine.

    Fields:
        max_thrust_N: maximum thrust magnitude (throttle 1.0), N.
        min_throttle: minimum throttle (fraction of max_thrust_N); the engine
            cannot be shut down during the descent.
        isp_s: specific impulse, s.
        dry_mass_kg: vehicle mass when usable descent propellant is exhausted, kg.
        forbidden_throttle_band: optional (low, high) throttle range that the
            operating procedures avoided. The simulator does not enforce it;
            metrics report the time spent inside it.
        thrust_scale: actual / commanded thrust magnitude (1.0 = no error).
            Hook for thrust-magnitude dispersions; mass flow follows the actual
            thrust at fixed Isp.
    """

    max_thrust_N: float
    min_throttle: float
    isp_s: float
    dry_mass_kg: float
    forbidden_throttle_band: Optional[Tuple[float, float]] = None
    thrust_scale: float = 1.0

    @property
    def min_thrust_N(self):
        return self.min_throttle * self.max_thrust_N

    def limit_thrust(self, commanded_N):
        """Clip the commanded thrust magnitude to [min_thrust_N, max_thrust_N].

        Direction is preserved. A (near) zero command has no direction, so the
        minimum thrust is applied along +z.
        Input/output: (3,) thrust vector in N, frame L.
        """
        commanded = np.asarray(commanded_N, dtype=float)
        mag = np.linalg.norm(commanded)
        if mag < _ZERO_COMMAND_N:
            return self.min_thrust_N * _DEFAULT_DIRECTION
        clipped = np.clip(mag, self.min_thrust_N, self.max_thrust_N)
        return commanded * (clipped / mag)

    def applied_thrust(self, commanded_N):
        """Thrust the engine actually produces for a command: limited, then scaled. N, frame L."""
        return self.thrust_scale * self.limit_thrust(commanded_N)

    def in_forbidden_band(self, throttle):
        """True where throttle lies strictly inside the forbidden band (array-friendly)."""
        throttle = np.asarray(throttle, dtype=float)
        if self.forbidden_throttle_band is None:
            return np.zeros_like(throttle, dtype=bool)
        low, high = self.forbidden_throttle_band
        return (throttle > low) & (throttle < high)
