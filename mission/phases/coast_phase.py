"""Generic unpowered phase: coast every vehicle to a fixed GET.

Used by the framework tests and usable as a building block (for example a
quiet stretch of lunar orbit). Options: get_end_s (s), step_s (RK4 step, s,
default 10), record_every (default 6).
"""

from mission.contract import Event, PhaseResult
from mission.phasekit import coast_handoff


class CoastPhase:
    """Coast all vehicles of the start state to get_end_s with the default n-body models."""

    def __init__(self, phase_id, get_end_s, step_s=10.0, record_every=6):
        self.phase_id = phase_id
        self.get_end_s = float(get_end_s)
        self.step_s = float(step_s)
        self.record_every = int(record_every)

    def run(self, start, ctx):
        end, segments = coast_handoff(start, self.get_end_s, self.step_s, record_every=self.record_every)
        ev = Event(self.get_end_s, f"{self.phase_id} end", self.phase_id, "simulated",
                   "End of coast", "this project's simulation", start.primary)
        return PhaseResult(self.phase_id, start, end, segments, [], [ev],
                           {"duration_s": self.get_end_s - start.get_s,
                            "rk4_step_s": self.step_s}, [], "generic coast")
