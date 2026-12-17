"""Chain mission phases, check every hand-off, and collect the results.

run_mission(phases, initial_state, ctx) runs each phase on the previous
phase's end state, validates each result against the contract
(contract.validate_result), records the continuity errors at each boundary,
and counts solver failures. It never alters a phase's output.
"""

from dataclasses import dataclass, field

from mission.contract import (PHASE_IDS, continuity_errors, continuity_ok, solver_failures,
                              validate_result)
from mission.timeline import historical_events


@dataclass
class MissionRun:
    """results: list of PhaseResult in order. handoffs: list of dicts.
    problems: contract violations (phase_id, message). solver_failures: dict phase_id -> count."""

    results: list = field(default_factory=list)
    handoffs: list = field(default_factory=list)
    problems: list = field(default_factory=list)
    solver_failures: dict = field(default_factory=dict)
    historical_events: list = field(default_factory=list)

    @property
    def ok(self):
        return not self.problems and all(h["ok"] for h in self.handoffs)


def run_mission(phases, initial_state, ctx, stop_on_problem=True):
    """Run phases in order from initial_state.

    phases: list of objects with phase_id and run(start, ctx); their order
    must follow contract.PHASE_IDS (a contiguous or non-contiguous subset).
    stop_on_problem: stop after the first phase whose result violates the
    contract (the problem is still recorded).
    """
    order = [PHASE_IDS.index(p.phase_id) for p in phases]
    if order != sorted(order):
        raise ValueError("phases are not in mission order")
    run = MissionRun(historical_events=historical_events())
    state = initial_state
    for phase in phases:
        result = phase.run(state, ctx)
        problems = validate_result(result, state)
        run.problems += [(phase.phase_id, p) for p in problems]
        run.solver_failures[phase.phase_id] = solver_failures(result)
        if run.results:
            prev = run.results[-1]
            err = continuity_errors(prev.end, result.start)
            run.handoffs.append({"from": prev.phase_id, "to": result.phase_id,
                                 "continuity": err, "ok": continuity_ok(err)})
        run.results.append(result)
        if problems and stop_on_problem:
            break
        state = result.end
    return run
