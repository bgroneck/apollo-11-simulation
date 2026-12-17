"""Mission event timeline: historical events (from sources) and simulated events (from runs).

Historical events come from mission/data/apollo11_events.json (GET strings
as printed in NASA SP-4029 or the ALSJ transcript); every one carries a
source id from apollo11_reference.json. Simulated events are produced by the
phases (Event objects with kind="simulated"). The two are kept separate in
the data file so the walkthrough can label them (historical fact vs. this
project's simulation).
"""

import json
from pathlib import Path

from mission.contract import PHASE_IDS, Event
from mission.timescales import parse_get

EVENTS_FILE = Path(__file__).resolve().parent / "data" / "apollo11_events.json"


def historical_events(path=EVENTS_FILE):
    """List of historical Event objects sorted by GET."""
    d = json.loads(Path(path).read_text())
    events = [Event(parse_get(e["get"]), e["name"], e["phase"], "historical",
                    e.get("description", ""), e["source"]) for e in d["events"]]
    for e in events:
        if e.phase not in PHASE_IDS:
            raise ValueError(f"historical event {e.name!r} has unknown phase {e.phase!r}")
    return sorted(events, key=lambda e: e.get_s)


def merge(*event_lists):
    """Merge event lists into one list sorted by GET (stable for ties)."""
    out = [e for lst in event_lists for e in lst]
    return sorted(out, key=lambda e: e.get_s)


def phase_spans(events):
    """(first GET, last GET) of the events of each phase, from a list of events."""
    spans = {}
    for e in events:
        lo, hi = spans.get(e.phase, (e.get_s, e.get_s))
        spans[e.phase] = (min(lo, e.get_s), max(hi, e.get_s))
    return spans


def match_simulated(historical, simulated):
    """Pair each simulated event with the historical event of the same name.

    Returns a list of dicts {"name", "historical_get_s", "simulated_get_s",
    "difference_s"} for names present in both lists (first occurrence).
    """
    hist = {}
    for e in historical:
        hist.setdefault(e.name, e)
    out = []
    for s in simulated:
        h = hist.get(s.name)
        if h is not None:
            out.append({"name": s.name, "historical_get_s": h.get_s, "simulated_get_s": s.get_s,
                        "difference_s": s.get_s - h.get_s})
    return out
