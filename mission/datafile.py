"""Versioned mission data file: the interface between simulation and presentation.

The simulation writes one JSON document (optionally gzip-compressed when the
file name ends in .gz); the walkthrough generator reads it. The format is
specified in docs/MISSION_DATA_FORMAT.md; SCHEMA_VERSION changes whenever a
field is renamed or removed (adding optional fields keeps the major
version).

Top-level keys:
    schema       {"name": "apollo-mission-data", "version": SCHEMA_VERSION}
    meta         generator, git commit, created (UTC ISO), epoch, frames, units
    phases       list, in mission order, of
                 {phase_id, owner, title, get_start_s, get_end_s, start, end
                  (HandoffState dicts), burns, metrics, solver_log, notes,
                  segments: [{vehicle, t_s, r_m, v_mps, mass_kg, guidance, local}]}
    events       {"historical": [...], "simulated": [...]} (Event dicts)
    handoffs     list of {from, to, continuity (continuity_errors output), ok}
    bodies       {"t_s": [...], "moon_r_m": [[...]], "sun_r_m": [[...]]} ECI
                 samples covering the mission, for drawing the Moon's orbit
    reference    the raw historical reference dict (apollo11_reference.json)

Arrays are written as nested lists of floats rounded to `decimals` significant
places only where stated (positions to 0.1 m, velocities to 1 mm/s, masses
to 1 g, times to 1 ms); everything else is full precision.
"""

import gzip
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from mission.contract import PHASES
from mission.ephemeris import moon_state, sun_state

SCHEMA_NAME = "apollo-mission-data"
SCHEMA_VERSION = "1.1"

_ROUND = {"t_s": 3, "r_m": 1, "v_mps": 3, "mass_kg": 3}


def _git_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True, cwd=Path(__file__).resolve().parent).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _arr(a, decimals=None):
    a = np.asarray(a, dtype=float)
    if decimals is not None:
        a = np.round(a, decimals)
    return a.tolist()


def _clean(obj):
    """Make numpy scalars and arrays JSON-serialisable; NaN/inf become None."""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _clean(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return f if np.isfinite(f) else None
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def segment_dict(seg):
    return {"vehicle": seg.vehicle, "t_s": _arr(seg.t_s, _ROUND["t_s"]),
            "r_m": _arr(seg.r_m, _ROUND["r_m"]), "v_mps": _arr(seg.v_mps, _ROUND["v_mps"]),
            "mass_kg": _arr(seg.mass_kg, _ROUND["mass_kg"]),
            "guidance": {k: {"unit": g["unit"], "values": _arr(g["values"])} for k, g in seg.guidance.items()},
            "local": {k: {kk: _arr(vv, 3) for kk, vv in d.items()} for k, d in seg.local.items()}}


def body_samples(get_start, get_end, spacing_s=1800.0):
    """Moon and Sun ECI positions sampled over [get_start, get_end]."""
    t = np.arange(get_start, get_end + spacing_s, spacing_s)
    return {"t_s": _arr(t, 3), "moon_r_m": _arr([moon_state(x)[0] for x in t], 0),
            "sun_r_m": _arr([sun_state(x)[0] for x in t], -3)}


def build(run, reference_raw, generator="mission"):
    """Assemble the data-file dict from a runner.MissionRun and the raw reference dict."""
    owners = {p[0]: (p[1], p[2]) for p in PHASES}
    phases = []
    for res in run.results:
        owner, title = owners[res.phase_id]
        phases.append({
            "phase_id": res.phase_id, "owner": owner, "title": title,
            "get_start_s": res.start.get_s, "get_end_s": res.end.get_s,
            "start": res.start.to_dict(), "end": res.end.to_dict(),
            "burns": [b.to_dict() for b in res.burns], "metrics": res.metrics,
            "solver_log": res.solver_log, "notes": res.notes,
            "segments": [segment_dict(s) for s in res.segments]})
    t0 = run.results[0].start.get_s if run.results else 0.0
    t1 = run.results[-1].end.get_s if run.results else 0.0
    doc = {
        "schema": {"name": SCHEMA_NAME, "version": SCHEMA_VERSION},
        "meta": {"generator": generator, "git_commit": _git_commit(),
                 "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                 "epoch": "GET 0 = 1969-07-16T13:32:00Z (range zero)",
                 "frames": "ECI: GCRS/J2000 axes, Earth-centred (docs/CONVENTIONS.md)",
                 "units": "SI: m, m/s, kg, s; angles in deg only where the key ends in _deg"},
        "phases": phases,
        "events": {"historical": [e.to_dict() for e in run.historical_events],
                   "simulated": [e.to_dict() for r in run.results for e in r.events]},
        "handoffs": run.handoffs,
        "bodies": body_samples(t0, t1) if run.results else {},
        "reference": reference_raw,
    }
    return _clean(doc)


def write(doc, path):
    """Write the data-file dict as JSON (gzip if path ends with .gz). Returns the path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(doc, separators=(",", ":"), allow_nan=False)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as f:
            f.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def read(path):
    """Read a mission data file and check its schema name and major version."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as f:
            doc = json.load(f)
    else:
        doc = json.loads(path.read_text(encoding="utf-8"))
    check_schema(doc)
    return doc


def check_schema(doc):
    """Raise ValueError if the document is not a compatible mission data file."""
    schema = doc.get("schema", {})
    if schema.get("name") != SCHEMA_NAME:
        raise ValueError("not a mission data file")
    if str(schema.get("version", "")).split(".")[0] != SCHEMA_VERSION.split(".")[0]:
        raise ValueError(f"incompatible schema version {schema.get('version')}")
    for key in ("meta", "phases", "events", "handoffs"):
        if key not in doc:
            raise ValueError(f"missing key {key!r}")
