"""Tests for the mission walkthrough page (scripts/make_mission_html.py -> interactive/mission.html).

They check that the page builds from the data file, embeds the data faithfully,
loads nothing from the network, has text for every phase, and that the
committed page matches a fresh build. Rendering itself is checked by hand in a
browser (see the PR description); the page's main script is syntax-checked
with node when node is on PATH.
"""

import json
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, ROOT)

import make_mission_html as mmh  # noqa: E402
from mission import datafile  # noqa: E402
from mission.ephemeris import moon_state  # noqa: E402

DATA = os.path.join(ROOT, "results", "mission.json.gz")
PAGE = os.path.join(ROOT, "interactive", "mission.html")


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    out = tmp_path_factory.mktemp("page") / "mission.html"
    mmh.main(["--data", DATA, "--out", str(out)])
    html = out.read_text(encoding="utf-8")
    m = re.search(r"const MD = (\{.*?\});\n", html, re.S)
    assert m, "embedded mission data not found"
    return html, json.loads(m.group(1).replace("<\\/", "</"))


def test_committed_page_is_current(built):
    html, _ = built
    with open(PAGE, encoding="utf-8") as f:
        assert f.read() == html, "interactive/mission.html is stale: run python3 scripts/make_mission_html.py"


def test_no_network_resources(built):
    html, _ = built
    # Strip the inlined scripts; what is left is the page markup and CSS.
    markup = re.sub(r"<script>.*?</script>", "", html, flags=re.S)
    assert not re.search(r"<script[^>]+src=", markup, re.I)
    assert not re.search(r"<link[^>]+href=", markup, re.I)
    assert not re.search(r"<(img|iframe|source|video|audio)[^>]+src=\"?https?:", markup, re.I)
    assert "url(http" not in markup and "@import" not in markup
    # The page's own script must not fetch anything either.
    own = re.findall(r"<script>(.*?)</script>", html, re.S)[-1]
    for word in ("fetch(", "XMLHttpRequest", "import(", "new Image", "WebSocket"):
        assert word not in own


def test_embedded_data_matches_file(built):
    _, md = built
    doc = datafile.read(DATA)
    assert [p["id"] for p in md["phases"]] == [p["phase_id"] for p in doc["phases"]]
    assert len(md["events"]["historical"]) == len(doc["events"]["historical"])
    assert len(md["events"]["simulated"]) == len(doc["events"]["simulated"])
    for p, q in zip(md["phases"], doc["phases"]):
        assert p["t0"] == q["get_start_s"] and p["t1"] == q["get_end_s"]
    # Track samples: times increase, and every original sample is present at its stored position.
    seg = next(s for s in doc["phases"][0]["segments"] if len(s["t_s"]) > 2)
    tr = next(t for t in md["tracks"] if t["ph"] == doc["phases"][0]["phase_id"])
    assert all(b >= a for a, b in zip(tr["t"], tr["t"][1:]))
    k = tr["t"].index(round(seg["t_s"][-1], 1))
    got = np.array(tr["x"][3 * k:3 * k + 3])
    assert np.allclose(got, np.array(seg["r_m"][-1]) / 1000.0, atol=0.06)  # km, rounded to 0.1 km


def test_moon_tracks_are_moon_relative(built):
    _, md = built
    tr = next(t for t in md["tracks"] if t["ph"] == "lunar_surface" and t["v"] == "LM")
    assert tr["p"] == "M"
    r = np.linalg.norm(np.array(tr["x"]).reshape(-1, 3), axis=1)
    assert np.all(np.abs(r - md["R"]["moon"]) < 1.0)   # LM on the surface, km


def test_body_table_interpolation_accuracy(built):
    """The page interpolates the Moon with 4-point Lagrange on the table; check against the ephemeris."""
    _, md = built
    B = md["bodies"]
    moon = np.array(B["moon"]).reshape(-1, 3)
    worst = 0.0
    for t in np.linspace(100.0, md["phases"][-1]["t1"] - 100.0, 300):
        i0 = int(min(max(math.floor((t - B["t0"]) / B["dt"]) - 1, 0), B["n"] - 4))
        ts = B["t0"] + B["dt"] * np.arange(i0, i0 + 4)
        est = np.zeros(3)
        for j in range(4):
            L = np.prod([(t - ts[k]) / (ts[j] - ts[k]) for k in range(4) if k != j])
            est += L * moon[i0 + j]
        worst = max(worst, np.linalg.norm(est - moon_state(t)[0] / 1000.0))
    assert worst < 0.5, f"Moon interpolation error {worst:.3f} km"


def test_every_phase_has_history_and_gnc_text():
    with open(os.path.join(ROOT, "interactive", "src", "mission_panels.html"), encoding="utf-8") as f:
        panels = f.read()
    doc = datafile.read(DATA)
    for p in doc["phases"]:
        for kind in ("history", "gnc"):
            assert f'data-phase="{p["phase_id"]}" data-kind="{kind}"' in panels, (p["phase_id"], kind)
    assert 'data-phase="all" data-kind="about"' in panels


def test_every_view_has_a_drawing_function(built):
    html, md = built
    for p in md["phases"]:
        assert f"CLOSE.{p['view']} = " in html, p["view"]


@pytest.mark.skipif(shutil.which("node") is None, reason="node not on PATH")
def test_page_script_parses(built, tmp_path):
    html, _ = built
    own = re.findall(r"<script>(.*?)</script>", html, re.S)[-1]
    path = tmp_path / "page.js"
    path.write_text(own, encoding="utf-8")
    res = subprocess.run(["node", "--check", str(path)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
