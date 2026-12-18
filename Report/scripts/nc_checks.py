"""Read the submitted O0001 post and reproduce the time table in the report.

Run with Python 3.10+ from any directory. No machine connection or file changes.
This checks this post only. It assumes mm/min, G17, absolute XYZ, incremental IJ,
zero wear offset and P in ms. G83 counts R-to-Z once (no peck re-entry time).
It does not model stock removal, acceleration, cutter compensation or collisions.
"""
from math import atan2, dist, hypot, isclose, pi, tau
from pathlib import Path
import re

CAM = Path(__file__).resolve().parents[2] / "CAM"
BASE = CAM / "Front&Rear water pump cap"
EXPECTED = {3, 64, 89, 120, 138, 150, 162, 174, 183, 192, 213, 233, 257, 282}


def audit():
    program = BASE.with_suffix(".txt").read_text(encoding="utf-8-sig")
    sheet = BASE.with_suffix(".set").read_text(encoding="utf-8-sig")
    diam = {int(t): float(d) for t, d in re.findall(
        r"^\(\s+(\d{3})\s+[A-Z ]+\s+([\d.]+)\s", sheet, re.M)}
    assert len(diam) == 9 and program.splitlines()[0].strip() == "O0001"
    xyz = [None] * 3
    rows, stops, offsets, hits = [], [], [], []
    mode = tool = rpm = feed = cycle = None
    absolute, block = False, 0
    for line in program.splitlines()[1:]:
        if not line.strip():
            continue
        block += 1
        number, raw = line.split(maxsplit=1)
        assert number == f"N{block}", number
        if block in EXPECTED:
            assert raw.startswith("(")
            rows.append(dict(start=block, name=raw.strip("() "), time=0., dwell=0.))
        if raw.startswith("("):
            continue
        words = re.findall(r"([A-Z])(-?(?:\d+(?:\.\d*)?|\.\d+))", raw)
        assert "".join(k + v for k, v in words) == "".join(raw.split()), raw
        w = {k: float(v) for k, v in words}
        g = {int(v) for k, v in words if k == "G"}
        assert g <= {0, 1, 2, 3, 17, 21, 28, 40, 41, 43, 54, 55, 80, 81, 82, 83, 90, 91, 98, 99}, line
        if w.get("M") in (0, 1):
            stops.append(block)
        if "T" in w:
            tool = int(w["T"])
        if "H" in w:
            assert w["H"] == tool, number
        rpm, feed = w.get("S", rpm), w.get("F", feed)
        if 90 in g or 91 in g:
            absolute = 90 in g
        if g & {54, 55}:
            offset = next(iter(g & {54, 55}))
            if not offsets or offsets[-1][1] != offset:
                offsets.append((block, offset))
                xyz = [None] * 3
        if 28 in g:
            xyz = [None if k in w else a for k, a in zip("XYZ", xyz)]
            mode = None
            continue
        if 80 in g:
            cycle = mode = None
            continue
        if g & {81, 82, 83}:
            cycle = (w["R"] - w["Z"], w.get("P", 0) / 60000.)
        if g & {0, 1, 2, 3}:
            mode = next(iter(g & {0, 1, 2, 3}))
        if not set(w) & set("XYZIJ"):
            continue
        assert absolute and rows and tool in diam and rpm, line
        row = rows[-1]
        row.update(tool=tool, rpm=rpm, speed=pi * diam[tool] * rpm / 1000)
        end = [w.get(k, a) for k, a in zip("XYZ", xyz)]
        if cycle:
            length, dwell = cycle
            row["dwell"] += dwell
            hits.append((block, end[:2]))
        elif mode == 0:
            length = 0.
        elif mode == 1:
            length = dist(xyz, end)
        elif mode in (2, 3):
            assert end[2] == xyz[2]
            i, j = w["I"], w["J"]
            dx, dy = end[0] - xyz[0] - i, end[1] - xyz[1] - j
            radius = hypot(i, j)
            assert isclose(radius, hypot(dx, dy), abs_tol=.002), line
            angle = atan2(dy, dx) - atan2(-j, -i)
            sweep = tau if end == xyz else (angle if mode == 3 else -angle) % tau
            length = radius * sweep
        else:
            raise ValueError(f"Unknown motion at {number}")
        if length:
            row["time"] += length / feed
        xyz = end
    assert block == 297 and len(rows) == 14 and len(hits) == 14
    assert set(r["tool"] for r in rows) == set(diam)
    assert offsets == [(7, 54), (261, 55)]
    print(" Op   Block   Operation        Tool     rpm    m/min   feed+dwell (min)")
    for i, r in enumerate(rows, 1):
        print(f"{i:3}   N{r['start']:<5}  {r['name']:<16} T{r['tool']:02}   "
              f"{r['rpm']:5.0f}   {r['speed']:6.1f}   {r['time']+r['dwell']:8.3f}")
    feed_time = sum(r["time"] for r in rows)
    dwell_time = sum(r["dwell"] for r in rows)
    print(f"Feed {feed_time:.4f} min + dwell {60*dwell_time:.1f} s = {feed_time+dwell_time:.4f} min")
    print(f"Offset changes {offsets}. M00/M01 blocks {stops}.")
    if not stops:
        print("No stop for re-clamping. Review the two setups separately before any machine use.")
    print("N285 entry radius (mm)", round(hypot(12.366, 2.784), 3))


if __name__ == "__main__":
    audit()
