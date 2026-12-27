"""HAHPS archive replay. Python 3.10+. No trajectory, MD executable or network."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import statistics as st

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
ARMS = "TJFQR"
REPS = 20_000


def check(ok, what):
    if not ok:
        raise ValueError(str(what))


def near(x, y, tol=1e-6):
    check(abs(float(x) - float(y)) < tol, (x, y, tol))


def verify_files():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, rel = line.split("  ", 1)
        path = ROOT / rel
        check(not Path(rel).is_absolute() and path.resolve().is_relative_to(ROOT)
              and path.is_file() and not path.is_symlink() and rel not in seen, rel)
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, rel)
        seen.add(rel)
    check({"replay.py", "README.md", "VERSION"}.issubset(seen), "manifest")
    check({p.relative_to(ROOT).as_posix() for p in DATA.iterdir()} ==
          {p for p in seen if p.startswith("data/")}, "unlisted data")
    print("Local SHA-256 checks passed for", len(seen), "files")


def rows(name):
    with (DATA / (name + ".csv")).open(encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def indexed(name, keys, n):
    data = rows(name)
    index = {tuple(row[k] for k in keys.split()): row for row in data}
    check(len(index) == len(data) == n, name)
    return index


def ensemble():
    panel = indexed("panel", "seed arm", 120)
    curves = json.loads((DATA / "curves.json").read_bytes())
    seeds = sorted({s for s, a in panel})
    check(len(seeds) == 24 and set(curves) == {s+a for s in seeds for a in ARMS}, "boxes")
    values = {}
    cells = {(batch, layer): [] for batch in "AB" for layer in range(3)}
    for s in seeds:
        base = panel[s, "T"]
        cell = (base["batch"], int(base["layer"]))
        cells[cell].append(s)
        for a in ARMS:
            r = panel[s, a]
            check((r["batch"], int(r["layer"])) == cell, (s, a))
            y = curves[s+a]
            check(len(y) == 251 and all(abs(v) <= 1.0000001 for v in y), s+a)
            near(y[0], 1)
            value = sum(2*(u+v) for u, v in zip(y, y[1:]))
            near(value, r["I"], 1e-9)
            values[s, a] = value
            if a in "TJF" or cell[0] == "B":
                wall = float(r["qpc"])
                check(wall > 0 and abs(wall/float(r["raw"])-1) < .01, (s, a, "clocks"))
                if a != "T":
                    check(wall > float(base["qpc"]), (s, a, "rank"))
            else:
                check(not r["qpc"] and not r["raw"], (s, a, "unpriced"))
    check(all(len(block) == 4 for block in cells.values()), "strata")
    print("R237-241: 24 boxes, 120 curves. T cheapest among timed arms in 24/24.")
    for batch in "AB":
        costs = [st.mean(float(r["qpc"]) for r in panel.values()
                         if r["arm"] == a and r["batch"] == batch) for a in "TJF"]
        print(batch, "T J F seconds (separate scopes)", *(round(t, 6) for t in costs))
    return cells, values


def samples(cells, values, rng, primary):
    n = 4 * len(cells)
    if primary:
        import numpy as np
        draws = np.zeros((REPS, len(ARMS)))
        for block in cells:
            x = np.array([[values[s, a] for a in ARMS] for s in block])
            draws += x[rng.integers(0, 4, size=(REPS, 4))].sum(axis=1)
        return dict(zip(ARMS, (draws/n).T))
    out = {a: [] for a in ARMS}
    for _ in range(REPS):
        draw = [s for block in cells for s in rng.choices(block, k=4)]
        for a in ARMS:
            out[a].append(sum(values[s, a] for s in draw)/n)
    return out


def band(x):
    q = st.quantiles(x, n=40, method="inclusive")
    return q[0], q[-1]


def screen(primary):
    cells, x = ensemble()
    summary = indexed("integrals", "group arm", 15)
    paired = indexed("paired", "group arm ref", 30)
    gates = indexed("gates", "group arm budget_fs", 27)
    if primary:
        import numpy as np
        rng = np.random.Generator(np.random.PCG64(237241))
    else:
        rng = random.Random(2410237)
    print("95% stratified intervals:", "original PCG64 stream" if primary else "stdlib cross-check")
    for g in ("A", "B", "AB"):
        blocks = [cells[b, k] for b in g for k in range(3)]
        seeds = sum(blocks, [])
        def se(fn):
            return math.sqrt(sum(4*st.variance(fn(s) for s in c) for c in blocks))/len(seeds)
        draws = samples(blocks, x, rng, primary)
        ci = {a: band(draws[a]) for a in ARMS}
        means = {a: st.mean(x[s, a] for s in seeds) for a in ARMS}
        stderr = {a: se(lambda s: x[s, a]) for a in ARMS}
        print(g, "means (fs)", " ".join(f"{a}={means[a]:.3f}" for a in ARMS))
        for a in ARMS:
            r = summary[g, a]
            near(len(seeds), r["n"])
            near(means[a], r["mean"])
            near(stderr[a], r["se"])
            if primary:
                near(ci[a][0], r["low"])
                near(ci[a][1], r["high"])
        bounds = {}
        for (group, a, b), r in paired.items():
            if group != g:
                continue
            near(means[a] - means[b], r["difference"])
            near(se(lambda s: x[s, a]-x[s, b]), r["paired_se"])
            near(math.hypot(stderr[a], stderr[b]), r["independent_se"])
            lo, hi = band([u-v for u, v in zip(draws[a], draws[b])])
            if primary:
                near(lo, r["low"])
                near(hi, r["high"])
            bounds[a, b] = max(abs(lo), abs(hi))
        hull = (max(ci[a][1] for a in "QR") - min(ci[a][0] for a in "QR"))/2
        qr = bounds["Q", "R"]
        print(f"  Q-R bound {qr:.4f}, reference half-width {hull:.4f}, 1.96 SE(R) {1.96*stderr['R']:.4f}")
        for budget in (1, 5, 10):
            accepted, precise = [], []
            for a in "TJF":
                r = gates[g, a, str(budget)]
                passed = max(qr, bounds[a, "Q"], bounds[a, "R"]) <= budget
                width = (ci[a][1]-ci[a][0])/2
                absolute = passed and max(hull, width) <= budget
                if primary:
                    near(qr, r["QR_bound"])
                    near(hull, r["ref_hull_half"])
                    near(width, r["estimate_half"])
                check(str(qr <= budget) == r["eligible_ref"], (g, a, budget, "Q-R"))
                for flag, key in ((passed, "paired"), (absolute, "absolute_gate")):
                    check(r[key] == ("in" if flag else "unknown"), (g, a, budget, key))
                if passed:
                    accepted.append(a)
                if absolute:
                    precise.append(a)
            print(f"  {budget:2d} fs paired={''.join(accepted) or '-'}  precision={''.join(precise) or '-'}")
    print("All 27 decision rows agree. '-' means unresolved.")


def deliveries():
    labels = indexed("labels", "seed arm target", 18)
    clocks = indexed("clocks", "seed arm scene", 18)
    route = indexed("route", "seed target", 6)
    seeds = sorted({s for s, target in route})
    check(len(seeds) == 3, "orders")
    time = {}
    for s in seeds:
        for a in ("V10", "M12", "M16"):
            t = []
            for scene in "12":
                r = clocks[s, a, scene]
                wall = float(r["qpc"])
                check(wall > 0 and abs(wall/float(r["raw"])-1) <= .01, "clock")
                t.append(wall)
            time[s, a] = st.mean(t)
            for target in "SL":
                r = labels[s, a, target]
                lo, hi, budget = (float(r[k]) for k in ("lo", "hi", "budget"))
                check(0 <= lo <= float(r["rms"]) <= hi, "bracket")
                status = "pass" if hi <= budget else "fail" if lo > budget else "unknown"
                check(r["A"] == r["E8"] == "pass" and r["label"] == r["quality"] == status,
                      (s, a, target, "eligibility"))
                check((status == "pass") == (target == "S" or a == "M16"), "pass pattern")
    one = sum(time[s, "M16"] for s in seeds)
    base = 2*one
    chosen = fee = 0.
    for (s, target), r in route.items():
        a = r["choice"]
        check(a == {"S": "M12", "L": "M16"}[target] and labels[s, a, target]["label"] == "pass",
              "archived lookup")
        chosen += time[s, a]
        fee += float(r["fee_s"])
    total = chosen+fee
    gain = 100*(1-total/base)
    near(base, 101.0960619)
    near(total, 89.81203738)
    near(gain, 11.1616855374)
    print(f"R222-226: existing library, separate orders {base:.8f} -> {total:.8f} s "
          f"(lookup {fee:.8f} s included), {gain:.4f}% less")
    print(f"Joint order: one M16 per box {one:.8f} s, no gain. Library construction excluded.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary", action="store_true", help="also match original interval values using NumPy")
    args = parser.parse_args()
    verify_files()
    screen(args.primary)
    deliveries()
    print("PASS: archived numerical evidence only. No MD or timing runs.")
