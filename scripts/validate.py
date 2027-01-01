#!/usr/bin/env python3
"""Compares complete models with published results that take too long for the tests.

Builds the program, solves every case and prints its results next to the published ones.
Arguments select the cases whose names contain one of them. Tables and images are written to
`target/validation`. docs/methods.md lists the sources.
"""

import csv
import math
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PROGRAM = ROOT / "target" / "release" / "weakform"
OUTPUT = ROOT / "target" / "validation"

# For every case: the model, its parameters, and what is compared.
#
# `oscillations`: for every result the published mean value, amplitude and frequency with the
# largest relative differences. None is only printed.
# `values`: the published final value and the largest relative difference.
# `extremes`: the same for the highest or lowest value over time and the time of it.
# `periodic`: the length of a period, and for every result the kind of mean over the last
# period (`mean` or `rms`), its published value and the largest relative difference.
# `measured`: a file with measured values, and the largest root mean square of the differences
# on each line compared to the largest value there, for all lines or for each. None is only printed.
# `curve`: a file with published values, the column that selects the case and its value, the
# result along the curve, and the largest root mean square of the differences of the other one
# compared to its largest value.
# `points`: a file with a published curve and its case there, the results with numbers at their
# ends that are the places and the values, and the largest relative difference.
CASES = {
    # Case FSI3 of ref. Turek2006, finest results of method 3 in table 3 of ref. Turek2010.
    # The forces swing by 27.92 and 157.7 with method 1 there. Takes about an hour.
    "flutter": (
        "examples/flutter.model",
        {"coarseness": 0.4},
        {
            "oscillations": {
                "tip_x": ((-2.88e-3, 2.72e-3, 10.93), (0.01, 0.01, 0.01)),
                "tip_y": ((1.47e-3, 34.99e-3, 5.46), (None, 0.01, 0.01)),
                "drag": ((460.5, 27.74, 10.93), (0.01, 0.02, 0.01)),
                "lift": ((2.50, 153.9, 5.46), (None, 0.02, 0.01)),
            },
        },
    ),
    # First case of ref. Hysing2009, results of the first group on its finest mesh.
    "bubble": (
        "examples/bubble.model",
        {"cells": 64},
        {
            "values": {"height": (1.0813, 0.01)},
            "extremes": {
                "speed": (max, 0.2417, 0.9213, 0.01, 0.02),
                "circularity": (min, 0.9012, 1.9041, 0.02, None),
            },
        },
    ),
    # Case I of ref. Garcke2023 on its finest mesh, around an axis. Its results change by up to 0.4 %
    # from the mesh before.
    "round_bubble": (
        "validation/round_bubble.model",
        {"cells": 128},
        {
            "values": {"height": (1.4897, 0.01)},
            "extremes": {
                "speed": (max, 0.3642, 0.926, 0.01, None),
                "sphericity": (min, 0.9501, 3.0, 0.01, None),
            },
        },
    ),
    # Values of Braack and Richter as given in ref. Nikitin2016 (drag, lift) and
    # ref. Dobroserdova2013 (pressure).
    "cylinder_in_channel": (
        "validation/cylinder_in_channel.model",
        {},
        {
            "values": {
                "drag": (6.18533, 0.002),
                "lift": (0.009401, 0.01),
                "pressure_difference": (0.1710, 0.005),
            }
        },
    ),
    # Table of results in the sources of ref. Castillon2026, model AT2. The plate breaks there
    # between 5.6 and 5.7 um. The force is in kN per mm of the thickness.
    "notched_plate": (
        "validation/notched_plate.model",
        {},
        {
            "values": {"displacement": (5.65, 0.01)},
            "extremes": {"force": (max, 0.7045, 5.6, 0.01, 0.01)},
            "curve": ("notched_plate.csv", "length", 15, "displacement", "force", 0.005),
        },
    ),
    # Measured by Driver and Seegmiller as 6.26 ± 0.10. On the website of ref. NasaTurbulence2026,
    # the same model of turbulence gives 6.07, without a study of the mesh and "not truth".
    "backward_step": (
        "validation/backward_step.model",
        {},
        {"values": {"reattachment": (6.26, 0.1 / 6.26)}},
    ),
    # Limits of several programs for fine meshes, website of ref. NasaTurbulence2026. Their lift of
    # 1.091 is that at Mach 0.15, here without the effect of the speed by the rule of Prandtl and
    # Glauert.
    "airfoil": (
        "validation/airfoil.model",
        {"degrees": 10},
        {"values": {"lift": (1.0787, 0.01), "drag": (0.01227, 0.03)}},
    ),
    # The same at Mach 0.15, for which the values on the website are.
    "airfoil_in_gas": (
        "validation/airfoil_in_gas.model",
        {"degrees": 10},
        {
            "values": {
                "lift": (1.0900, 0.01),
                "drag": (0.01227, 0.01),
                "friction": (0.0062, 0.01),
            }
        },
    ),
    # Same model of turbulence on a fine mesh, website of ref. NasaTurbulence2026.
    "supersonic_plate_2": (
        "validation/supersonic_plate.model",
        {"mach_number": 2, "wall": 1.712},
        {"points": ("supersonic_plate.csv", "mach_2", "re_theta", "friction", 0.01)},
    ),
    "supersonic_plate_5_cold": (
        "validation/supersonic_plate.model",
        {"mach_number": 5, "wall": 1.09, "first": 1.2e-6, "layers": 51},
        {"points": ("supersonic_plate.csv", "mach_5_cold", "re_theta", "friction", 0.01)},
    ),
    "supersonic_plate_5": (
        "validation/supersonic_plate.model",
        {"mach_number": 5, "wall": 5.45, "first": 5e-6, "layers": 43},
        {"points": ("supersonic_plate.csv", "mach_5", "re_theta", "friction", 0.01)},
    ),
    # Measurements in the descriptions of ref. Compumag2026. Those at 200 Hz are 3° late everywhere,
    # which makes up half of the difference.
    "plate_with_hole_50": (
        "validation/plate_with_hole.model",
        {"frequency": 50},
        {"measured": ("plate_with_hole_50.csv", 0.03)},
    ),
    "plate_with_hole_200": (
        "validation/plate_with_hole.model",
        {"frequency": 200},
        {"measured": ("plate_with_hole_200.csv", 0.05)},
    ),
    # Measurements in the descriptions of ref. Compumag2026, means of the two arrangements of the
    # gaps.
    "steel_plates": (
        "validation/steel_plates.model",
        {},
        {"measured": ("steel_plates.csv", 0.02)},
    ),
    # Figure 6(b) of ref. Hakkinen1959, read from the printed plot. Where the layer separates and
    # attaches is compared with a computation by Lusher that ref. Lui2022 shows, as the measured
    # part is shorter than in all laminar computations. These differ among each other by up to 0.05
    # in, see docs/methods.md.
    "strong_shock_at_plate": (
        "validation/shock_at_plate.model",
        {},
        {
            "values": {"separation": (1.553, 0.04), "attachment": (2.390, 0.01)},
            "measured": ("shock_at_plate.csv", {"pressure": 0.02, "friction": None}),
        },
    ),
    # Measurements by Degrez and others, from the drawing in figure 2 of ref. Bugeat2022. Places
    # there are multiples of the distance to the shock, which is 1.96 here. Computations differ from
    # these by up to 6 %, see docs/methods.md.
    "separated_layer": (
        "validation/shock_at_plate.model",
        {"speed_ratio": 2.15, "step_of_pressure": 1.247291, "reynolds": 1e5, "outside": 157},
        {
            "values": {"separation": (0.780 * 1.96, 0.05), "attachment": (1.280 * 1.96, 0.05)},
            "measured": ("separated_layer.csv", 0.03),
        },
    ),
    # Figure 6(a), a shock too weak to separate the layer. The measured friction differs from
    # that of a laminar plate ahead of the shock already.
    "weak_shock_at_plate": (
        "validation/shock_at_plate.model",
        {"step_of_pressure": 1.096412, "shock": 1.927, "reynolds": 2.84e5},
        {"measured": ("weak_shock_at_plate.csv", {"pressure": 0.02, "friction": None})},
    ),
    **{
        # Exact solution, table for three phases in the description of problem 30 of the TEAM
        # workshops, ref. Compumag2026. Losses are those of the whole rotor and of its steel.
        f"induction_motor_{speed}": (
            "validation/induction_motor.model",
            {"speed": speed, "periods": periods},
            {
                "periodic": (
                    1 / 60,
                    {
                        "torque": ("mean", torque, 0.01),
                        "voltage": ("rms", voltage, 0.01),
                        "rotor_loss": ("mean", rotor_loss, 0.01),
                        "steel_loss": ("mean", steel_loss, 0.01),
                    },
                )
            },
        )
        # Near the speed of the field, the start takes longer to fade.
        for speed, periods, torque, voltage, rotor_loss, steel_loss in (
            (0, 5, 3.825857, 0.637157, 1455.644, 17.40541),
            (200, 5, 6.505013, 0.845368, 1179.541, 16.98615),
            (400, 8, -3.89264, 1.477981, 120.0092, 1.383889),
            (1200, 3, -2.24996, 0.556196, 1878.926, 12.01166),
        )
    },
    **{
        # Curves of the full model in figure 2 of ref. Marquis2019, solved on a coarse mesh.
        f"battery_{rate}": (
            "examples/battery.model",
            {"rate": rate},
            {
                "values": {"capacity": (capacity, 0.02)},
                "curve": ("battery.csv", "rate", rate, "capacity", "voltage", 0.005),
            },
        )
        for rate, capacity in ((0.1, 24.569), (1, 24.008), (3, 22.881))
    },
}


def oscillation(times, values):
    """Mean of the extreme values, amplitude and frequency in the last full periods."""
    late = [(t, v) for t, v in zip(times, values) if t >= times[-1] - 1]
    lowest, highest = min(v for _, v in late), max(v for _, v in late)
    mean = (lowest + highest) / 2
    rises = [
        t + (mean - v) * (after - t) / (w - v)
        for (t, v), (after, w) in zip(late, late[1:])
        if v < mean <= w
    ]
    if len(rises) < 2:
        return mean, (highest - lowest) / 2, 0.0
    return mean, (highest - lowest) / 2, (len(rises) - 1) / (rises[-1] - rises[0])


def mean_of_period(times, values, period, kind):
    """The mean or root mean square of the last period, from steps of equal length."""
    late = [v for t, v in zip(times, values) if t > times[-1] - period * (1 - 1e-6)]
    if kind == "rms":
        return math.sqrt(sum(v * v for v in late) / len(late))
    return sum(late) / len(late)


def solve(name, model, parameters):
    """The final results, and the table of results over time if there is one."""
    directory = OUTPUT / name
    directory.mkdir(parents=True, exist_ok=True)
    command = [PROGRAM, "run", ROOT / model]
    for key, value in parameters.items():
        command += ["--set", f"{key}={value}"]
    log = directory / "log.txt"
    with open(log, "w") as file:
        subprocess.run(command, cwd=directory, stdout=file, stderr=file, check=True)
    lines = [line.split(" = ") for line in log.read_text().splitlines()]
    final = {line[0]: float(line[1]) for line in lines if len(line) == 2}
    table = directory / f"{pathlib.Path(model).stem}.csv"
    if not table.exists():
        return final, {}
    with open(table) as file:
        rows = list(csv.DictReader(file))
    return final, {key: [float(row[key]) for row in rows] for key in rows[0]}


def compare(name, value, published, limit):
    """Prints both values, and tells whether they are close enough."""
    difference = value / published - 1
    is_wrong = limit is not None and not abs(difference) <= limit
    line = f"  {name:22} {value:11.4g} published {published:9.4g} {difference:+7.1%}"
    print(f"{line}{'  TOO FAR' if is_wrong else ''}")
    return not is_wrong


def compare_lines(final, file, limits):
    """Compares measured values along lines, where several at a place are components."""
    lines = {}
    with open(ROOT / "validation" / file) as rows:
        for row in csv.DictReader(rows):
            places = lines.setdefault(row["line"], {})
            pair = (final[row["result"]], float(row["published"]))
            places.setdefault(row["place"], []).append(pair)
    is_right = True
    for line, places in lines.items():
        largest = max(math.hypot(*(b for _, b in pairs)) for pairs in places.values())
        squares = sum((a - b) ** 2 for pairs in places.values() for a, b in pairs)
        error = math.sqrt(squares / len(places)) / largest
        limit = limits[line] if isinstance(limits, dict) else limits
        is_close = limit is None or error <= limit
        is_right &= is_close
        text = f"  {line:22} differs by {error:.1%} of the largest measured value"
        print(f"{text}{'' if is_close else '  TOO FAR'}")
    return is_right


def compare_points(final, file, case, along, name, limit):
    """Compares results at some places with a published curve, as far as it reaches."""
    with open(ROOT / "validation" / file) as rows:
        rows = [row for row in csv.DictReader(rows) if row["case"] == case]
    points = [(float(row[along]), float(row[name])) for row in rows]
    checks = []
    for i in range(len(final)):
        x = final.get(f"{along}_{i}", 0.0)
        for (a, low), (b, high) in zip(points, points[1:]):
            if a <= x < b:
                published = low + (high - low) * (x - a) / (b - a)
                checks.append(compare(f"{name} at {x:.0f}", final[f"{name}_{i}"], published, limit))
    return bool(checks) and all(checks)


def compare_curve(table, file, key, case, along, name, limit):
    """Compares a result with a published curve, as far as both of them reach."""
    with open(ROOT / "validation" / file) as rows:
        rows = [row for row in csv.DictReader(rows) if float(row[key]) == case]
    points = [(float(row[along]), float(row[name])) for row in rows]
    # The first row is the state before the current flows.
    places, values = table[along][1:], table[name][1:]
    squares = []
    for x, published in points:
        if places[0] <= x <= places[-1]:
            i = max(1, next(i for i, place in enumerate(places) if place >= x))
            share = (x - places[i - 1]) / (places[i] - places[i - 1])
            value = values[i - 1] + share * (values[i] - values[i - 1])
            squares.append((value - published) ** 2)
    error = math.sqrt(sum(squares) / len(squares)) / max(value for _, value in points)
    is_right = error <= limit
    text = f"  {name:22} differs by {error:.2%} of the largest published value"
    print(f"{text}{'' if is_right else '  TOO FAR'}")
    return is_right


def main():
    names = [n for n in CASES if not sys.argv[1:] or any(a in n for a in sys.argv[1:])]
    if not names:
        sys.exit(f"No such case. There are: {', '.join(CASES)}")
    build = ["cargo", "build", "--release", "--offline"]
    subprocess.run(build, cwd=ROOT, check=True)
    results = []
    for name in names:
        model, parameters, expected = CASES[name]
        print(f"{name}:", flush=True)
        final, table = solve(name, model, parameters)
        for result, (published, limits) in expected.get("oscillations", {}).items():
            found = oscillation(table["time"], table[result])
            parts = zip(("mean", "amplitude", "frequency"), found, published, limits)
            for part, *values in parts:
                results.append(compare(f"{result} {part}", *values))
        for result, values in expected.get("values", {}).items():
            results.append(compare(result, final[result], *values))
        for result, (pick, value, time, *limits) in expected.get("extremes", {}).items():
            found, moment = pick(zip(table[result], table["time"]))
            kind = f"{pick.__name__} {result}"
            results.append(compare(kind, found, value, limits[0]))
            results.append(compare(f"time of {kind}", moment, time, limits[1]))
        period, means = expected.get("periodic", (None, {}))
        for result, (kind, *values) in means.items():
            found = mean_of_period(table["time"], table[result], period, kind)
            results.append(compare(f"{result} {kind}", found, *values))
        if "measured" in expected:
            results.append(compare_lines(final, *expected["measured"]))
        if "points" in expected:
            results.append(compare_points(final, *expected["points"]))
        if "curve" in expected:
            results.append(compare_curve(table, *expected["curve"]))
    sys.exit(not all(results))


if __name__ == "__main__":
    main()
