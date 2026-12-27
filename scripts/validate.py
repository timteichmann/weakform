#!/usr/bin/env python3
"""Compares complete models with published results that take too long for the tests.

Builds the program, solves every case and prints its results next to the published ones.
Arguments select the cases whose names contain one of them. Tables and images are written to
`target/validation`. docs/methods.md lists the sources.
"""

import csv
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PROGRAM = ROOT / "target" / "release" / "weakform"
OUTPUT = ROOT / "target" / "validation"

# For every case: the model, its parameters, and for every result the published mean value,
# amplitude and frequency with the largest relative differences. None is only printed.
CASES = {
    # Case FSI3 of ref. Turek2006, finest results of method 3 in table 3 of ref. Turek2010.
    "flutter": (
        "flutter",
        {"coarseness": 0.7},
        {
            "tip_x": ((-2.88e-3, 2.72e-3, 10.93), (0.05, 0.05, 0.02)),
            "tip_y": ((1.47e-3, 34.99e-3, 5.46), (None, 0.05, 0.02)),
            "drag": ((460.5, 27.74, 10.93), (0.02, 0.05, 0.02)),
            "lift": ((2.50, 153.9, 5.46), (None, 0.05, 0.02)),
        },
    ),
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


def solve(name, model, parameters):
    """The table of results over time, one list for each name."""
    directory = OUTPUT / name
    directory.mkdir(parents=True, exist_ok=True)
    command = [PROGRAM, "run", ROOT / "examples" / f"{model}.model"]
    for key, value in parameters.items():
        command += ["--set", f"{key}={value}"]
    with open(directory / "log.txt", "w") as log:
        subprocess.run(command, cwd=directory, stdout=log, stderr=log, check=True)
    with open(directory / f"{model}.csv") as file:
        rows = list(csv.DictReader(file))
    return {key: [float(row[key]) for row in rows] for key in rows[0]}


def main():
    names = [n for n in CASES if not sys.argv[1:] or any(a in n for a in sys.argv[1:])]
    if not names:
        sys.exit(f"No such case. There are: {', '.join(CASES)}")
    build = ["cargo", "build", "--release", "--offline"]
    subprocess.run(build, cwd=ROOT, check=True)
    failed = False
    for name in names:
        model, parameters, expected = CASES[name]
        print(f"{name}:", flush=True)
        table = solve(name, model, parameters)
        for result, (published, limits) in expected.items():
            found = oscillation(table["time"], table[result])
            parts = zip(("mean", "amplitude", "frequency"), found, published, limits)
            for part, value, reference, limit in parts:
                difference = value / reference - 1
                wrong = limit is not None and abs(difference) > limit
                failed |= wrong
                line = f"  {result:6} {part:9} {value:11.4g} published {reference:9.4g}"
                print(f"{line} {difference:+7.1%}{'  TOO FAR' if wrong else ''}")
    sys.exit(failed)


if __name__ == "__main__":
    main()
