#!/usr/bin/env python3
"""Builds and runs all tests, each in its own process on one processor, longest first.

This takes far less time than `cargo test`, where every test uses all processors at once.
Test programs that have passed before are skipped until their code or data changes, unless
they are quick; `--all` runs them as well. Other arguments select the tests whose names contain one of them.
"""

import hashlib
import json
import os
import pathlib
import subprocess
import sys
import threading
import time

sys.dont_write_bytecode = True
from prune import prune

ROOT = pathlib.Path(__file__).resolve().parent.parent
CACHE = ROOT / "target" / "tests.json"
# Longest time for a test in seconds. Only a test that hangs should reach it.
LIMIT = 200


def programs():
    """The directory and the executable of every test program."""
    command = ["cargo", "test", "--offline", "--workspace", "--no-run"]
    command += ["--message-format=json-render-diagnostics"]
    build = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE, text=True)
    if build.returncode:
        sys.exit("The tests do not compile.")
    for line in build.stdout.splitlines():
        message = json.loads(line) if line.startswith("{") else {}
        if message.get("executable") and message["profile"]["test"]:
            yield os.path.dirname(message["manifest_path"]), message["executable"]


def fingerprint(paths):
    digest = hashlib.sha256()
    for path in paths:
        digest.update(str(path).encode() + b"\0" + path.read_bytes())
    return digest.hexdigest()


def processors():
    """One processor of each core that may be used. Two on the same core hardly help."""
    if not hasattr(os, "sched_getaffinity"):
        return range(max(1, (os.cpu_count() or 1) // 2))
    cores = {}
    for processor in sorted(os.sched_getaffinity(0)):
        path = f"/sys/devices/system/cpu/cpu{processor}/topology/thread_siblings_list"
        try:
            core = pathlib.Path(path).read_text()
        except OSError:
            core = processor
        cores.setdefault(core, processor)
    found = list(cores.values())
    try:
        # A container may get less time than it has processors.
        quota, period = pathlib.Path("/sys/fs/cgroup/cpu.max").read_text().split()
        found = found[: max(1, int(quota) // int(period))]
    except (OSError, ValueError):
        pass
    return found


def run(job, processor):
    directory, program, name = job
    # Not available on all systems.
    bind = getattr(os, "sched_setaffinity", lambda *_: None)
    try:
        result = subprocess.run(
            [program, "--exact", name],
            cwd=directory,
            preexec_fn=lambda: bind(0, {processor}),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=LIMIT,
        )
    except subprocess.TimeoutExpired:
        return f"no result after {LIMIT} s"
    return result.stdout if result.returncode else None


def main():
    chosen = [argument for argument in sys.argv[1:] if argument != "--all"]
    try:
        cache = json.loads(CACHE.read_text())
    except (OSError, ValueError):
        cache = {"passed": {}, "times": {}}
    # Any test may read these.
    data = [p for p in ROOT.glob("crates/*/tests/data/**/*") if p.is_file()]
    data += [p for p in (ROOT / "examples").rglob("*") if p.is_file()]
    data = fingerprint(sorted(data))
    jobs, prints, skipped = [], {}, 0
    title = lambda job: f"{os.path.basename(job[1]).rsplit('-', 1)[0]} {job[2]}"
    built = list(programs())
    prune(used=[program for _, program in built])
    for directory, program in built:
        prints[program] = fingerprint([pathlib.Path(program)]) + data
        listed = subprocess.run([program, "--list"], capture_output=True, text=True, check=True)
        names = [l[: -len(": test")] for l in listed.stdout.splitlines() if l.endswith(": test")]
        # Quick ones may depend on any file and are always run.
        duration = sum(cache["times"].get(title((directory, program, n)), 1.0) for n in names)
        if cache["passed"].get(program) == prints[program] and "--all" not in sys.argv:
            if not chosen and duration > 0.5:
                skipped += 1
                continue
        names = [n for n in names if not chosen or any(part in n for part in chosen)]
        jobs += [(directory, program, name) for name in names]
    jobs.sort(key=lambda job: cache["times"].get(title(job), 1.0))
    waiting, failed, lock = list(jobs), [], threading.Lock()

    def work(processor):
        while True:
            with lock:
                if not waiting:
                    return
                job = waiting.pop()
            start = time.monotonic()
            error = run(job, processor)
            with lock:
                cache["times"][title(job)] = round(time.monotonic() - start, 2)
                if error is not None:
                    failed.append(job)
                    print(f"FAILED {title(job)}\n{error}")

    start = time.monotonic()
    threads = [threading.Thread(target=work, args=(p,)) for p in processors()]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    if not chosen:
        broken = {program for _, program, _ in failed}
        cache["passed"] = {p: f for p, f in prints.items() if p not in broken}
    CACHE.write_text(json.dumps(cache, indent=1))
    seconds = time.monotonic() - start
    print(f"{len(jobs) - len(failed)} tests passed, {len(failed)} failed in {seconds:.0f} s")
    if skipped:
        print(f"{skipped} programs have not changed since they passed")
    for job in failed:
        print(f"FAILED {title(job)}")
    sys.exit(bool(failed))


main()
