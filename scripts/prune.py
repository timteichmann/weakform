#!/usr/bin/env python3
"""Deletes old builds from the target directory, which Cargo itself never does.

Of every library, program and test, the current build and one older build stay in each profile.
Builds of crates and targets that no longer exist go entirely. `--dry-run` only shows the sizes.
"""

import collections
import fcntl
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
OLD = 1
KIND = re.compile(r"(?:test-|bench-|doc-)?(?:lib|bin|example|integration-test|bench)-")


def targets():
    """The names of the targets of every package, as crates."""
    command = ["cargo", "metadata", "--offline", "--no-deps", "--format-version=1"]
    output = subprocess.run(command, cwd=ROOT, stdout=subprocess.PIPE, check=True).stdout
    return {
        package["name"]: {target["name"].replace("-", "_") for target in package["targets"]}
        for package in json.loads(output)["packages"]
    }


def outdated(directory, known, used):
    """Everything in the directory of a profile that can go."""
    groups, oldest = collections.defaultdict(list), {}
    for package in (directory / "build").iterdir():
        if package.name not in known:
            yield package
            continue
        for unit in package.iterdir():
            stamp = unit / "fingerprint" / "invoked.timestamp"
            for path in unit.glob("fingerprint/*.json"):
                kind = KIND.match(path.stem)
                if not kind or not stamp.exists():
                    continue
                crate = path.stem[kind.end() :].replace("-", "_")
                if crate not in known[package.name]:
                    yield unit
                    continue
                profile = json.loads(path.read_text())["profile"]
                group = groups[package.name, path.stem, profile]
                group.append((stamp.stat().st_mtime, unit, crate))
    for group in groups.values():
        group.sort(reverse=True)
        for place, (time, unit, crate) in enumerate(group):
            if place <= OLD or unit in used:
                oldest[crate] = min(time, oldest.get(crate, time))
            else:
                yield unit
    # These do not name their build, but are written after it has started.
    if (directory / "incremental").is_dir():
        for path in (directory / "incremental").iterdir():
            crate = path.name.rsplit("-", 1)[0]
            if crate not in oldest or path.stat().st_mtime < oldest[crate]:
                yield path
    names = set().union(*known.values())
    for path in [*directory.iterdir(), *directory.glob("examples/*")]:
        if path.is_file() and not path.name.startswith("."):
            name = path.name.split(".")[0].replace("-", "_")
            if name not in names and name.removeprefix("lib") not in names:
                yield path


def size(paths):
    """The space of files in bytes, with those that have several names counted once."""
    files = {}
    for path in paths:
        for file in [path, *path.rglob("*")] if path.is_dir() else [path]:
            state = file.lstat()
            files[state.st_ino] = state.st_blocks * 512
    return sum(files.values())


def prune(used=(), dry=False):
    """Deletes old builds, but none of the programs in `used`. Returns the bytes freed."""
    known, freed = targets(), 0
    used = {pathlib.Path(program).parent.parent for program in used}
    for lock in sorted((ROOT / "target").glob("**/.cargo-build-lock")):
        directory = lock.parent
        if not (directory / "build").is_dir():
            continue
        locks = [open(path) for path in directory.glob(".cargo*lock")]
        try:
            for file in locks:
                fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
            paths = list(outdated(directory, known, used))
            space = size(paths)
            freed += space
            if dry:
                print(f"{directory.relative_to(ROOT)}: {space / 1e9:.1f} GB in {len(paths)} places")
                continue
            for path in paths:
                shutil.rmtree(path) if path.is_dir() else path.unlink()
        except BlockingIOError:
            print(f"{directory.relative_to(ROOT)} is in use and stays as it is")
        finally:
            for file in locks:
                file.close()
    return freed


if __name__ == "__main__":
    dry = "--dry-run" in sys.argv
    print(f"{prune(dry=dry) / 1e9:.1f} GB {'can be ' if dry else ''}freed")
