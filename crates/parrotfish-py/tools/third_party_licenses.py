"""Writes THIRD_PARTY_LICENSES.txt: the licences of the Rust crates compiled into the wheels.

Their licences (MIT, BSD, Apache-2.0, ...) ask for their notices to go with the binary. Run after a
change of Cargo.lock, from anywhere, without arguments; `--check` (the release workflow) only
compares and exits with 1 if the file is out of date.
"""

import json
import subprocess
import sys
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1]
OUTPUT = PACKAGE / "THIRD_PARTY_LICENSES.txt"
RULE = "=" * 80
LICENCE_FILES = ("LICENSE", "COPYING", "UNLICENSE", "NOTICE")


def cargo(*args: str) -> str:
    command = ["cargo", *args, "--locked"]
    return subprocess.run(
        command, cwd=PACKAGE, check=True, capture_output=True, encoding="utf-8"
    ).stdout


def text() -> str:
    # The crates linked into the module, on any platform (no build or dev dependencies).
    tree = cargo(
        "tree", "-p", "parrotfish-py", "-e", "normal", "--target", "all",
        "--prefix", "none", "--format", "{p}",
    )  # fmt: skip
    linked = {tuple(line.split()[:2]) for line in tree.splitlines() if line}
    parts = ["The parrotfish wheels contain the Rust crates below, under these licences.\n"]
    for p in sorted(json.loads(cargo("metadata", "--format-version", "1"))["packages"],
                    key=lambda p: (p["name"], p["version"])):  # fmt: skip
        if (p["name"], f"v{p['version']}") not in linked or p["source"] is None:
            continue
        root = Path(p["manifest_path"]).parent
        files = sorted(
            f for f in root.iterdir()
            if f.is_file() and f.name.upper().startswith(LICENCE_FILES)
        )  # fmt: skip
        # Where the licence is a choice of MIT or another, parrotfish takes MIT.
        if any("MIT" in f.name.upper() for f in files):
            files = [f for f in files if "APACHE" not in f.name.upper()]
        title = f"{p['name']} {p['version']} ({p['license']})"
        parts.append(f"{RULE}\n{title}\n{p['repository']}\n{RULE}\n")
        if not files:
            sys.exit(f"{p['name']} {p['version']}: no licence file in {root}")
        parts += [f"--- {f.name}\n\n{f.read_text(encoding='utf-8').strip()}\n" for f in files]
    return "\n".join(parts).replace("\r\n", "\n")


if __name__ == "__main__":
    new = text()
    if sys.argv[1:] == ["--check"]:
        if OUTPUT.read_text(encoding="utf-8") != new:
            sys.exit(f"{OUTPUT.name} is out of date: run tools/third_party_licenses.py")
    else:
        OUTPUT.write_text(new, encoding="utf-8", newline="\n")
