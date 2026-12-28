#!/usr/bin/env python3
"""Prints the licenses of the libraries that are part of the program.

    python3 scripts/licenses.py > THIRD_PARTY_LICENSES.txt
"""
import json
import re
import subprocess
import sys
from pathlib import Path


def cargo(*args):
    return subprocess.run(["cargo", *args], check=True, capture_output=True, text=True).stdout


tree = cargo("tree", "--locked", "--target", "all", "-e", "normal,no-proc-macro", "--prefix", "none", "-f", "{p}")
used = {tuple(line.split()[:2]) for line in tree.splitlines() if line.strip()}
packages = json.loads(cargo("metadata", "--locked", "--format-version", "1"))["packages"]
NAMES = re.compile(r"(licen[cs]e|copying|copyright|notice|unlicense)", re.I)

print("leaf-bio includes these libraries.")
for package in sorted(packages, key=lambda p: p["name"]):
    if (package["name"], "v" + package["version"]) not in used or package["name"] == "leaf-bio":
        continue
    folder = Path(package["manifest_path"]).parent
    # The C libraries are in a subfolder with their own license.
    found = [p for pattern in ("*", "*/*") for p in sorted(folder.glob(pattern))
             if p.is_file() and NAMES.match(p.name) and p.suffix not in (".rs", ".py")]
    # zstd and xz also come with GPL texts, for the license not chosen and for
    # tools that aren't part of the program.
    texts = [(p.relative_to(folder), p.read_text(errors="replace").strip()) for p in found]
    texts = [(name, text) for name, text in texts if not re.match(r"\s*GNU (LESSER )?GENERAL PUBLIC", text)]
    if package["name"].startswith("noodles"):
        # Its crates leave out the text.
        texts = [("LICENSE", (Path(__file__).parent / "noodles-LICENSE").read_text().strip())]
    if not texts:
        sys.exit(f"{package['name']} has no license text. Add it to scripts/licenses.py.")
    print(f"\n{'=' * 78}\n{package['name']} {package['version']}\nLicense: {package['license']}")
    print("Authors: " + (", ".join(re.sub(r"\s*<.*?>", "", a) for a in package["authors"]) or "not listed"))
    print(f"Source: {package['repository'] or 'https://crates.io/crates/' + package['name']}")
    for name, text in texts:
        print(f"\n--- {name}\n\n{text}")
