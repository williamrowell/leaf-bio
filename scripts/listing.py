#!/usr/bin/env python3
"""Prints the listing.toml that Leaf's catalog needs for one release.

    python3 scripts/listing.py FOLDER

FOLDER holds one leaf-bio-<target> file for each target, exactly as released.
Needs Python 3.11 or later.
"""
import hashlib
import sys
import tomllib
from pathlib import Path

TARGETS = ("x86_64-unknown-linux-gnu", "aarch64-unknown-linux-gnu", "x86_64-apple-darwin", "aarch64-apple-darwin")
LIMIT = 64 * 1024 * 1024

root = Path(__file__).resolve().parent.parent
package = tomllib.loads((root / "Cargo.toml").read_text())["package"]
manifest = tomllib.loads((root / "extension/extension.toml").read_text())
if package["version"] != manifest["version"]:
    sys.exit("Cargo.toml and extension/extension.toml have different versions.")
source = package["repository"]

print(f'source = "{source}"\nsupport = "{source}/issues"\nlicense = "{package["license"]}"')
for target in TARGETS:
    name = f"leaf-bio-{target}"
    data = (Path(sys.argv[1]) / name).read_bytes()
    if not 0 < len(data) <= LIMIT:
        sys.exit(f"{name} has a size Leaf doesn't accept.")
    print(f"""
[artifacts.{target}]
url = "{source}/releases/download/v{package["version"]}/{name}"
bytes = {len(data)}
sha256 = "{hashlib.sha256(data).hexdigest()}\"""")
