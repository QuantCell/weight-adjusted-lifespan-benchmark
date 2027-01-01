#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Paul-Edouard Bouvet

"""Write the deposit manifest after regenerating the release outputs."""
import pathlib

from crbench import sha256

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "SHA256SUMS.txt"

def release_files():
    return sorted(
        p for p in ROOT.rglob("*")
        if p.is_file()
        and "__pycache__" not in p.parts
        and ".git" not in p.parts
        and p.name != MANIFEST.name
    )


def main():
    lines = [f"{sha256(p)}  ./{p.relative_to(ROOT).as_posix()}\n" for p in release_files()]
    with MANIFEST.open("w", encoding="utf-8", newline="\n") as handle:
        handle.writelines(lines)
    print(f"wrote {MANIFEST.name}: {len(lines)} entries")


if __name__ == "__main__":
    main()
