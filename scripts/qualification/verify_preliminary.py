"""Verify the previously reviewed #325 synthetic evidence archive in place."""

import argparse
from hashlib import sha256
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

EXPECTED = "ac25b6fe6a315e2014dfc5a22a81a95f1f09855bbc428c4523a1e7321d40c08f"
MANIFEST = "mdscope-325-preliminary/BUNDLE.sha256"


def verify(path):
    if sha256(path.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Preliminary evidence ZIP SHA-256 differs from the reviewed digest")
    with ZipFile(path) as archive:
        if archive.testzip() is not None:
            raise ValueError("Preliminary evidence ZIP member failed its integrity check")
        names = archive.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate ZIP members")
        listed = {}
        for line in archive.read(MANIFEST).decode().splitlines():
            digest, name = line.split("  ", 1)
            relative = PurePosixPath(name)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError(f"Invalid receipt path: {name}")
            member = f"{PurePosixPath(MANIFEST).parent}/{name}"
            if member in listed:
                raise ValueError(f"Duplicate payload receipt: {name}")
            listed[member] = digest
        if set(listed) | {MANIFEST} != set(names):
            raise ValueError("Payload receipts do not describe the exact ZIP inventory")
        for member, digest in listed.items():
            if sha256(archive.read(member)).hexdigest() != digest:
                raise ValueError(f"Payload receipt failed: {member}")
    return len(listed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zip", type=Path)
    args = parser.parse_args()
    print(f"{verify(args.zip)} payload receipts verified. Archive SHA-256 {EXPECTED}")
