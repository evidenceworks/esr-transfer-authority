"""Verify the numerical reproduction files."""
from pathlib import Path, PurePosixPath
import hashlib
import re

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "manifests/checksums.sha256"


def scientific_paths(root):
    data_types = {".py", ".csv", ".tsv", ".json", ".jsonld", ".gz", ".npz", ".npy",
                  ".parquet", ".xhtml", ".html", ".xlsx", ".txt"}
    paths = {path.name for path in root.iterdir() if path.is_file()
             and path.suffix.lower() in data_types}
    for folder in ("code", "capacity", "data", "extensions", "resources", "manifests"):
        for path in (root / folder).rglob("*"):
            if (path.is_file() and "__pycache__" not in path.parts
                    and path.suffix.lower() != ".md" and path.name != "LICENSE"
                    and path != root / "manifests/checksums.sha256"):
                paths.add(path.relative_to(root).as_posix())
    return paths


def verify(root=ROOT):
    root = root.resolve()
    expected = {}
    for line in (root / "manifests/checksums.sha256").read_text(encoding="utf-8").splitlines():
        digest, sep, name = line.partition("  ")
        rel = PurePosixPath(name)
        if (not sep or not re.fullmatch(r"[0-9a-f]{64}", digest) or rel.is_absolute()
                or ".." in rel.parts or "\\" in name or name in expected or not name):
            raise ValueError(f"Invalid checksum entry: {name}")
        expected[name] = digest
    if set(expected) != scientific_paths(root):
        raise ValueError("The numerical file inventory differs from the checksum list.")
    for name, digest in expected.items():
        path = root / name
        if path.is_symlink() or not path.resolve().is_relative_to(root):
            raise ValueError(f"Invalid file: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch: {name}")
    return len(expected)


if __name__ == "__main__":
    print(f"Verified {verify()} scientific files.")
