"""Run the numerical calculations and export their results."""
from pathlib import Path
import argparse
import csv
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import os
import subprocess
import sys
import zipfile
from importlib import metadata
from verify import verify

ROOT = Path(__file__).resolve().parents[1]


def export_results(archive_path, members):
    """Export and verify the numerical files."""
    names = [name for _, name in members]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate result file names.")
    expected = {}
    for path, name in members:
        with path.open("rb") as stream:
            expected[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as archive:
        for path, name in members:
            compression = zipfile.ZIP_STORED if path.suffix in {".gz", ".npz"} else zipfile.ZIP_DEFLATED
            archive.write(path, name, compress_type=compression)
    with zipfile.ZipFile(archive_path) as archive:
        if archive.testzip() is not None or sorted(archive.namelist()) != sorted(names):
            raise ValueError("Results ZIP failed its integrity check.")
        for name, digest in expected.items():
            with archive.open(name) as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                    raise ValueError(f"Result file mismatch: {name}")
    return len(names)


def policy_summary(directory, claims):
    cert = json.loads((directory / "holder_certificate/rational_certificate.json").read_text())
    with (directory / "external_resources/external_inputs_and_bounds.csv").open(newline="") as stream:
        external = list(csv.DictReader(stream))
    endpoint_upper = sum(Decimal(row["WEM_external_upper_Mt"]) for row in external)
    history_upper = sum(
        Decimal(sum(map(int, row["AEA_tonnes"].split())) + int(row["ETS_tonnes"])) / 1_000_000
        + Decimal(row["land_cap_Mt"]) - Decimal(row["WEM_hist_lower"])
        for row in external
    )
    eu_gap = -Decimal(str(claims["WEM_revised_ETS_and_land_balance_Mt"]))
    return {
        "five_holder_premium_Mt": float(Fraction(cert["premium_fraction"])),
        "five_country_groups_passing": cert["subsets"]["5"]["survivors"],
        "four_country_groups_passing": len(cert["subsets"]["4"]["survivors"]),
        "shortfall_with_external_WEM_endpoints_Mt": float(eu_gap - endpoint_upper),
        "shortfall_with_external_history_only_Mt": float(eu_gap - history_upper),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--quick-only", action="store_true")
    parser.add_argument("--exhaustive-holders", action="store_true")
    args = parser.parse_args()
    count = verify(ROOT)
    packages = dict(line.split("==") for line in (ROOT / "requirements.txt").read_text().splitlines() if line.strip())
    installed = {name: metadata.version(name) for name in packages}
    if installed != packages:
        raise SystemExit("Install the pinned environment with python -m pip install -r requirements.txt.")
    output = args.output.resolve()
    if output.exists() and any(output.iterdir()):
        raise SystemExit("Choose a new or empty output directory.")
    output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONOPTIMIZE="0", PYTHONDONTWRITEBYTECODE="1",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    reports = {}
    for mode in (["quick"] if args.quick_only else ["quick", "core"]):
        target = output / mode
        command = [sys.executable, str(ROOT / "code/reproduce.py"), "--mode", mode, "--output", str(target)]
        if args.exhaustive_holders and mode == "core":
            command.append("--exhaustive-holders")
        subprocess.run(command, cwd=ROOT, env=env, check=True)
        reports[mode] = json.loads((target / "run_summary.json").read_text())
    selected = "quick" if args.quick_only else "core"
    summary = {"mode": selected, "scientific_files_verified": count,
               "scientific_manifest_sha256": hashlib.sha256((ROOT / "manifests/checksums.sha256").read_bytes()).hexdigest(),
               "software": {"python": sys.version.split()[0], **installed},
               "claims": reports[selected]["claims"]}
    summary["claims"].update(policy_summary(output / selected, summary["claims"]))
    if (ROOT / ".git").exists():
        summary["commit"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                                      text=True).strip()
    if verify(ROOT) != count:
        raise ValueError("Numerical inputs changed during execution.")
    report = output / "results_summary.json"
    report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    archive_path = output / "esr-transfer-results.zip"
    members = [(report, "results_summary.json")]
    for path in sorted((output / selected).rglob("*")):
        if path.is_file() and "logs" not in path.relative_to(output / selected).parts:
            members.append((path, path.relative_to(output / selected).as_posix()))
    if selected == "core":
        members.append((output / "quick/run_summary.json", "quick_summary.json"))
        members.append((ROOT / "docs/results.md", "results.md"))
    count_exported = export_results(archive_path, members)
    print(f"Verified {count_exported} files in {archive_path.name}.", flush=True)


if __name__ == "__main__":
    main()
