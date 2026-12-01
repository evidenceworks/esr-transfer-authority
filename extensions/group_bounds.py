"""Exact group bounds at discrepancy retention 0.41.

Usage: python group_bounds.py REPOSITORY OUTPUT_DIR
Uses the published national inputs and rational arithmetic in million tonnes.
The resource accounts follow the repository's MIT-licensed exact_certificate.py.
"""
import csv
import itertools
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
from xml.etree import ElementTree as ET

def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def accounts(repo):
    data = repo / "data"
    inputs = read_rows(data / "esr_country_year_exact_aea.csv")
    errors = read_rows(data / "projection_discrepancies.csv")
    names = sorted({row["country"] for row in inputs})
    allocation = {(r["country"], int(r["year"])): Q(r["allocation_tonnes"]) / 1_000_000 for r in inputs}
    reference = {(r["country"], int(r["year"])): Q(r["emissions_mt"]) for r in inputs}
    comparisons = {(r["country"], (r["vintage"], r["year"])):
                   (Q(r["emissions_mt_vintage"]), Q(r["emissions_mt_2026"])) for r in errors}
    pairs = sorted({(r["vintage"], r["year"]) for r in errors})
    ets = {}
    for tr in ET.parse(data / "ets_2025_1405_actual.xhtml").getroot().findall(".//{*}tr"):
        cells = [" ".join("".join(c.itertext()).split()) for c in tr.findall("{*}td")]
        if len(cells) == 2 and cells[0] in names:
            ets[cells[0]] = Q("".join(ch for ch in cells[1] if ch.isdigit())) / 1_000_000
    paths = {}
    forms = [("reference", None), *itertools.product(["proportional", "absolute"], pairs)]
    for history, corner in itertools.product((Q(0), Q(1, 20)), repeat=2):
        for form, pair in forms:
            balances, purchases = {}, {}
            for name in names:
                largest = debit = eligible = Q(0)
                for year in range(2021, 2031):
                    emission = reference[name, year] + (history if year < 2026 else corner)
                    if year >= 2026 and pair:
                        previous, observed = comparisons[name, pair]
                        if form == "proportional":
                            shock = emission * ((observed + corner) / (previous - corner) - 1)
                        else:
                            shock = observed - previous + 2 * corner
                        emission += shock * Q(41, 100) ** (year - 2026)
                    current = emission - allocation[name, year]
                    debit += current
                    eligible += max(Q(0), current)
                    ets_available = min(eligible, ets.get(name, 0))
                    borrowing_rate = Q(3, 40) if year <= 2025 else Q(1, 20)
                    loan = allocation.get((name, year + 1), 0) * borrowing_rate
                    largest = max(largest, debit - ets_available - loan)
                balances[name] = ets_available - debit
                purchases[name] = largest
            paths[history, corner, form, pair] = balances, purchases
    return names, paths

def certificate(repo):
    names, paths = accounts(repo)
    if len(names) != 27 or len(paths) != 52:
        raise ValueError("Unexpected country or scenario count.")
    baseline = {n: max(0, min(b[n] for b, _ in paths.values())) for n in names}
    aggregate = max(sum(g.values()) - sum(baseline.values()) for _, g in paths.values())
    large = set("Austria Bulgaria Czechia Denmark France Greece Hungary Latvia Netherlands Poland Portugal Romania Slovakia Spain".split())
    small = {"Croatia", "Finland", "Slovenia"}
    if not large.isdisjoint(small):
        raise ValueError("The two country groups must be disjoint.")
    report = {}
    for variant in ("prefix", "terminal"):
        pieces = []
        other_group = small if variant == "prefix" else small - {"Croatia"}
        for group, edition in ((large, "2024"), (other_group, "2025")):
            b, g = paths[Q(1,20), Q(1,20), "absolute", (edition, "2025")]
            needs = g if variant == "prefix" else {n: max(0, -b[n]) for n in names}
            bound = sum(needs[n] - baseline[n] for n in group) - sum(b[n] for n in names if n not in group)
            pieces.append(bound)
        report[variant] = dict(parts=[str(v) for v in pieces], sum=str(sum(pieces)), Mt=float(sum(pieces)))
    if Q(report["prefix"]["sum"]) != Q("48.095771333") or Q(report["terminal"]["sum"]) != Q("47.272183413"):
        raise ValueError("The group bounds differ from the reported values.")
    report["aggregate"] = str(aggregate)
    report["excess"] = str(Q(report["prefix"]["sum"]) - aggregate)
    return report

if __name__ == "__main__":
    repo, out = map(Path, sys.argv[1:3])
    out.mkdir(exist_ok=True, parents=True)
    record = json.dumps(certificate(repo), indent=2)
    (out / "exact_two_path_cuts.json").write_text(record)
    print(record)
