"""Offline independent EU resource accounting from primary tables.

All arithmetic uses decimal source values. The additional ETS envelope permits
every eligible country to raise its 2028–2030 cancellation percentage to the
statutory maximum in the 2027 notification round. National revised totals are
rounded upward to whole tonnes to provide a conservative upper bound.
"""
from pathlib import Path
from decimal import Decimal, ROUND_CEILING
import argparse
import csv
import hashlib
import json
import re
from lxml import html

D = Decimal
MILLION = D(1000000)
ROOT = Path(__file__).resolve().parents[1]


def rows_of_table(table):
    return [[" ".join(cell.text_content().split()) for cell in row.xpath("./td|./th")]
            for row in table.xpath(".//tr")]


def table_rows(path):
    return [rows_of_table(t) for t in html.fromstring(path.read_bytes()).xpath("//table")]


def integer(text):
    return int(re.sub(r"\s+", "", text))


def percentage(text):
    return D(text.replace("%", "").strip().replace(",", ".")) / 100


def save_csv(path, records):
    if not records:
        raise ValueError("Empty result")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def read_eea(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    clean = lambda value: None if value in {"", "NULL"} else D(value.replace(",", ""))
    history = {int(r["Year"]): clean(r["Effort sharing emissions"]) for r in rows}
    wem_key = 'Projections "with existing measures", EU-27'
    wam_key = 'Projections "with additional measures", EU-27'
    projections = {int(r["Year 2"]): (clean(r[wem_key]), clean(r[wam_key]))
                   for r in rows if r["Year 2"] not in {"", "NULL"}}
    assert all(y in projections and all(x is not None for x in projections[y]) for y in range(2026, 2031))
    return history, projections


def run(data, output):
    output.mkdir(parents=True, exist_ok=True)
    allocation_tables = table_rows(data / "allocation_decision_2026.xhtml")
    bases_rows = next(t for t in allocation_tables if t and "Value for the 2005" in " ".join(t[0]))
    aea_rows = next(t for t in allocation_tables if t and "Adjusted value of the annual" in " ".join(t[0]))
    ets_rows = next(t for t in allocation_tables if t and t[0] == ["Member State", "Total quantity in tonnes of CO2 equivalent"])
    bases = {r[0].replace("The Netherlands", "Netherlands"): integer(r[1]) for r in bases_rows[1:]}
    aea = {r[0]: [integer(x) for x in r[1:]] for r in aea_rows[2:]}
    notified = {r[0]: integer(r[1]) for r in ets_rows[1:]}
    assert len(bases) == len(aea) == 27 and all(len(v) == 10 for v in aea.values()) and len(notified) == 9
    aea_total = D(sum(sum(v) for v in aea.values())) / MILLION
    ets_total = D(sum(notified.values())) / MILLION
    safety_target = D("0.6") * sum(bases.values()) / MILLION
    assert aea_total == D("18801.852539") and ets_total == D("64.542627")
    law_tables = table_rows(data / "effort_sharing_2023.xhtml")
    max_rows = next(t for t in law_tables if t and "Maximum percentage of 2005" in " ".join(t[0]))
    max_percentage = {r[0]: percentage(r[1]) for r in max_rows[1:] if len(r) == 2 and r[0] in notified}
    lru_rows = next(t for t in law_tables if t and "Maximum amount expressed in million" in " ".join(t[0]))
    lru = {r[0]: D(r[1].replace(",", ".")) for r in lru_rows[1:] if len(r) == 2 and r[0] in bases}
    # The consolidated legal table retains the spelling Czech Republic.
    for row in lru_rows[1:]:
        if len(row) == 2 and row[0] == "Czech Republic":
            lru["Czechia"] = D(row[1].replace(",", "."))
    assert len(lru) == 27 and sum(lru.values()) == D("261.98")
    declared_lru_max = D("262.2")
    assert any("262,2" in " ".join(row) for row in lru_rows)
    country_codes = {"BE": "Belgium", "AT": "Austria", "DK": "Denmark", "FI": "Finland", "IE": "Ireland",
                     "LU": "Luxembourg", "MT": "Malta", "NL": "Netherlands", "SE": "Sweden"}
    schedule_rows = next(t for t in table_rows(data / "notified_ets_percentages_2026.html") if any("1.89%" in row for row in t))
    schedule = {country_codes[r[0]]: [percentage(x) for x in r[1:11]]
                for r in schedule_rows[1:] if r[0] in country_codes}
    assert set(schedule) == set(notified) == set(max_percentage)
    for row in schedule_rows[1:]:
        if row[0] in country_codes:
            assert integer(row[-1]) == notified[country_codes[row[0]]]
    revision_records = []
    for country in sorted(notified):
        p = schedule[country]
        assert all(x <= max_percentage[country] for x in p)
        nominal_current = D(bases[country]) * sum(p)
        assert abs(nominal_current - notified[country]) < 1
        nominal_revised = D(bases[country]) * (sum(p[:7]) + 3 * max_percentage[country])
        revised_upper = max(notified[country], int(nominal_revised.to_integral_value(rounding=ROUND_CEILING)))
        revision_records.append({"country": country, "base_2005_tonnes": bases[country],
                                 "current_2028_2030_percent": p[7] * 100,
                                 "maximum_percent": max_percentage[country] * 100,
                                 "current_notified_total_tonnes": notified[country],
                                 "revised_nominal_total_tonnes": nominal_revised,
                                 "revised_upper_total_tonnes": revised_upper,
                                 "additional_upper_tonnes": revised_upper - notified[country]})
    revised_total_tonnes = min(100000000, sum(r["revised_upper_total_tonnes"] for r in revision_records))
    revision_extra = (D(revised_total_tonnes) - sum(notified.values())) / MILLION
    save_csv(output / "ets_2027_revision_upper_bounds.csv", revision_records)
    with (data / "Commission_ESR_2026.csv").open(newline="") as stream:
        ec_rows = list(csv.DictReader(stream))
    assert len(ec_rows) == 270
    ec = {y: sum(D(row["emissions_mt"]) for row in ec_rows if int(row["year"]) == y) for y in range(2021, 2031)}
    ec_past = sum(ec[y] for y in range(2021, 2026))
    assert ec_past == D("10198.1")
    histories = [("Commission_country_history", ec_past, D(27 * 5) * D("0.05"))]
    current_hist, current_proj = read_eea(data / "EEA_ESR_current_2026.csv")
    alternate_hist, alternate_proj = read_eea(data / "EEA_ESR_alternate.csv")
    assert set(range(2021, 2026)).issubset(current_hist) and 2025 not in alternate_hist
    histories.append(("EEA_current_history", sum(current_hist[y] for y in range(2021, 2026)), D(5) * D("0.5")))
    projections = [("current_2026", current_proj), ("alternate_suffixed_url", alternate_proj)]
    records = []
    for history_name, past, past_radius in histories:
        for edition, projection in projections:
            for scenario, pos in [("WEM", 0), ("WAM_fallback", 1)]:
                future = sum(projection[y][pos] for y in range(2026, 2031))
                margin = aea_total + ets_total - past - future
                radius = past_radius + D(5) * D("0.5")
                upper = margin + radius
                optimistic = upper + declared_lru_max + D(105)
                # Registry Article 59n ties reserve creation to the EU 2030
                # target. Use the favorable edge of the one-Mt display cell.
                legal_safety_upper = min(D(105), max(D(0), safety_target - (projection[2030][pos] - D("0.5"))))
                records.append({"history": history_name, "projection_edition": edition,
                                "scenario": scenario, "past_Mt": past, "future_Mt": future,
                                "AEA_Mt": aea_total, "notified_ETS_Mt": ets_total,
                                "margin_Mt": margin, "rounding_radius_Mt": radius,
                                "favorable_margin_Mt": upper,
                                "with_full_printed_LRU_and_safety_Mt": optimistic,
                                "max_extra_ETS_2027_revision_Mt": revision_extra,
                                "with_revised_ETS_full_LRU_and_safety_Mt": optimistic + revision_extra,
                                "safety_reserve_target_2030_Mt": safety_target,
                                "path_2030_favorable_emissions_Mt": projection[2030][pos] - D("0.5"),
                                "safety_reserve_upper_on_path_Mt": legal_safety_upper,
                                "with_revised_ETS_full_LRU_legal_safety_Mt": upper + declared_lru_max + revision_extra + legal_safety_upper})
    save_csv(output / "eea_resource_envelopes.csv", records)
    annual = []
    for y in range(2021, 2031):
        annual.append({"year": y, "Commission_reference_Mt": ec[y],
                       "EEA_current_history_Mt": current_hist.get(y),
                       "EEA_current_WEM_Mt": current_proj.get(y, (None, None))[0],
                       "EEA_current_WAM_Mt": current_proj.get(y, (None, None))[1],
                       "EEA_alternate_history_Mt": alternate_hist.get(y),
                       "EEA_alternate_WEM_Mt": alternate_proj.get(y, (None, None))[0],
                       "EEA_alternate_WAM_Mt": alternate_proj.get(y, (None, None))[1]})
    save_csv(output / "eea_source_comparison.csv", annual)
    save_csv(output / "legal_allocations_independent.csv",
             [{"country": c, "year": 2021 + k, "allocation_tonnes": v} for c in sorted(aea) for k, v in enumerate(aea[c])])
    assert sum(current_proj[y][0] for y in range(2026, 2031)) == D(9066)
    assert sum(alternate_proj[y][0] for y in range(2026, 2031)) == D(9124)
    main = next(r for r in records if r["history"] == "Commission_country_history" and r["projection_edition"] == "current_2026" and r["scenario"] == "WEM")
    assert main["margin_Mt"] == D("-397.704834")
    assert main["favorable_margin_Mt"] == D("-388.454834")
    assert main["with_full_printed_LRU_and_safety_Mt"] == D("-21.254834")
    assert main["with_revised_ETS_full_LRU_and_safety_Mt"] < 0
    result = {"input_hashes": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(data.iterdir()) if p.is_file()},
              "exact_aea_tonnes": int(aea_total * MILLION), "exact_notified_ets_tonnes": int(ets_total * MILLION),
              "revised_ets_upper_tonnes": revised_total_tonnes, "max_revision_extra_tonnes": int(revision_extra * MILLION),
              "national_lru_sum_Mt": str(sum(lru.values())), "printed_lru_max_Mt": str(declared_lru_max),
              "main_WEM": {k: str(v) if isinstance(v, D) else v for k, v in main.items()},
              "current_vs_alternate_WEM_difference_Mt": "58",
              "checks": "All stated arithmetic, dimensional and input-structure assertions passed"}
    (output / "resource_envelope_checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "input_hashes"}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", type=Path, default=ROOT / "data")
    parser.add_argument("--output", type=Path, default=ROOT / "outputs")
    args = parser.parse_args()
    run(args.data, args.output)
