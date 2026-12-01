# Results by table and figure

Open `results_summary.json` in the downloaded archive for the principal estimates, software versions and commit. The paths in the first table start at the root of the full results archive.

| Article or Supplementary Information | Data S1 sheet | Result file |
|---|---|---|
| Table 2, Figure 1 and Tables S4–S5. Croatian import requirements and the seller threshold | National, Accounts, Frontier | `baseline/national_prefix.csv.gz`, `baseline/scenario_metrics.csv`, `baseline/integer_thresholds.csv` |
| Table 3 and Table S6. Contract designs and common orders | Contracts, Sensitivity | `baseline/settlement_results.csv`, `baseline/alternative_results.csv`, `baseline/contract_volume_certificate.csv`, `baseline/joint_information/joint_result.csv` |
| Figure 2 and Tables S7–S8. Minimum authority, holder counts and the five-holder premium | Authority | `capacity/binding_country_capacity.csv`, `capacity/minimum_menu.csv`, `frontier/5/menu.csv`, `frontier/volume_frontier.csv`, `holder_certificate/rational_certificate.json` |
| Section S6. Annual settlement for the two optimal policies | Authority | `five_country_checks/summary.json`, `six_country_checks/summary.json` |
| Table S8a. Verified certificates at persistence 0.30 and 0.41 and precision half-widths 0.025 Mt and zero | Authority | `certified_sensitivities.json`. At the two narrower widths, four holders attain the volume bound. The minimum count remains open. |
| Table 4 and Tables S9–S10. EU27 resources and external export bounds | EU resources, ETS capacity | `resources/resource_envelope_checks.json`, `resources/eea_resource_envelopes.csv`, `resources/ets_2027_revision_upper_bounds.csv`, `external_resources/external_inputs_and_bounds.csv` |
| Tables S11–S12 and Figure S1. Original national projection coverage and the Croatian timing gap | Coverage, Sensitivity | `baseline/country_coverage.csv`, `baseline/national_switch_results.csv`, `baseline/HR_WEM_box_vertices.csv` |
| Tables S13–S14. Land debits, the German recombination and the chronological forecast test | | `adverse/land_retest.csv`, `adverse/germany_recombination.csv`, `adverse/time_ordered_forecast.csv` |

The repository also contains the source evidence for the institutional sequence (Table 1 and Tables S1–S2) in `docs/sources.md` and `resources/source_provenance.csv`. The preliminary land quantities in Table S13 appear in `data/land_source_check.csv`. `data/projection_discrepancies.csv` contains the observations behind Table S3 and the Discrepancies sheet. `capacity/reference/selected_authorities.csv` gives the country allocations in Figure 2, Table S7 and the Authority sheet. Core holds these allocations fixed and solves for annual flows that attain the exact lower bounds. Other optimal solutions may have different flows. The optional mixed-integer searches may also return different allocations. The Accounts sheet allows immediate use of the notified ETS ceiling. The annual model applies a dated availability schedule.

## Additional calculations

Run the commands in the repository's `docs/calculations.md` to obtain the files below. Each path starts in the parent of the repository when the documented output directories are used.

| Question | Result files |
|---|---|
| Table S8a. Persistence 0.35 with recalculated or fixed ceilings, and precision half-width 0.04 Mt | `retention/2/result.json`, `fixed-floor/3/result.json`, `precision/4/result.json`. The adjacent directories for one fewer holder contain the infeasibility results. |
| Table S8a. Annual solutions, dual bounds and higher persistence | `external-and-france/lambda03_one_holder.json`, `duals/lambda_03.json`, `duals/lambda_041.json`, `prefix-screen/persistence_grid.csv`, `retention50/result.json` |
| Section S6. Precision witnesses and the terminal versus dated group screens | `half-precision/result.json`, `central-precision/result.json`, `terminal-screen/subset_screen.csv`, `prefix-screen/subset_screen.csv` |
| Section S6. Transfer routes, banking and history-dependent orders | `route/5/result.json`, `banking/5/result.json`, `history-orders/5/result.json`. Each experiment also reports the four-holder result. |
| Section S7 and EU resources. EU27 existing measures with external additional measures | `external-and-france/external_resource_envelope.json`, `external-and-france/ESA_NO_IS_envelope.csv` |
| Sections S2, S6 and S8. Common rounding intervals, compatible centers and Italian WEM paths | `precision-and-italy/display_intervals.csv`, `precision-and-italy/results.json`, `precision-and-italy/three_holder_screen.csv`, `precision-and-italy/authority_allocations.csv` |
| Section S6. Exact group bounds at retention 0.41 | `group-bounds/exact_two_path_cuts.json` |

The updated coverage includes five additional Italian annual values and replaces one derived endpoint: 20 fallback values, 12 separate national annual values, 19 derived endpoints and 84 unidentified annual levels.
