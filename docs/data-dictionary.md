# Numerical data dictionary

Country identifiers are the source's English EU27 names. `year` or `t` identifies an ESR emission account year, not a transaction date. Continuous model volumes are Mt CO2eq; one AEA is one tonne and 1 Mt equals 1,000,000 AEAs. Fields explicitly labeled as tonnes or allowances, including the whole-unit calculations, retain individual allowances. The Irish source reports kt CO2eq. The extraction code divides these values by 1,000 to obtain Mt CO2eq.

`A` denotes exact statutory domestic allocation, `E` emissions, `K` eligible domestic ETS cancellation use, `B` closing stock, `I` imports and `O` exports. A negative admissible closing stock represents next-year borrowing. `b` is optimistic terminal balance, `s=max(b,0)` potential surplus, `d=max(-b,0)` deficit, `G` maximum positive prefix import bound, and `g=G-d` the timing gap. `F` is a baseline gross-sale ceiling fixed at the smallest pathwise potential surplus; `U` is additional contingent sale authority. `q` is a fraction, not a percentage; `h` is additional Croatian authority in Mt. See SI S1–S6 for the complete model definitions.

Historical observations, preliminary 2025 estimates and conditional projections remain distinct. `WEM` denotes existing measures. `WAM` denotes additional measures, with the Commission's stated WEM fallback retained in its reference path. Empty national WEM entries represent unavailable annual levels and are never replaced by zero. An interval derived from a rounded 2030 endpoint is separate from a printed annual observation. The joint 52 cases cross two first-window histories with the same 26 continuations; they have no assigned probabilities.

`code/numerics.py` stores the binary64 scenario weights and fixes the summation order for LP dual and Farkas scalar products across processors.

## Included CSV input fields

Source definitions and table locators appear in `docs/sources.md` and `resources/source_provenance.csv`.

- `data/EEA_ESR_2026.csv`: `Year`; `Year 2`; `Year 3`; `Transport`; `Buildings`; `Agriculture`; `Industry and other`; `Waste`; `Effort sharing emissions`; `Projections "with existing measures", EU-27`; `Projections "with additional measures", EU-27`; `Effort sharing targets`.
- `data/IE_selected_source_cells.csv`: `scenario`; `year`; `value_kt`; `sheet`; `row`.
- `data/Swedish_contacts.csv`: `buyer`; `approached_country`; `documentation_year`; `interest_investigated`; `initial_negotiations`; `quantity_offered_mt`; `contracted_mt`; `locator`.
- `data/esr_all_vintages.csv`: `vintage`; `country`; `year`; `allocation_mt`; `emissions_mt`; `status`.
- `data/esr_country_metadata.csv`: `country`; `baseline2005_mt`; `ets_flex_total_mt`.
- `data/esr_country_year.csv`: `country`; `year`; `allocation_mt`; `emissions_mt`; `published_gap_mt`; `published_cumulative_mt`; `source`; `status`.
- `data/esr_country_year_exact_aea.csv`: `country`; `year`; `allocation_swd_rounded_mt`; `emissions_mt`; `published_gap_mt`; `published_cumulative_mt`; `source`; `status`; `allocation_tonnes`; `allocation_mt`; `allocation_source`; `exact_minus_swd_allocation_mt`.
- `data/land_source_check.csv`: `country`; `printed_mt`; `source`.
- `data/national_transcription.csv`: `country`; `scenario`; `year`; `Mt`; `locator`.
- `data/own_lru_bounds.csv`: `corner`; `country`; `preliminary_credits`; `first_period_statutory_half_cap`; `first_period_positive_raw_deficits`; `optimistic_eligible_ceiling`.
- `data/projection_discrepancies.csv`: `vintage`; `country`; `year`; `allocation_mt`; `emissions_mt_vintage`; `status_vintage`; `emissions_mt_2026`; `status_2026`; `difference_mt`; `relative_difference`; `horizon`.
- `data/wem_table11_audit.csv`: `country`; `WEM_pct`; `WAM_pct`; `base2005`; `em2030_table12`; `WAM_2030_nominal`; `WEM_2030_nominal`; `WEM_2030_lo`; `WEM_2030_hi`.
- `capacity/data/esr_country_year_exact_aea.csv`: `country`; `year`; `allocation_swd_rounded_mt`; `emissions_mt`; `published_gap_mt`; `published_cumulative_mt`; `source`; `status`; `allocation_tonnes`; `allocation_mt`; `allocation_source`; `exact_minus_swd_allocation_mt`.
- `capacity/data/projection_discrepancies.csv`: `vintage`; `country`; `year`; `allocation_mt`; `emissions_mt_vintage`; `status_vintage`; `emissions_mt_2026`; `status_2026`; `difference_mt`; `relative_difference`; `horizon`.
- `resources/data/Commission_ESR_2026.csv`: `country`; `year`; `allocation_mt`; `emissions_mt`; `published_gap_mt`; `published_cumulative_mt`; `source`; `status`.
- `resources/data/EEA_ESR_alternate.csv`: `Agriculture`; `Buildings`; `Effort sharing emissions`; `Effort sharing targets`; `Industry and other`; `Projections "with additional measures", EU-27`; `Projections "with existing measures", EU-27`; `Transport`; `Waste`; `Year`; `Year 2`; `Year 3`.
- `resources/data/EEA_ESR_current_2026.csv`: `Year`; `Year 2`; `Year 3`; `Transport`; `Buildings`; `Agriculture`; `Industry and other`; `Waste`; `Effort sharing emissions`; `Projections "with existing measures", EU-27`; `Projections "with additional measures", EU-27`; `Effort sharing targets`.

## Output records

The annual policy files identify scenario, country and year with balances and eligible flows. Bilateral tables retain seller, buyer and account; instrument tables retain issuing country, vintage, recipient and eventual use. Their reconciliation checks require annual balance, bilateral clearing, eligible original supply and stage-specific information equalities. Compressed CSV files are ordinary UTF-8 CSV inside gzip.

Optimization summaries report the objective, feasibility status, solver bound and gap when applicable. An infeasible status refers to the stated model. A Farkas certificate supplies nonnegative inequality multipliers with a negative weighted right-hand side. Whole-unit threshold records include the exact numerator and denominator and the available capacity immediately below the threshold. Rounding in the manuscript and workbook is for display; original precision remains in these numerical records.

Holder counts use the stated numerical tolerance. Several national allocations can attain the same minimum volume and holder count.

## Additional projection and rounding tests

`extensions/italy_ispra.csv` records the account year and Italian WM (WEM) and WAM projections in Mt CO₂eq. The additional calculations generate common interval bounds, compatible centers, authority minima and the exact country-group bounds. See `docs/results.md`.
