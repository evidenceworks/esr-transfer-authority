# Third-party material and attribution

## European Commission and EUR-Lex

The numerical tables transcribed from the 2023–2026 climate-action staff working documents and the included EU legal material are attributed to the European Commission and the European Union. Reuse is subject to their applicable notices: https://commission.europa.eu/legal-notice_en and https://eur-lex.europa.eu/content/legal-notice/legal-notice.html?locale=en. Commission-owned material generally follows CC BY 4.0 unless a specific notice provides otherwise. Consolidated legal texts assist documentation; the authentic instruments are the Official Journal texts. Exact decision numbers, table locators and dates appear in `SOURCE_NOTES.md`, the SI and `resources/source_provenance.csv`.

The source transcriptions preserve the publication's displayed precision. Statutory allocation quantities and notified cancellation totals retain individual tonnes. The model's derived quantities, scenario transformations and additional legal resource bounds are identified separately from the source observations.

## European Environment Agency

The aggregate ESR CSV series are attributed to the European Environment Agency under its CC BY 4.0 reuse terms: https://www.eea.europa.eu/en/legal-notice. The current and alternative series remain separate, with their original column definitions and official locators. The main series is from November 2026. The date of the alternate edition remains unresolved.

## National sources

The Irish EPA extract contains twelve factual numerical cells used in this study. `data/IE_source_extraction.json` identifies the original workbook, its checksum, sheet names and rows. Croatian and Polish source tables supply only the reported milestone quantities and source locators required for the sensitivity analyses; interpolated intermediate values are labeled as assumptions. The Swedish annual report supplies the factual identification of two countries with which initial negotiations were reported; the source locator appears in `SOURCE_NOTES.md`.

Third-party publications retain their own licenses.

## Iceland and Norway

The Iceland and Norway series transcribe public numerical facts from EFTA Surveillance Authority Decision 204/21/COL, Annexes I–III and the ESA Climate Progress Report 2026, Tables 2–4. The land ceilings follow EEA Joint Committee Decision 269/2019. The calculations distinguish additional-measures projections from existing-measures endpoints.

## Software

NumPy, pandas, SciPy and lxml are installed from their own distributions under their respective licenses. SciPy supplies the HiGHS optimization interface.
