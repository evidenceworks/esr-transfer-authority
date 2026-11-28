# Compliance timing and transfer authority under the EU Effort Sharing Regulation

How much transfer authority do EU member states need when annual compliance requirements and the timing of transfers differ? This repository provides the national accounts, model code and numerical evidence.

[Run in Google Colab](https://colab.research.google.com/github/evidenceworks/esr-transfer-authority/blob/main/notebooks/reproduce.ipynb)

Select **Runtime → Run all**. Quick checks resource bounds and numerical certificates. Core solves the annual models and compares 212 outputs with the reference calculations. The notebook downloads `esr-transfer-results.zip`. The [results index](RESULTS.md) identifies the files behind the article, Supplementary Information and Data S1.

For a local run, use Python 3.12.

```sh
python -m pip install -r requirements.txt
python run_reproduction.py --output ../esr-results
```

Use `--quick-only` to run the shorter checks. The [additional calculations](ADDITIONAL_CALCULATIONS.md) reproduce the sensitivity experiments.

[Data definitions](DATA_DICTIONARY.md) · [Sources](SOURCE_NOTES.md) · [Code license](LICENSE) · [Data and documentation license](LICENSE-MATERIALS.md) · [Third-party attribution](third-party.md)
