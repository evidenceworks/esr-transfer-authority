# Compliance timing and transfer authority under the EU Effort Sharing Regulation

How much transfer authority do EU member states need when annual compliance requirements and the timing of transfers differ? This repository provides the national accounts, model code and numerical evidence.

[Run in Google Colab](https://colab.research.google.com/github/evidenceworks/esr-transfer-authority/blob/main/notebooks/reproduce.ipynb)

Select **Runtime → Run all**. Quick checks resource bounds and numerical certificates. Core solves the annual models, verifies the exact holder bounds and compares 212 outputs with the reference calculations. The notebook downloads `esr-transfer-results.zip`. The [results index](docs/results.md) links the article, supplementary information and Data S1 to the numerical files.

For a local run, use Python 3.13.

```sh
python -m pip install -r requirements.txt
python code/run_reproduction.py --output ../esr-results
```

For the shorter checks, add `--quick-only`. To repeat the global mixed-integer searches, add `--exhaustive-holders`. The [additional calculations](docs/calculations.md) reproduce the sensitivity experiments.

[Data definitions](docs/data-dictionary.md) · [Sources](docs/sources.md) · [Code license](LICENSE) · [Data and documentation license](docs/license-materials.md) · [Third-party attribution](docs/third-party.md)
