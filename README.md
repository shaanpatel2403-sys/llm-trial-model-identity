# Model identity and harms reporting in randomized trials of large language models in health care

Data and code for a cross-sectional meta-research study of 90 randomized trials of large language models in health care.

## Contents

| Path | Description |
|---|---|
| `data/trial_data.xlsx` | Extraction record, item scores (CONSORT 2010, CONSORT-AI, TRIPOD-LLM), risk of bias, model availability, registration timing, replicability and stability; see the `START_HERE` and `Codebook` sheets |
| `code/analysis.py` | Reproduces every number in the paper derived from the data |

## Reproduce

```
pip install -r requirements.txt
cd code
python analysis.py ../data/trial_data.xlsx
```

## Citation

Patel S, Nischal SA, Patel NK. Model identity and harms reporting in randomized trials of large language models in health care: a cross-sectional meta-research study of 90 trials. Manuscript under review.
