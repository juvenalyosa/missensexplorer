# v2.6 Modes Validation (`--apply-vcep`, `--open-licence`, splicing safety)

Generated offline by `benchmarks/validate_v26_modes.py` on 2026-12-17T11:09:23+00:00 with MissensExplorer 2.5.0.

## 1. Executable ClinGen VCEP mode (`--apply-vcep`) on all 6,310 eRepo classifications (48 panels, 133 genes)

| Criterion | Evaluated | Generic pos / neg agreement | `--apply-vcep` pos / neg agreement |
|---|---|---|---|
| PP3 | 5,153 | 89.6% / 78.0% | **93.0% / 89.4%** |
| BP4 | 3,134 | 76.7% / 81.2% | **88.6% / 90.1%** |
| PM2 | 5,345 | 48.3% / 99.2% | **71.7% / 83.5%** |
| BA1 | 2,758 | 21.2% / 100.0% | **32.3% / 99.4%** |

| PP3/BP4 strength concordance (all 48 panels) | Generic v2.5 | `--apply-vcep` |
|---|---|---|
| Exact signed-point agreement (n = 5,656) | 23.6% | **78.3%** |
| Linear-weighted Cohen's kappa | 0.314 | **0.760** |
| Exact strength where panel met PP3 (n = 3,098) | 16.9% | **81.7%** |

Class shifts when replacing panel PP3/BP4 on 5,925 rebuilt classifications:
- Generic v2.5: `VUS -> LP` = 425, `VUS -> LB` = 309
- `--apply-vcep`: `VUS -> LP` = 65, `VUS -> LB` = 60

## 2. Commercial-safe open-licence mode (`--open-licence`: AlphaMissense CC BY 4.0 only, no REVEL/CADD/SpliceAI)

| Held-out ClinVar subset | Mode | AUC | Sensitivity | Specificity | Benign called damaging | Decisive accuracy |
|---|---|---|---|---|---|---|
| All (1,972) | Full model (academic) | 0.985 | 92.5% | 86.8% | 3.7% | 97.1% |
| All (1,972) | `--open-licence` (commercial-safe) | 0.964 | 82.4% | 88.2% | 5.5% | 92.7% |
| Rare < 0.1% (1,163) | Full model (academic) | 0.974 | 92.7% | 79.9% | 6.0% | 97.5% |
| Rare < 0.1% (1,163) | `--open-licence` (commercial-safe) | 0.953 | 82.7% | 84.9% | 8.5% | 91.2% |
| Evaluated >= 2024 (1,542) | Full model (academic) | 0.984 | 92.0% | 87.3% | 3.8% | 96.9% |
| Evaluated >= 2024 (1,542) | `--open-licence` (commercial-safe) | 0.962 | 80.7% | 89.7% | 5.3% | 92.3% |

- **ProteinGym DMS (61 proteins, 27,012 variants, mean Spearman):** Full model **0.462**, `--open-licence` (AlphaMissense) **0.453**, REVEL 0.419, MetaRNN 0.431.
- **ClinGen eRepo (P/LP vs B/LB AUC):** Full model **0.961**, `--open-licence` (AlphaMissense) **0.934**, REVEL 0.953.

## 3. Splicing-safety override on missense variants (`model_score <= 0.30` with `SpliceAI >= 0.2`)

- **Held-out ClinVar:** 19 variants protected from `Likely benign` (6 Pathogenic, 13 Benign); 9 elevated to `Likely splice-altering` (4 Pathogenic, 5 Benign).
- **ClinGen eRepo:** 36 variants protected from `Likely benign` ({'Uncertain Significance': 9, 'Pathogenic': 8, 'Benign': 7, 'Likely Pathogenic': 6, 'Likely Benign': 6}); 17 elevated to `Likely splice-altering` ({'Pathogenic': 7, 'Uncertain Significance': 4, 'Benign': 3, 'Likely Pathogenic': 2, 'Likely Benign': 1}).
