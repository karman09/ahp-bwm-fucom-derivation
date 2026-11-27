<h1 align="center">Deriving BWM and FUCOM Weights from AHP Pairwise Comparison Matrices</h1>

<p align="center">
  <a href="https://colab.research.google.com/drive/1bsSZmKwYyefWrrtoUGqPQgp20YTmWqC-?usp=sharing"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"></a>
</p>

<p align="center">
Code and data accompanying the article <i>Deriving Best-Worst and Full Consistency Method Weights from Analytic Hierarchy Process Matrices: Analytical Properties and Decision-Level Robustness</i>.
</p>

---

## Table of contents

- [Overview](#overview)
- [Framework](#framework)
- [Main findings](#main-findings)
- [Quick start](#quick-start)
- [Repository structure](#repository-structure)
- [Published cases](#published-cases)
- [Reproducibility](#reproducibility)
- [References](#references)
- [Citation](#citation)
- [License](#license)

## Overview

Applied multi-criteria decision-making (MCDM) studies often report criteria weights from the **Analytic
Hierarchy Process (AHP)**, the **Best-Worst Method (BWM)** and the **Full Consistency Method (FUCOM)** for the
same problem, typically by asking the same experts to complete separate questionnaires. Yet the inputs of BWM
and FUCOM are subsets of a complete AHP pairwise comparison matrix: BWM uses the row of the best criterion and
the column of the worst criterion, and FUCOM can be fed with the comparisons of the best criterion with all
others.

This repository implements a framework that derives BWM and FUCOM weights directly from an existing AHP matrix
and evaluates the derivation analytically, on published data and by simulation. It enables analysts to

- run an **internal sensitivity check** on an AHP-based decision without additional elicitation, i.e. test whether
  the recommended alternative changes when only the best row and the worst column of the matrix are retained,
- **locate inconsistency** in the judgements involving the best and worst criteria, and
- **re-analyse and audit** published AHP-based weightings.

The framework is not proposed as a substitute for BWM or FUCOM when elicitation starts from scratch: the extracted
models use only 2*n* − 3 (BWM) and *n* − 1 (FUCOM) of the *n*(*n* − 1)/2 judgements of the AHP matrix.

## Framework

```mermaid
flowchart LR
    A["1 · AHP matrix<br/>validation"] --> B["2 · AHP priorities<br/>and CR"]
    B --> C["3 · Best (B) and<br/>worst (W) criteria"]
    C --> D["4a · BWM<br/>row B, column W<br/>linear / non-linear"]
    C --> E["4b · FUCOM<br/>row B<br/>closed form"]
    D --> F["5 · Comparison with<br/>reported weights"]
    E --> F
    B --> F
```

| Step | Description |
|---|---|
| 1 | Check positivity and reciprocity of the published matrix |
| 2 | Principal-eigenvector weights and consistency ratio (Saaty, 1990) |
| 3 | B = criterion with the largest AHP weight, W = criterion with the smallest (ties: lowest index) |
| 4a | Best-to-Others = row B, Others-to-Worst = column W; linear (Rezaei, 2016) and non-linear (Rezaei, 2015) BWM |
| 4b | FUCOM ranking and comparative priorities from row B (Pamučar et al., 2018); closed-form solution *w*<sub>j</sub> = (1/*a*<sub>Bj</sub>) / Σ<sub>i</sub>(1/*a*<sub>Bi</sub>) |
| 5 | Pearson r, Spearman ρ, WS coefficient, MAE and maximum absolute deviation |

## Main findings

| Analysis | Result |
|---|---|
| Analytical properties | The extracted FUCOM model is always fully consistent (χ\* = 0) and reduces to the normalised reciprocals of the best-row entries. The extracted BWM model is fully consistent if and only if the best row and worst column satisfy multiplicative transitivity. The FUCOM solution is feasible for the BWM model and therefore gives an a priori upper bound on the optimal BWM deviation. |
| Seven published cases | Derived weights agree with separately elicited weights (mean Pearson r: BWM 0.952, FUCOM 0.976; 0.940 and 0.970 excluding the fully consistent Case 1). The derived weights deviate from the separately elicited ones by an amount of the same order as the plain AHP weights (mean MAE 0.0295 vs. 0.0242, Case 1 excluded). Divergences are traced to different input judgements, the BWM model variant and the comparisons not used by the extracted models. |
| Monte Carlo simulation (18,000 matrices) | Reliable for AHP CR < 0.05 (median r ≥ 0.98 with the AHP weights), generally adequate up to 0.10, less reliable beyond. |
| Decision level (CR < 0.10) | The derived weights select the same best alternative as the AHP weights in 90.2% (BWM) and 87.1% (FUCOM) of simulated decisions, at a mean value loss of 0.55% and 0.68% (AHP: 0.27%). For initial score margins above 0.10, the rate exceeds 99.7%. |
| Input-based consistency | Vectors extracted from acceptable AHP matrices (CR < 0.10) exceed the BWM thresholds of Liang et al. (2020) in 42.1% of cases; reference values for extracted vectors (median 0.25, 90th percentile 0.875 over all *n*) are provided in the article. |

## Quick start

### Google Colab (no installation)

Open the notebook and select **Runtime → Run all**:

**https://colab.research.google.com/drive/1bsSZmKwYyefWrrtoUGqPQgp20YTmWqC-?usp=sharing**

The notebook reproduces every table, figure and inline statistic of the article and bundles the generated
files for download in its last cell. It takes about 2–5 minutes.

### Local installation

Requires Python ≥ 3.9.

```bash
git clone https://github.com/karman09/ahp-bwm-fucom-derivation.git
cd ahp-bwm-fucom-derivation
pip install -r requirements.txt

python bwm_fucom_derivation.py      # published cases (about 10 seconds)
python robustness_analyses.py       # robustness analyses, Monte Carlo simulation, supplementary tables
```

## Repository structure

```text
ahp-bwm-fucom-derivation/
├── bwm_fucom_derivation.py   # MCDM_Extractor class, case data, agreement measures, Tables 1–5 and A.8, Figs. 1–3,
│                             # additional checks (Table A.10, Tables 3 and 5 summaries, Cases 1, 3 and 6)
├── robustness_analyses.py    # Input-based CR and Proposition 3 bounds, sensitivity to B and W (Table A.9),
│                             # Monte Carlo simulation and decision analysis (Tables 6–9), verification of inline
│                             # statistics, Fig. 4, supplementary tables (A.10, B.1–B.7)
├── Deriving_BWM_and_FUCOM_Weights_from_AHP_Matrices.ipynb   # Self-contained notebook (Colab) with both analyses
├── requirements.txt          # numpy, scipy, pandas, matplotlib, openpyxl
├── LICENSE
└── README.md
```

**Outputs** (written to the working directory):

| File | Content |
|---|---|
| `BWM_FUCOM_Derivation_Report.xlsx` | `Summary`, `Manuscript_Tables` (Tables 1–5, A.8) and one sheet per case (`Case 1` – `Case 7`; Tables A.1–A.7) |
| `Robustness_Report.xlsx` | `InputCR`, `BW_Sensitivity`, `Simulation_Summary`, `Simulation_Table7`, `Simulation_Table8`, `Simulation_Decision`, `Simulation_Boundary`, `Verification_Checks`, `Simulation_Raw`, `Simulation_Ties` |
| `Supplementary_Report.xlsx` | `Table3_Summary`, `Table5_Counts`, `Table_A10`, `Case1_Check`, `Case3_Experts`, `Case6_MARCOS`, `Published_vs_P90`, `Table_B1` – `Table_B7` |
| `Figure_1` – `Figure_3`, `figure_simulation` | Manuscript figures (SVG, PDF, PNG; TIFF for Figures 1–3); `figure_simulation` is Figure 4 |
| `figure_case1.png` – `figure_case7.png` | Diagnostic figure for each case |

Note: formula cells in `BWM_FUCOM_Derivation_Report.xlsx` (Pearson r, absolute differences) are
calculated when the workbook is opened in Excel or LibreOffice; viewers that do not recalculate may show them as empty.
Boolean results are written as `Yes`/`No` so that the workbooks read the same in every spreadsheet locale.

## Published cases

All matrices and reported weights were transcribed from the tables of the source studies and checked cell by
cell. Numbers in brackets refer to the [References](#references) below. CR is the AHP consistency ratio recomputed
from the matrix as used.

| Case | Application | n | Reported methods | Source tables | CR | Source |
|:---:|---|:---:|---|---|:---:|:---:|
| 1 | Resource allocation in cloud computing | 8 | AHP, BWM, FUCOM | Tables 4, 6 (Example 3) | 0.000 | [1], [2] |
| 2 | Car purchase | 5 | AHP, BWM, FUCOM | Tables 7, 9 (Example 4) | 0.028 | [1], [3] |
| 3 | Smart-city components | 6 | AHP, BWM, FUCOM | Tables 8, 10, 13, 15 | 0.009 | [4] |
| 4 | Beekeeping land suitability, Mardin (Türkiye) | 9 | AHP, FUCOM | Tables 4, 5 | 0.048 | [5] |
| 5 | Ranking of Libyan airlines | 5 | AHP, FUCOM | Tables 1, 2, 3 | 0.010 | [6] |
| 6 | Wind-farm site selection, Libya | 6 | AHP, BWM | Tables 2, 3, 4, 6 | 0.025 | [7] |
| 7 | Flash-flood susceptibility, Ibar basin (Montenegro) | 6 | AHP, BWM | Tables 6, 7 | 0.062 | [8] |

**Data notes**

- **General.** Matrices are used as published. Reciprocals of Saaty-scale integers printed in rounded form in the
  sources (e.g. 0.333, 0.143) are entered as exact fractions (1/3, 1/7).
- **Case 1.** The source prints a₂₃ = 4 and a₃₂ = 1/4, a transposition that yields CR = 0.105 and does not
  reproduce the reported AHP weights (r = 0.918); the entries are used as a₂₃ = 1/4 and a₃₂ = 4. After the
  correction the matrix is fully consistent (CR = 0.000).
- **Case 2.** The reported BWM and FUCOM weights derive from the Best-to-Others vector (2, 1, 4, 2, 8) of
  Rezaei (2016), not from the AHP matrix.
- **Case 3.** The reported BWM and FUCOM weights are the arithmetic means of the three experts' weights. The group
  matrix is used as published (both triangles rounded to two decimals). Solving the experts' own vectors shows
  that only the linear BWM model reproduces the deviations reported by the source (0.071, 0.071, 0.091).
- **Cases 4 and 5.** The sources report their FUCOM priorities directly; these differ from the best rows of the
  AHP matrices. In Case 5 the AHP weights of the source's Table 3 are used.
- **Case 6.** The AHP matrix is the unweighted element-wise geometric mean of the four experts' matrices; the BWM
  weights are compared using the non-linear model stated in the source. The MARCOS ranking of the five sites is
  the same under the source weights and under the recomputed and derived weight vectors.
- **Case 7.** The source elicited its BWM inputs separately from the AHP matrix.

## Reproducibility

- The Monte Carlo simulation uses fixed random seeds: `SEED = 2026` for the AHP matrices, `SEED_DM = 7` and
  `SEED_DM_MULTI = 70` for the decision matrices. The decision matrices are drawn from separate random streams,
  so the simulated AHP matrices do not depend on the decision analysis. All values reported in the article are
  reproduced exactly.
- The simulation (6 × 6 × 500 = 18,000 matrices: *n* = 4–9, six perturbation levels, 500 matrices each) takes
  about two minutes on a standard machine or in Colab.
- Comparisons in which two quantities coincide in exact arithmetic (e.g. when the extracted BWM and FUCOM weights
  are identical) are evaluated with a tolerance (`TOL_TIE = 1e-9`), so that results do not depend on
  floating-point noise.
- `robustness_analyses.py` loads the extractor, the case data and the additional checks from
  `bwm_fucom_derivation.py`; both files must be in the same folder. The figures and the Excel report of the main
  script are not regenerated. `Supplementary_Report.xlsx` is written by `robustness_analyses.py`.
- Linear programmes are solved with the HiGHS solver through `scipy.optimize.linprog` (SciPy ≥ 1.9); the non-linear
  BWM is solved exactly by bisection on ξ; the FUCOM model is additionally solved numerically (SLSQP) to confirm
  the closed-form solution. In the robustness analyses the FUCOM weights are computed from the closed form.

## References

**Source studies**

1. Pamučar D, Stević Ž, Sremac S. A new model for determining weight coefficients of criteria in MCDM models: Full Consistency Method (FUCOM). *Symmetry* 2018;10(9):393. https://doi.org/10.3390/sym10090393
2. Ergu D, Kou G, Peng Y, Shi Y, Shi Y. The analytic hierarchy process: task scheduling and resource allocation in cloud computing environment. *The Journal of Supercomputing* 2013;64(3):835–48. https://doi.org/10.1007/s11227-011-0625-1
3. Rezaei J. Best-worst multi-criteria decision-making method: some properties and a linear model. *Omega* 2016;64:126–30. https://doi.org/10.1016/j.omega.2015.12.001
4. Ekin E, Sarul LS. Investigation of smart city components by AHP-BWM-FUCOM and DEMATEL methods. *Alphanumeric Journal* 2022;10(2):197–222. https://doi.org/10.17093/alphanumeric.1210018
5. Mercan Ç, Acıbuca V. Utilizing FUCOM and AHP methods to identify the optimal beekeeping lands: a case study from Mardin, Türkiye. *PLOS One* 2025;20(11):e0335784. https://doi.org/10.1371/journal.pone.0335784
6. Badi I, Abdulshahed A. Ranking the Libyan airlines by using Full Consistency Method (FUCOM) and Analytical Hierarchy Process (AHP). *Operational Research in Engineering Sciences: Theory and Applications* 2019;2(1):1–14. https://doi.org/10.31181/oresta1901001b
7. Badi I, Pamučar D, Stević Ž, Muhammad LJ. Wind farm site selection using BWM-AHP-MARCOS method: a case study of Libya. *Scientific African* 2023;19:e01511. https://doi.org/10.1016/j.sciaf.2022.e01511
8. Vujović F, Valjarević A, Durlević U, Morar C, Grama V, Spalević V, et al. A comparison of the AHP and BWM models for the flash flood susceptibility assessment: a case study of the Ibar River Basin in Montenegro. *Water* 2025;17(6):844. https://doi.org/10.3390/w17060844

**Methods**

9. Saaty TL. How to make a decision: the analytic hierarchy process. *European Journal of Operational Research* 1990;48(1):9–26. https://doi.org/10.1016/0377-2217(90)90057-I
10. Rezaei J. Best-worst multi-criteria decision-making method. *Omega* 2015;53:49–57. https://doi.org/10.1016/j.omega.2014.11.009
11. Liang F, Brunelli M, Rezaei J. Consistency issues in the best worst method: measurements and thresholds. *Omega* 2020;96:102175. https://doi.org/10.1016/j.omega.2019.102175
12. Sałabun W, Urbaniak K. A new coefficient of rankings similarity in decision-making problems. In: International Conference on Computational Science. Cham: Springer; 2020. p. 632–45. https://doi.org/10.1007/978-3-030-50417-5_47

## Citation

If you use this code, please cite the article and the archived software:

```bibtex
@unpublished{deriving_bwm_fucom_2026,
  title   = {Deriving Best-Worst and Full Consistency Method Weights from Analytic Hierarchy Process Matrices: Analytical Properties and Decision-Level Robustness},
  author  = {Anonymous},
  year    = {2026},
  note    = {Manuscript under review}
}

@software{deriving_bwm_fucom_code_2026,
  title   = {Code for "Deriving Best-Worst and Full Consistency Method Weights from Analytic Hierarchy Process Matrices"},
  author  = {Anonymous},
  year    = {2026},
  version = {1.0},
  doi     = {10.5281/zenodo.<id>},
  url     = {https://github.com/karman09/ahp-bwm-fucom-derivation}
}
```

## License

Released under the [MIT License](LICENSE).
