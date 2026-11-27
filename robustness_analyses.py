# -*- coding: utf-8 -*-
"""
Robustness analyses for the derivation of BWM and FUCOM weights from AHP matrices.

Companion code to the article
  Deriving Best-Worst and Full Consistency Method
  Weights from Analytic Hierarchy Process Matrices: Analytical Properties and Decision-Level
  Robustness.

The MCDM_Extractor class, the agreement measures, the seven published cases and the additional
checks of Section 5 are loaded from bwm_fucom_derivation.py (both files must be in the same
folder). Only the definitions and the cheap checks are executed; the figures and the Excel
report of the main script are not regenerated.

Analyses
  A. Input-based consistency ratio (Liang, Brunelli & Rezaei, 2020) of the extracted
     Best-to-Others / Others-to-Worst vectors, thresholds of Table 3 of that study, and the
     upper bounds of Proposition 3.
  B. Sensitivity to the choice of the best and worst criteria (Table A.9).
  C. Monte Carlo simulation: random AHP matrices with known generating weights are perturbed,
     rounded to the Saaty scale and processed by the extraction; the derived BWM (linear) and
     FUCOM (closed form, Eq. 8) weights are compared with the AHP and the generating weights.
  D. Decision analysis on the simulated matrices: simple additive weighting on random decision
     matrices (Tables 7-9).
  E. Verification of the inline statistics reported in Sections 3.5 and 4.1-4.7.

Reproducibility
  The AHP matrices are generated with seed SEED; the decision matrices use the independent
  seeds SEED_DM and SEED_DM_MULTI, so analyses A-C do not depend on D. Comparisons in which
  two quantities coincide in exact arithmetic use the tolerance TOL_TIE.

Outputs (written to the working directory)
  Console report; figure_simulation (.svg, .pdf, .png); Robustness_Report.xlsx;
  Supplementary_Report.xlsx.

Usage
  python robustness_analyses.py        (runs in a few minutes)
"""
import os
import io
import contextlib
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import rankdata, spearmanr

# --------------------------------------------------------------------------- #
# Load the extractor, the agreement measures, the cases and the Section 5 checks
# from the main script (or reuse them when the main script has just been run in
# the same interpreter).
# --------------------------------------------------------------------------- #
MAIN_SCRIPT = "bwm_fucom_derivation.py"
DEFS_END = "# --- end of definitions: the extractor, the agreement measures and the case data are above ---"
CHECKS_START = "# --- additional checks (Section 5) ---"
_NEEDED = ("MCDM_Extractor", "all_metrics", "EXAMPLES", "df_a10", "df_t3_summary", "df_t5_counts",
           "df_case1_check", "df_case3_experts", "df_marcos")

if not all(k in globals() for k in _NEEDED):
    if not os.path.exists(MAIN_SCRIPT):
        raise FileNotFoundError(
            f"'{MAIN_SCRIPT}' not found. Place it in the working directory next to this script.")
    with open(MAIN_SCRIPT, encoding="utf-8") as fh:
        _src = fh.read()
    _defs, _rest = _src.split(DEFS_END)
    _checks = _rest.split(CHECKS_START)[1]
    _ns = {"__name__": "main_part"}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(_defs, MAIN_SCRIPT, "exec"), _ns)
        exec(compile(_checks, MAIN_SCRIPT, "exec"), _ns)
    globals().update({k: _ns[k] for k in _NEEDED})


# ============================================================================== #
# 6.1 CONFIGURATION
# ============================================================================== #
# Degenerate samples (e.g. constant weight vectors) can raise numerical warnings that are
# handled explicitly in the code (see safe_r); other warnings remain visible.
warnings.filterwarnings("ignore", category=RuntimeWarning)

SEED = 2026
SEED_DM = 7                                   # separate stream for the decision matrices (Tables 7 and 9)
SEED_DM_MULTI = 70                            # independent stream for 20-draw P90 diagnostic check
N_DM_MULTI = 20                               # decision matrices per AHP matrix for sampling check
N_REP = 500                                   # matrices per (n, sigma) cell
N_VALUES = [4, 5, 6, 7, 8, 9]
SIGMAS = [0.05, 0.15, 0.25, 0.35, 0.50, 0.70]  # s.d. of the log-normal perturbation
CR_BINS = [(0.00, 0.05), (0.05, 0.10), (0.10, 0.20), (0.20, np.inf)]
CR_LABELS = ["< 0.05", "0.05–0.10", "0.10–0.20", "≥ 0.20"]
N_ALT = 8                                     # alternatives in the random decision matrix
MARGIN_BINS = [0.00, 0.02, 0.05, 0.10, np.inf]
MARGIN_LABELS = ["0.00–0.02", "0.02–0.05", "0.05–0.10", "> 0.10"]
TOL_TIE = 1e-9                                # tolerance for treating two agreement measures as equal


# ============================================================================== #
# 6.2 INPUT-BASED CONSISTENCY RATIO AND PROPOSITION 3 BOUNDS (analysis A)
# ============================================================================== #
# Thresholds (Liang et al., 2020, Table 3): rows = scale a_BW (3..9), columns = n (3..9).
CRI_THRESHOLDS = {
    3: [0.1667, 0.1667, 0.1667, 0.1667, 0.1667, 0.1667, 0.1667],
    4: [0.1121, 0.1529, 0.1898, 0.2206, 0.2527, 0.2577, 0.2683],
    5: [0.1354, 0.1994, 0.2306, 0.2546, 0.2716, 0.2844, 0.2960],
    6: [0.1330, 0.1990, 0.2643, 0.3044, 0.3144, 0.3221, 0.3262],
    7: [0.1294, 0.2457, 0.2819, 0.3029, 0.3144, 0.3251, 0.3403],
    8: [0.1309, 0.2521, 0.2958, 0.3154, 0.3408, 0.3620, 0.3657],
    9: [0.1359, 0.2681, 0.3062, 0.3337, 0.3517, 0.3620, 0.3662],
}


def input_based_cr(bo, ow, b_idx, w_idx):
    """CR^I = max_j |a_Bj a_jW - a_BW| / (a_BW (a_BW - 1)) as in Eq. (9).
    Returns 0.0 when a_BW = 1 (special-case convention of Liang et al., 2020)
    and NaN when a_BW < 1 (where the denominator is negative)."""
    a_bw = bo[w_idx]
    if a_bw < 1.0 - 1e-9:
        return np.nan
    if abs(a_bw - 1.0) <= 1e-9:
        return 0.0
    return float(np.max(np.abs(bo * ow - a_bw)) / (a_bw * (a_bw - 1.0)))


def cri_threshold(a_bw, n):
    """Threshold for the scale ceil(a_BW) (non-integer a_BW arise from aggregated matrices)."""
    scale = int(np.ceil(a_bw - 1e-9))
    if scale < 3 or not 3 <= n <= 9:
        return np.nan
    return CRI_THRESHOLDS[min(scale, 9)][n - 3]


def prop3_bounds(bo, ow, a_bw, cri):
    """Compute Proposition 3 upper bounds from extracted vectors:
      xi_F      = max_j |a_BW - a_Bj a_jW| / (a_Bj a_BW S)
      xi_NL_ub  = max_j |a_BW - a_Bj a_jW| / a_Bj
      cri_ub    = (a_BW - 1) CR^I / S  (valid when a_Bj >= 1 for all j and a_BW > 1)."""
    S = float(np.sum(1.0 / bo))
    d = np.abs(a_bw - bo * ow)
    xi_F = float(np.max(d / (bo * a_bw * S)))
    xi_nl_ub = float(np.max(d / bo))
    if np.all(bo >= 1.0 - 1e-9) and a_bw > 1.0 + 1e-9 and not np.isnan(cri):
        cri_ub = float((a_bw - 1.0) * cri / S)
    else:
        cri_ub = np.nan
    return xi_F, xi_nl_ub, cri_ub


rows_cri = []
for k, ex in enumerate(EXAMPLES, 1):
    b = ex.names.index(ex.best_criteria[0])
    w = ex.names.index(ex.worst_criteria[0])
    cri = input_based_cr(ex.bo_vector, ex.ow_vector, b, w)
    a_bw = float(ex.bo_vector[w])
    thr = cri_threshold(a_bw, ex.n)
    xi_F, xi_nl_ub, cri_ub = prop3_bounds(ex.bo_vector, ex.ow_vector, a_bw, cri)
    xi_L = float(ex.bwm_xi_linear)
    rows_cri.append({
        "Case": k, "n": ex.n, "B": ex.names[b], "W": ex.names[w], "a_BW": a_bw,
        "CR_I": cri, "Threshold": thr,
        "Acceptable": (cri <= thr) if not np.isnan(thr) else None,
        "xi_L": xi_L, "xi_F": xi_F,
        "xi_L_over_xi_F": (xi_L / xi_F) if xi_F > 1e-12 else np.nan,
        "CR_I_ub": cri_ub,
        "CR_I_ub_over_xi_L": (cri_ub / xi_L) if (xi_L > 1e-12 and not np.isnan(cri_ub)) else np.nan,
        "xi_NL_ub": xi_nl_ub,
    })
df_cri = pd.DataFrame(rows_cri)


# ============================================================================== #
# 6.3 SENSITIVITY TO THE CHOICE OF THE BEST AND WORST CRITERIA (analysis B, Table A.9)
# ============================================================================== #
def solve_with(ex, b_idx, w_idx):
    """Re-solve the extracted BWM and FUCOM models with a prescribed (B, W)."""
    e = MCDM_Extractor(ex.matrix, ex.names, ex.reported_weights, bwm_model=ex.bwm_model)
    e.calculate_ahp()
    e.best_criteria, e.worst_criteria = [ex.names[b_idx]], [ex.names[w_idx]]
    e.bo_vector, e.ow_vector = e.matrix[b_idx, :], e.matrix[:, w_idx]
    e.assumption_ok = bool(np.all(e.bo_vector >= 1 - 1e-9) and np.all(e.ow_vector >= 1 - 1e-9))
    e.solve_bwm()
    e.extract_fucom()
    # FUCOM weights from the closed form (Eq. 8, Proposition 1), as in the simulation, so that
    # the result does not depend on the convergence of the numerical solver when a_Bj < 1.
    e.fucom_weights = (1.0 / e.bo_vector) / np.sum(1.0 / e.bo_vector)
    return e


rows_sens = []
for k, ex in enumerate(EXAMPLES, 1):
    w_ahp = ex.ahp_weights
    order = np.argsort(-w_ahp, kind="stable")          # descending, ties in index order
    # Baseline B and W as in the main analysis (Section 3.2: lowest index among tied criteria)
    b0 = ex.names.index(ex.best_criteria[0])
    w0 = ex.names.index(ex.worst_criteria[0])
    # Second-best / second-worst: the criterion with the next largest / smallest AHP weight
    b1 = next(i for i in order if i != b0)
    w1 = next(i for i in order[::-1] if i != w0)
    variants = [("Baseline", b0, w0, np.nan),
                ("Second-worst as W", b0, w1, abs(w_ahp[w1] - w_ahp[w0])),
                ("Second-best as B", b1, w0, abs(w_ahp[b0] - w_ahp[b1]))]
    for tag, bi, wi, gap in variants:
        e = solve_with(ex, bi, wi)
        rec = {"Case": k, "Selection": tag, "B": ex.names[bi], "W": ex.names[wi], "Gap": gap,
               "Assumption_ok": e.assumption_ok,
               "xi_L": e.bwm_xi_linear,
               "r_BWM_AHP": float(np.corrcoef(e.bwm_weights, w_ahp)[0, 1]),
               "r_FUCOM_AHP": float(np.corrcoef(e.fucom_weights, w_ahp)[0, 1])}
        for m, wv in (("BWM", e.bwm_weights), ("FUCOM", e.fucom_weights)):
            if m in ex.reported_weights:
                mt = all_metrics(wv, ex.reported_weights[m])
                rec[f"r_{m}_rep"], rec[f"WS_{m}_rep"] = mt["r"], mt["ws"]
            else:
                rec[f"r_{m}_rep"] = rec[f"WS_{m}_rep"] = np.nan
        rows_sens.append(rec)
df_sens = pd.DataFrame(rows_sens)


# ============================================================================== #
# 6.4 MONTE CARLO SIMULATION AND DECISION ANALYSIS (analyses C and D)
# ============================================================================== #
SAATY = np.array([1/9, 1/8, 1/7, 1/6, 1/5, 1/4, 1/3, 1/2, 1, 2, 3, 4, 5, 6, 7, 8, 9])
LOG_SAATY = np.log(SAATY)


def random_matrix(rng, n, sigma):
    """Generating weights ~ Dirichlet(1); a_ij = (w_i/w_j) exp(e_ij), e_ij ~ N(0, sigma^2),
    rounded to the nearest Saaty value on the log scale; the lower triangle is reciprocal."""
    w_true = rng.dirichlet(np.ones(n))
    A = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            v = np.log(w_true[i] / w_true[j]) + rng.normal(0.0, sigma)
            a = SAATY[np.argmin(np.abs(LOG_SAATY - v))]
            A[i, j], A[j, i] = a, 1.0 / a
    return A, w_true


def safe_r(a, b):
    """Pearson r; equal to 1 when both vectors are constant (all weights equal)."""
    sa, sb = np.std(a), np.std(b)
    if sa < 1e-12 and sb < 1e-12:
        return 1.0
    if sa < 1e-12 or sb < 1e-12:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def derive(A, b_idx, w_idx):
    """Linear BWM and closed-form FUCOM (Eq. 8) weights for a prescribed (B, W)."""
    e = MCDM_Extractor(A)
    e.calculate_ahp()
    e.extract_bwm()
    e.best_criteria, e.worst_criteria = [e.names[b_idx]], [e.names[w_idx]]
    e.bo_vector, e.ow_vector = e.matrix[b_idx, :], e.matrix[:, w_idx]
    w_bwm, _ = e.solve_bwm_linear()
    w_fuc = (1.0 / e.bo_vector) / np.sum(1.0 / e.bo_vector)
    return w_bwm, w_fuc


def ws_coef(calc, ref, decimals=4):
    """WS coefficient (Eq. 12) with `ref` as the reference ranking."""
    Rd = rankdata(-np.round(calc, decimals), method="average")
    Rr = rankdata(-np.round(ref, decimals), method="average")
    n = len(Rr)
    return 1.0 - sum(2.0 ** (-Rr[j]) * abs(Rr[j] - Rd[j]) / max(abs(1 - Rr[j]), abs(n - Rr[j]))
                     for j in range(n))


rng = np.random.default_rng(SEED)
# Separate stream for the decision matrices, so that the simulated AHP matrices (and all
# results of analysis C) are identical to those obtained without the decision analysis.
rng_dm = np.random.default_rng(SEED_DM)
# Independent stream for the 20-draw diagnostic check (does not alter rng or rng_dm).
rng_dm_multi = np.random.default_rng(SEED_DM_MULTI)

sim, tie_rows = [], []
for n in N_VALUES:
    for sigma in SIGMAS:
        for _ in range(N_REP):
            A, w_true = random_matrix(rng, n, sigma)
            e = MCDM_Extractor(A)
            e.calculate_ahp()
            e.extract_bwm()
            w_bwm, xi = e.solve_bwm_linear()
            w_fuc = (1.0 / e.bo_vector) / np.sum(1.0 / e.bo_vector)   # Eq. (8), Proposition 1
            w_ahp = e.ahp_weights
            b_idx = e.names.index(e.best_criteria[0])
            w_idx = e.names.index(e.worst_criteria[0])
            a_bw = float(e.bo_vector[w_idx])
            cri = input_based_cr(e.bo_vector, e.ow_vector, b_idx, w_idx)
            thr = cri_threshold(a_bw, n) if a_bw >= 1 - 1e-9 else np.nan
            xi_F, _, cri_ub = prop3_bounds(e.bo_vector, e.ow_vector, a_bw, cri)

            # D) Decision analysis: simple additive weighting on a random decision matrix
            X = rng_dm.uniform(0.0, 1.0, size=(N_ALT, n))
            v_true, v_ahp = X @ w_true, X @ w_ahp
            best_true, best_ahp = int(np.argmax(v_true)), int(np.argmax(v_ahp))
            v_bwm, v_fuc = X @ w_bwm, X @ w_fuc
            best_bwm, best_fuc = int(np.argmax(v_bwm)), int(np.argmax(v_fuc))
            v_sorted = np.sort(v_ahp)

            # Independent 20-draw diagnostic check for sampling-error assessment
            X_m = rng_dm_multi.uniform(0.0, 1.0, size=(N_DM_MULTI, N_ALT, n))
            best_ahp_m = np.argmax(X_m @ w_ahp, axis=1)
            best_bwm_m = np.argmax(X_m @ w_bwm, axis=1)
            best_fuc_m = np.argmax(X_m @ w_fuc, axis=1)

            def loss(k):
                """Relative loss of true value when alternative k is chosen."""
                return float((v_true[best_true] - v_true[k]) / v_true[best_true])

            # Proposition 3 check
            if not np.isnan(w_bwm).all():
                max_diff = np.max(np.abs(w_bwm - w_fuc))
                coincide = (max_diff < 1e-6) and (xi > 1e-9)
            else:
                coincide = False

            sim.append({
                "n": n, "sigma": sigma, "CR": e.ahp_cr,
                "xi_L": xi, "xi_F": xi_F, "CR_I_ub": cri_ub,
                "CR_I": cri, "CR_I_thr": thr,
                "CR_I_ok": (cri <= thr) if not np.isnan(thr) else np.nan,
                "tie_B": len(e.best_criteria) > 1, "tie_W": len(e.worst_criteria) > 1,
                "assumption_ok": e.assumption_ok,
                "r_BWM": safe_r(w_bwm, w_ahp), "r_FUCOM": safe_r(w_fuc, w_ahp),
                "WS_BWM": ws_coef(w_bwm, w_ahp), "WS_FUCOM": ws_coef(w_fuc, w_ahp),
                "MAE_BWM": np.mean(np.abs(w_bwm - w_ahp)), "MAE_FUCOM": np.mean(np.abs(w_fuc - w_ahp)),
                "MAEtrue_AHP": np.mean(np.abs(w_ahp - w_true)),
                "MAEtrue_BWM": np.mean(np.abs(w_bwm - w_true)),
                "MAEtrue_FUCOM": np.mean(np.abs(w_fuc - w_true)),
                "aBW_le_1": bool(a_bw <= 1.0 + 1e-9),
                "aBW_le_2": bool(a_bw <= 2.0 + 1e-9),
                "aBj_lt_1": bool(np.any(e.bo_vector < 1.0 - 1e-9)),
                "ajW_lt_1": bool(np.any(e.ow_vector < 1.0 - 1e-9)),
                "margin_AHP": float(v_sorted[-1] - v_sorted[-2]),
                "same_best_BWM": best_bwm == best_ahp, "same_best_FUCOM": best_fuc == best_ahp,
                "same_best_BWM_20": float(np.mean(best_bwm_m == best_ahp_m)),
                "same_best_FUCOM_20": float(np.mean(best_fuc_m == best_ahp_m)),
                "loss_AHP": loss(best_ahp), "loss_BWM": loss(best_bwm), "loss_FUCOM": loss(best_fuc),
                "true_best_AHP": best_ahp == best_true, "true_best_BWM": best_bwm == best_true,
                "true_best_FUCOM": best_fuc == best_true,
                "rho_alt_BWM": float(spearmanr(v_bwm, v_ahp)[0]),
                "rho_alt_FUCOM": float(spearmanr(v_fuc, v_ahp)[0]),
                "coincide_when_inconsistent": coincide,
            })
            # Ties: re-derive the weights with every admissible (B, W) pair among the tied criteria
            if len(e.best_criteria) > 1 or len(e.worst_criteria) > 1:
                bs = [e.names.index(c) for c in e.best_criteria]
                ws_ = [e.names.index(c) for c in e.worst_criteria]
                sols = [derive(A, bi, wi) for bi in bs for wi in ws_ if bi != wi]
                if len(sols) > 1:
                    dev_bwm = max(np.max(np.abs(s1[0] - s2[0])) for s1 in sols for s2 in sols)
                    dev_fuc = max(np.max(np.abs(s1[1] - s2[1])) for s1 in sols for s2 in sols)
                    tie_rows.append({"n": n, "CR": e.ahp_cr, "n_B": len(bs), "n_W": len(ws_),
                                     "maxdev_BWM": dev_bwm, "maxdev_FUCOM": dev_fuc})

df_sim = pd.DataFrame(sim)
df_sim["CR_bin"] = pd.cut(df_sim["CR"], [b[0] for b in CR_BINS] + [np.inf],
                          right=False, labels=CR_LABELS)


# ============================================================================== #
# 6.5 SUMMARY TABLES (Tables 7-9)
# ============================================================================== #
def p10(x):
    return np.nanpercentile(x, 10)


def summarise(df, by):
    g = df.groupby(by, observed=True)
    out = g.agg(N=("r_BWM", "size"),
                r_BWM_med=("r_BWM", "median"), r_BWM_p10=("r_BWM", p10),
                r_FUCOM_med=("r_FUCOM", "median"), r_FUCOM_p10=("r_FUCOM", p10),
                WS_BWM_med=("WS_BWM", "median"), WS_FUCOM_med=("WS_FUCOM", "median"),
                MAE_BWM_med=("MAE_BWM", "median"), MAE_FUCOM_med=("MAE_FUCOM", "median"),
                MAEtrue_AHP_med=("MAEtrue_AHP", "median"),
                MAEtrue_BWM_med=("MAEtrue_BWM", "median"),
                MAEtrue_FUCOM_med=("MAEtrue_FUCOM", "median"),
                assumption_viol=("assumption_ok", lambda s: 1 - s.mean()),
                CRI_exceed=("CR_I_ok", lambda s: 1 - np.nanmean(s.astype(float))))
    return out.reset_index()


sum_bin = summarise(df_sim, ["CR_bin"])
sum_n_bin = summarise(df_sim, ["n", "CR_bin"])
sum_acc = summarise(df_sim[df_sim["CR"] < 0.10], ["n"])
df_tie = pd.DataFrame(tie_rows)

# D) Decision analysis and boundary cases, acceptable matrices (CR < 0.10)
df_acc = df_sim[df_sim["CR"] < 0.10].copy()
sum_acc_all = summarise(df_acc.assign(CR_bin="< 0.10 (all)"), ["CR_bin"])
sum_bin_full = pd.concat([sum_bin, sum_acc_all], ignore_index=True)

df_boundary = pd.DataFrame([
    {"Condition": "a_BW <= 1", "N": int(df_acc["aBW_le_1"].sum())},
    {"Condition": "a_BW <= 2 (excluded from CR^I threshold check)", "N": int(df_acc["aBW_le_2"].sum())},
    {"Condition": "a_Bj < 1 for some j", "N": int(df_acc["aBj_lt_1"].sum())},
    {"Condition": "a_jW < 1 for some j", "N": int(df_acc["ajW_lt_1"].sum())},
    {"Condition": "Matrices with CR < 0.10", "N": len(df_acc)},
])
df_acc["margin_bin"] = pd.cut(df_acc["margin_AHP"], bins=MARGIN_BINS, labels=MARGIN_LABELS, right=False)

rows_dec = []
for label, g in df_acc.groupby("margin_bin", observed=True):
    rec = {"Score margin (AHP)": label, "N": len(g)}
    for m in ("BWM", "FUCOM"):
        ch = g[~g[f"same_best_{m}"]]            # matrices in which the best alternative changes
        rec[f"Same best as AHP: {m} (%)"] = 100 * g[f"same_best_{m}"].mean()
        rec[f"n changed: {m}"] = len(ch)
        rec[f"Value loss when changed: {m} (%)"] = 100 * ch[f"loss_{m}"].mean() if len(ch) else np.nan
        rec[f"AHP value loss, same matrices: {m} (%)"] = 100 * ch["loss_AHP"].mean() if len(ch) else np.nan
    rows_dec.append(rec)
df_dec = pd.DataFrame(rows_dec)


# Table 7: decisions supported by the derived and the AHP weights, by consistency class
def decision_row(label, g):
    rec = {"AHP CR": label, "N": len(g)}
    for m in ("BWM", "FUCOM"):
        rec[f"Same best as AHP: {m} (%)"] = 100 * g[f"same_best_{m}"].mean()
    for m in ("AHP", "BWM", "FUCOM"):
        rec[f"True best: {m} (%)"] = 100 * g[f"true_best_{m}"].mean()
    for m in ("AHP", "BWM", "FUCOM"):
        rec[f"Value loss: {m} (%)"] = 100 * g[f"loss_{m}"].mean()
    for m in ("BWM", "FUCOM"):
        rec[f"Median Spearman rho of alternatives: {m}"] = g[f"rho_alt_{m}"].median()
    return rec


df_t7 = pd.DataFrame([decision_row(lab, g) for lab, g in df_sim.groupby("CR_bin", observed=True)]
                     + [decision_row("< 0.10 (all)", df_acc)])
df_t7n = pd.DataFrame([decision_row(f"< 0.10, n = {nn}", g) for nn, g in df_acc.groupby("n")])


# Table 8: reference values of the input-based consistency ratio (CR < 0.10, a_BW > 1)
def cri_row(label, g):
    v = g.loc[~g["aBW_le_1"], "CR_I"].dropna()
    return {"n": label, "N": len(v), "Median": v.median(),
            "90th percentile": v.quantile(0.90), "95th percentile": v.quantile(0.95)}


df_t8 = pd.DataFrame([cri_row(nn, g) for nn, g in df_acc.groupby("n")] + [cri_row("All", df_acc)])


# ============================================================================== #
# 6.6 VERIFICATION OF INLINE STATISTICS (analysis E)
# ============================================================================== #
# 1) Proposition 3 on the 18,000 simulated matrices
n_prop3_viol = int((df_sim["xi_L"] > df_sim["xi_F"] + 1e-9).sum())
n_xiF_zero = int((df_sim["xi_F"] <= 1e-12).sum())
n_xiL_zero = int((df_sim["xi_L"] <= 1e-12).sum())
pos_xiF = df_sim[df_sim["xi_F"] > 1e-12]
ratio_xi = pos_xiF["xi_L"] / pos_xiF["xi_F"]
n_coincide = int(df_sim["coincide_when_inconsistent"].sum())

# 2) Section 4.5: Liang et al. threshold split (CR < 0.10, a_BW > 2)
df_acc_thr = df_acc.dropna(subset=["CR_I_ok"])
df_liang_split = df_acc_thr.groupby("CR_I_ok").agg(
    N=("r_BWM", "size"),
    r_BWM_med=("r_BWM", "median"),
    r_FUCOM_med=("r_FUCOM", "median"),
    same_BWM_1=("same_best_BWM", lambda s: 100 * s.mean()),
    same_BWM_20=("same_best_BWM_20", lambda s: 100 * s.mean()),
).reset_index()

# 3) Section 4.6 inline stats
# Strict comparisons use a tolerance: when the extracted BWM and FUCOM weights coincide (xi_L = 0),
# the two correlations are equal up to floating-point noise and must not be counted as "worse".
valid_r = df_acc.dropna(subset=["r_BWM", "r_FUCOM"])
fucom_worse_share = 100 * float((valid_r["r_FUCOM"] < valid_r["r_BWM"] - TOL_TIE).mean())
n_identical = int(((valid_r["r_FUCOM"] - valid_r["r_BWM"]).abs() <= TOL_TIE).sum())
mae_worse_share = 100 * float((df_acc["MAE_FUCOM"] > df_acc["MAE_BWM"] + TOL_TIE).mean())
df_mid = df_sim[(df_sim["CR"] >= 0.05) & (df_sim["CR"] < 0.10)]
mid_bwm_lt85 = 100 * float((df_mid["r_BWM"] < 0.85).mean())
mid_fuc_lt85 = 100 * float((df_mid["r_FUCOM"] < 0.85).mean())

# 4) Section 4.7: Table 8 n-specific P90 split (CR < 0.10, a_BW > 1)
df_acc_cri = df_acc[~df_acc["aBW_le_1"]].copy()
p90_by_n = df_acc_cri.groupby("n")["CR_I"].quantile(0.90)
df_acc_cri["above_p90"] = df_acc_cri["CR_I"] > df_acc_cri["n"].map(p90_by_n)
df_acc_cri["at_p90"] = np.isclose(df_acc_cri["CR_I"], df_acc_cri["n"].map(p90_by_n), atol=1e-12)

df_p90_overall = df_acc_cri.groupby("above_p90").agg(
    N=("r_BWM", "size"),
    share_pct=("r_BWM", lambda s: 100 * len(s) / len(df_acc_cri)),
    r_BWM_med=("r_BWM", "median"),
    r_FUCOM_med=("r_FUCOM", "median"),
    same_BWM_1=("same_best_BWM", lambda s: 100 * s.mean()),
    same_FUCOM_1=("same_best_FUCOM", lambda s: 100 * s.mean()),
    same_BWM_20=("same_best_BWM_20", lambda s: 100 * s.mean()),
    same_FUCOM_20=("same_best_FUCOM_20", lambda s: 100 * s.mean()),
).reset_index()

df_p90_by_n = df_acc_cri.groupby(["n", "above_p90"]).agg(
    N=("r_BWM", "size"),
    r_BWM_med=("r_BWM", "median"),
    r_FUCOM_med=("r_FUCOM", "median"),
    same_BWM_1=("same_best_BWM", lambda s: 100 * s.mean()),
    same_BWM_20=("same_best_BWM_20", lambda s: 100 * s.mean()),
    same_FUCOM_20=("same_best_FUCOM_20", lambda s: 100 * s.mean()),
).reset_index()

df_verif_summary = pd.DataFrame([
    {"Metric": "Prop. 3: bound violations (xi_L > xi_F) out of 18,000", "Value": n_prop3_viol},
    {"Metric": "Prop. 3: matrices with xi_F == 0 (out of 18,000)", "Value": n_xiF_zero},
    {"Metric": "Prop. 3: matrices with xi_L == 0 (out of 18,000)", "Value": n_xiL_zero},
    {"Metric": "Prop. 3: xi_L / xi_F median (xi_F > 0)", "Value": round(float(ratio_xi.median()), 4)},
    {"Metric": "Prop. 3: xi_L / xi_F 90th percentile (xi_F > 0)", "Value": round(float(ratio_xi.quantile(0.90)), 4)},
    {"Metric": "Prop. 3: BWM == FUCOM when xi_L > 0", "Value": n_coincide},
    {"Metric": "Sec. 4.6: FUCOM r < BWM r share (CR < 0.10, %)", "Value": round(fucom_worse_share, 2)},
    {"Metric": "Sec. 4.6: matrices with identical BWM and FUCOM correlations (CR < 0.10, N)", "Value": n_identical},
    {"Metric": "Sec. 4.6: FUCOM MAE > BWM MAE share (CR < 0.10, %)", "Value": round(mae_worse_share, 2)},
    {"Metric": "Sec. 4.6: matrices with undefined r (NaN) among CR < 0.10 (N)", "Value": int(len(df_acc) - len(valid_r))},
    {"Metric": "Sec. 4.6: 0.05-0.10 share with BWM r < 0.85 (%)", "Value": round(mid_bwm_lt85, 2)},
    {"Metric": "Sec. 4.6: 0.05-0.10 share with FUCOM r < 0.85 (%)", "Value": round(mid_fuc_lt85, 2)},
    {"Metric": "Sec. 4.7: CR < 0.10 median Spearman rho (alts), BWM", "Value": round(float(df_acc["rho_alt_BWM"].median()), 4)},
    {"Metric": "Sec. 4.7: CR < 0.10 median Spearman rho (alts), FUCOM", "Value": round(float(df_acc["rho_alt_FUCOM"].median()), 4)},
    {"Metric": "Sec. 4.7: share strictly above n-specific P90 (of 14,325, %)", "Value": round(100 * float(df_acc_cri["above_p90"].mean()), 2)},
    {"Metric": "Sec. 4.7: share exactly at n-specific P90 (of 14,325, %)", "Value": round(100 * float(df_acc_cri["at_p90"].mean()), 2)},
    {"Metric": "Sec. 4.7: share strictly above n-specific P90 (of 14,337, %)", "Value": round(100 * float(df_acc_cri["above_p90"].sum()) / len(df_acc), 2)},
    {"Metric": "Sec. 4.7: CR < 0.10 overall same_best_BWM (20-draw, %)", "Value": round(100 * float(df_acc["same_best_BWM_20"].mean()), 2)},
    {"Metric": "Sec. 4.7: CR < 0.10 overall same_best_FUCOM (20-draw, %)", "Value": round(100 * float(df_acc["same_best_FUCOM_20"].mean()), 2)},
])
df_verif_summary["Value"] = df_verif_summary["Value"].astype(object)

# Published cases versus the n-specific 90th percentile of Table 8
p90_by_n = df_t8.set_index("n")["90th percentile"]
df_pub_p90 = df_cri[["Case", "n", "CR_I"]].copy()
df_pub_p90["90th percentile (same n)"] = df_pub_p90["n"].map(lambda n: p90_by_n.loc[n])
df_pub_p90["At or below the 90th percentile"] = np.where(df_pub_p90["CR_I"] <= df_pub_p90["90th percentile (same n)"], "Yes", "No")
df_pub_p90["Exceeds Liang et al. threshold"] = np.where(df_cri["Acceptable"].astype(bool), "No", "Yes")
print(df_pub_p90.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


# ============================================================================== #
# 6.7 CONSOLE REPORT
# ============================================================================== #
pd.set_option("display.width", 160)
pd.set_option("display.float_format", lambda v: f"{v:0.4f}")
print("=" * 78, "\n A) Input-based consistency ratio and Proposition 3 bounds (Cases 1-7)\n", "=" * 78)
print(df_cri.to_string(index=False))
print("\n", "=" * 78, "\n B) Sensitivity to the choice of best and worst criteria (Table A.9)\n", "=" * 78)
print(df_sens.to_string(index=False))
print("\n", "=" * 78, f"\n C) Simulation: {len(df_sim)} matrices "
      f"(n = {N_VALUES[0]}..{N_VALUES[-1]}, {N_REP} per n x sigma cell, seed {SEED})\n", "=" * 78)
print(" Exact ties in B: %d, in W: %d, in B or W: %d of %d matrices" %
      (df_sim.tie_B.sum(), df_sim.tie_W.sum(), (df_sim.tie_B | df_sim.tie_W).sum(), len(df_sim)))
if len(df_tie):
    print(" Tied matrices: max |dw| across admissible (B, W) choices  "
          "BWM median = %.4f, max = %.4f;  FUCOM median = %.4f, max = %.4f;  share with BWM |dw| < 1e-6 = %.3f" %
          (df_tie.maxdev_BWM.median(), df_tie.maxdev_BWM.max(), df_tie.maxdev_FUCOM.median(),
             df_tie.maxdev_FUCOM.max(), (df_tie.maxdev_BWM < 1e-6).mean()))
    acc_tie = df_tie[df_tie.CR < 0.10]
    print(" Tied matrices with CR < 0.10 (N = %d): BWM median = %.4f, p90 = %.4f; FUCOM median = %.4f, p90 = %.4f" %
          (len(acc_tie), acc_tie.maxdev_BWM.median(), acc_tie.maxdev_BWM.quantile(0.9),
             acc_tie.maxdev_FUCOM.median(), acc_tie.maxdev_FUCOM.quantile(0.9)))
print("\n Table 6. By CR class (all n) including < 0.10 (all):\n" + sum_bin_full.to_string(index=False))
print("\n By n and CR class:\n" + sum_n_bin.to_string(index=False))
print("\n Acceptable matrices (CR < 0.10), by n:\n" + sum_acc.to_string(index=False))

print("\n Boundary cases among matrices with CR < 0.10:\n" + df_boundary.to_string(index=False))
f2 = lambda v: f"{v:.2f}"
f3 = lambda v: f"{v:.3f}"
print(f"\n D) Decision analysis ({N_ALT} alternatives, simple additive weighting, seed {SEED_DM})")
print("\n Table 7. Decisions by consistency class:\n" + df_t7.to_string(index=False, float_format=f2))
print("\n Decisions for CR < 0.10, by n:\n" + df_t7n.to_string(index=False, float_format=f2))
print("\n Table 8. Input-based consistency ratio, CR < 0.10 (a_BW > 1):\n" + df_t8.to_string(index=False, float_format=f3))
print(f"\n Table 9. Effect of the AHP score margin (CR < 0.10, N = {len(df_acc)}):\n"
      + df_dec.to_string(index=False, float_format=f2))

print("\n", "=" * 78, "\n E) Verification checks for inline manuscript statistics\n", "=" * 78)
print(df_verif_summary.to_string(index=False))
print("\n Section 4.5 - Liang et al. threshold split (CR < 0.10, a_BW > 2):")
print(df_liang_split.to_string(index=False))
print(f"\n Section 4.7 - Table 8 n-specific P90 split (1-draw vs. {N_DM_MULTI}-draw check, N = {len(df_acc_cri)}):")
print(df_p90_overall.to_string(index=False))
print(f"\n Section 4.7 - Table 8 n-specific P90 split by n (1-draw vs. {N_DM_MULTI}-draw check):")
print(df_p90_by_n.to_string(index=False))


# ============================================================================== #
# 6.8 SIMULATION FIGURE (Fig. 4)
# ============================================================================== #
# Figure 4 is drawn at its printed size (15 cm wide), so that fonts appear at their nominal size
# in the article; it is saved as vector SVG/PDF and as a 600-dpi PNG.
SIM_COLOR_BWM, SIM_COLOR_FUCOM = "#d9531e", "#128a5e"
SIM_COLOR_GRID, SIM_COLOR_TEXT, SIM_COLOR_AXIS = "#dcdcd8", "#222222", "#7a7a76"
SIM_RC = {
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.edgecolor": SIM_COLOR_AXIS, "axes.labelcolor": SIM_COLOR_TEXT, "text.color": SIM_COLOR_TEXT,
    "xtick.color": SIM_COLOR_TEXT, "ytick.color": SIM_COLOR_TEXT,
    "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "svg.fonttype": "path", "pdf.fonttype": 42,
}

with plt.rc_context(SIM_RC):
    fig, axes = plt.subplots(1, 2, figsize=(5.9, 2.75), sharey=True)
    panels = [(axes[0], sum_bin, CR_LABELS, "AHP consistency ratio (CR)", "(a) All matrices, by CR class"),
              (axes[1], sum_acc, N_VALUES, "Number of criteria (n)", "(b) Matrices with CR < 0.10, by n")]
    for ax, d, ticks, xlabel, title in panels:
        x = np.arange(len(d))
        for m, col, mk, off in (("BWM", SIM_COLOR_BWM, "o", -0.11), ("FUCOM", SIM_COLOR_FUCOM, "s", 0.11)):
            med, lo = d[f"r_{m}_med"].values, d[f"r_{m}_p10"].values
            ax.vlines(x + off, lo, med, color=col, linewidth=1.4, alpha=0.5, zorder=2)
            ax.plot(x + off, med, color=col, linewidth=1.4, marker=mk, markersize=4.5,
                    markeredgecolor="white", markeredgewidth=0.8, label=f"{m}: median", zorder=3)
            ax.scatter(x + off, lo, marker="_", s=45, linewidths=1.4, color=col, zorder=3,
                       label=f"{m}: 10th percentile")
        ax.set_xticks(x)
        ax.set_xticklabels([str(t) for t in ticks])
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontsize=8.5, fontweight="bold", loc="left", pad=6)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_linewidth(0.8)
        ax.yaxis.grid(True, color=SIM_COLOR_GRID, linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=3)
        ax.set_xlim(-0.5, len(d) - 0.5)
    axes[0].set_ylabel("Pearson r with AHP weights")
    axes[0].set_ylim(0.4, 1.0)
    axes[0].set_yticks(np.arange(0.4, 1.01, 0.1))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=7.5,
               handlelength=1.6, columnspacing=1.2, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=1.5)
    for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(f"figure_simulation.{ext}", facecolor="white", **kw)
    plt.close(fig)
    print("\nFigure saved: figure_simulation.svg / .pdf / .png (600 dpi)")


# ============================================================================== #
# 6.9 EXCEL REPORT: Robustness_Report.xlsx
# ============================================================================== #
def _yn(df):
    """Booleans are written as Yes/No so that the workbook reads the same in every spreadsheet locale."""
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == bool or out[col].dtype == object:
            vals = set(out[col].dropna().unique())
            if vals and vals <= {True, False} and all(isinstance(v, (bool, np.bool_)) for v in vals):
                out[col] = out[col].map({True: "Yes", False: "No"})
    return out


# ============================================================================ #
# Excel report
# ============================================================================ #
with pd.ExcelWriter("Robustness_Report.xlsx", engine="openpyxl") as xw:
    _yn(df_cri).to_excel(xw, sheet_name="InputCR", index=False)
    _yn(df_sens).to_excel(xw, sheet_name="BW_Sensitivity", index=False)
    _yn(sum_bin_full).to_excel(xw, sheet_name="Simulation_Summary", index=False, startrow=1)
    r2 = len(sum_bin_full) + 4
    _yn(sum_acc).to_excel(xw, sheet_name="Simulation_Summary", index=False, startrow=r2)
    r3 = r2 + len(sum_acc) + 3
    _yn(sum_n_bin).to_excel(xw, sheet_name="Simulation_Summary", index=False, startrow=r3)
    ws_sum = xw.sheets["Simulation_Summary"]
    ws_sum.cell(row=1, column=1, value="By CR class (all n) including < 0.10 (all)")
    ws_sum.cell(row=r2, column=1, value="Acceptable matrices (CR < 0.10), by n")
    ws_sum.cell(row=r3, column=1, value="By n and CR class")
    _yn(df_t7).to_excel(xw, sheet_name="Simulation_Table7", index=False)
    _yn(df_t7n).to_excel(xw, sheet_name="Simulation_Table7", index=False, startrow=len(df_t7) + 3)
    _yn(df_t8).to_excel(xw, sheet_name="Simulation_Table8", index=False)
    _yn(df_dec).to_excel(xw, sheet_name="Simulation_Decision", index=False)
    _yn(df_boundary).to_excel(xw, sheet_name="Simulation_Boundary", index=False)
    _yn(df_verif_summary).to_excel(xw, sheet_name="Verification_Checks", index=False, startrow=1)
    v2 = len(df_verif_summary) + 4
    _yn(df_liang_split).to_excel(xw, sheet_name="Verification_Checks", index=False, startrow=v2)
    v3 = v2 + len(df_liang_split) + 3
    _yn(df_p90_overall).to_excel(xw, sheet_name="Verification_Checks", index=False, startrow=v3)
    v4 = v3 + len(df_p90_overall) + 3
    _yn(df_p90_by_n).to_excel(xw, sheet_name="Verification_Checks", index=False, startrow=v4)
    wsv = xw.sheets["Verification_Checks"]
    wsv.cell(row=1, column=1, value="Inline manuscript statistics summary")
    wsv.cell(row=v2, column=1, value="Section 4.5 - Liang et al. threshold split")
    wsv.cell(row=v3, column=1, value="Section 4.7 - Table 8 n-specific P90 split")
    wsv.cell(row=v4, column=1, value="Section 4.7 - Table 8 n-specific P90 split by n")
    _yn(df_sim).to_excel(xw, sheet_name="Simulation_Raw", index=False)
    if len(df_tie):
        _yn(df_tie).to_excel(xw, sheet_name="Simulation_Ties", index=False)
print("Excel report saved: Robustness_Report.xlsx")


# ============================================================================== #
# 7. SUPPLEMENTARY TABLES: Supplementary_Report.xlsx
# ============================================================================== #
with pd.ExcelWriter("Supplementary_Report.xlsx", engine="openpyxl") as xw:
    df_t3_summary.to_excel(xw, sheet_name="Table3_Summary", index=False)
    df_t5_counts.to_excel(xw, sheet_name="Table5_Counts", index=False)
    df_a10.to_excel(xw, sheet_name="Table_A10", index=False)
    df_case1_check.to_excel(xw, sheet_name="Case1_Check", index=False)
    df_case3_experts.to_excel(xw, sheet_name="Case3_Experts", index=False)
    df_marcos.to_excel(xw, sheet_name="Case6_MARCOS", index=False)
    df_pub_p90.to_excel(xw, sheet_name="Published_vs_P90", index=False)
    for k, ex in enumerate(EXAMPLES, start=1):          # Appendix B: matrices, reported and computed AHP weights
        tb = pd.DataFrame(ex.matrix, index=ex.names, columns=ex.names)
        tb["AHP reported"] = ex.reported_weights["AHP"]
        tb["AHP computed"] = ex.ahp_weights
        tb.loc["CR"] = [np.nan] * ex.n + [np.nan, ex.ahp_cr]
        tb.to_excel(xw, sheet_name=f"Table_B{k}")
print("Excel report saved: Supplementary_Report.xlsx")
