"""Combined Stage 2 Thermal Calibration for Samsung INR18650-30Q.

Merges the exact whole-cell lumped energy balance (m=45.9 g, cp=1000 J/kg/K)
with physics-preserving bounds anchored to your frozen Stage 1 electrochemical
parameters and full-range clean datasheet curves across ALL 5 rates:
  - Fit set       : 1C (3 A), 5 A, 10 A (Voltage + Temperature)
  - Validation set: 15 A, 20 A (Unseen Voltage + Temperature)

Runs two calibrations side-by-side and saves the best parameter set to
`thermal_fit_v2_results.json` and `thermal_fit_v2_comparison.png`:
  1) Pass A (Thermal-only): Keeps Stage 1 electrochemical params 100% frozen;
     fits only [E_D_p, E_D_n, E_e, h].
  2) Pass B (Regularized joint polish): Allows bounded electrochemical refinement
     near Stage 1 (preventing m_p collapse to 3e-6 or area_scale drift to 1.10).

Needs data/datasheet_curves_clean.csv, which is NOT distributed (see data/README.md).
Run from inside python/:
    python fit_thermal_v2.py
Outputs (git-ignored) are written to the current folder.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

import thermal_coupled_v2 as tm

PTS = {"x_n": 15, "x_s": 15, "x_p": 15, "r_n": 15, "r_p": 15}

CSV_PATH = Path(__file__).resolve().parent.parent / "data" / "datasheet_curves_clean.csv"
if not CSV_PATH.exists():
    sys.exit(f"{CSV_PATH.name} not found in data/. It is not distributed; see data/README.md.")
with open(CSV_PATH, newline="") as f:
    DATA = list(csv.DictReader(f))

AMPS = {"1C": 3.0, "5A": 5.0, "10A": 10.0, "15A": 15.0, "20A": 20.0}

# Weighting: 10 mV voltage error == 1.0 C temperature error
W_V = 1.0 / 0.010
W_T = 1.0 / 1.0

FIT_RATES = ["1C", "5A", "10A"]
VALID_RATES = ["15A", "20A"]
ALL_RATES = FIT_RATES + VALID_RATES


def get_curve(rate: str, kind: str) -> tuple[np.ndarray, np.ndarray]:
    rows = [r for r in DATA if r["rate"] == rate and r["kind"] == kind]
    cap = np.array([float(r["capacity_Ah"]) for r in rows])
    val = np.array([float(r["value"]) for r in rows])
    order = np.argsort(cap)
    return cap[order], val[order]


def eval_theta(theta: dict[str, float], rates: list[str], pts=PTS):
    sims = {}
    metrics = {}
    for rate in rates:
        Q, V, T = tm.run_discharge(theta, AMPS[rate], pts=pts)
        sims[rate] = (Q, V, T)

        qv, vv = get_curve(rate, "V")
        qt, tt = get_curve(rate, "T")
        vm = np.interp(qv, Q, V, right=2.5)
        tm_val = np.interp(qt, Q, T, right=T[-1])

        metrics[f"{rate}_V_mV"] = float(np.sqrt(np.mean((vm - vv) ** 2)) * 1000.0)
        metrics[f"{rate}_T_C"] = float(np.sqrt(np.mean((tm_val - tt) ** 2)))
        metrics[f"{rate}_Q_sim"] = float(Q[-1])
        metrics[f"{rate}_Q_ds"] = float(qv[-1])
        metrics[f"{rate}_Tend_sim"] = float(T[-1])
        metrics[f"{rate}_Tend_ds"] = float(tt[-1])
    return sims, metrics


def print_table(title: str, metrics: dict[str, float]):
    print(f"\n=== {title} ===")
    print(
        f"{'Rate':6s} | {'Set':5s} | {'Q_sim/ds [Ah]':15s} | {'V RMSE [mV]':11s} | {'T RMSE [C]':10s} | {'T_end sim/ds [C]':16s}"
    )
    print("-" * 78)
    for rate in ALL_RATES:
        tag = "FIT" if rate in FIT_RATES else "VALID"
        print(
            f"{rate:6s} | {tag:5s} | "
            f"{metrics[f'{rate}_Q_sim']:5.3f} / {metrics[f'{rate}_Q_ds']:5.3f}   | "
            f"{metrics[f'{rate}_V_mV']:8.1f}    | "
            f"{metrics[f'{rate}_T_C']:7.2f}    | "
            f"{metrics[f'{rate}_Tend_sim']:5.1f} / {metrics[f'{rate}_Tend_ds']:5.1f}"
        )


def fit_pass_a_thermal_only() -> dict[str, float]:
    """Pass A: Freeze Stage 1 electrochemical params; fit only [E_D_p, E_D_n, E_e, h]."""
    x0 = np.array([35000.0, 35000.0, 17000.0, 15.0])
    lb = np.array([10000.0, 10000.0,  5000.0,  5.0])
    ub = np.array([60000.0, 60000.0, 30000.0, 35.0])

    def unpack(x):
        th = dict(tm.STAGE1_FIT)
        th.update(E_D_p=float(x[0]), E_D_n=float(x[1]), E_e=float(x[2]), h=float(x[3]))
        return th

    def res(x):
        th = unpack(x)
        out = []
        for rate in FIT_RATES:
            qv, vv = get_curve(rate, "V")
            qt, tt = get_curve(rate, "T")
            try:
                Q, V, T = tm.run_discharge(th, AMPS[rate], pts=PTS)
                w_rate = 1.0 if rate != "10A" else 0.7
                out.append((np.interp(qv, Q, V, right=2.5) - vv) * W_V * w_rate)
                out.append((np.interp(qt, Q, T, right=T[-1]) - tt) * W_T)
            except Exception:
                out.append(np.full_like(vv, 50.0))
                out.append(np.full_like(tt, 50.0))
        return np.concatenate(out)

    print("\nRunning Pass A: Thermal-only fit (Stage 1 electrochemical params frozen)...")
    x0 = np.clip(x0, lb + 1e-6, ub - 1e-6)
    sol = least_squares(
        res, x0, bounds=(lb, ub), x_scale=[5000.0, 5000.0, 3000.0, 3.0],
        diff_step=0.02, max_nfev=35, verbose=2,
    )
    return unpack(sol.x)


def fit_pass_b_regularized_joint(theta_a: dict[str, float]) -> dict[str, float]:
    """Pass B: Bounded joint polish anchored to Stage 1 so m_p and area_scale stay physical."""
    s1 = tm.STAGE1_FIT
    x0 = np.array([
        np.log10(s1["D_s_p"]),
        np.log10(s1["D_s_n"]),
        np.log10(s1["m_p"]),
        np.log10(s1["m_n"]),
        s1["area_scale"],
        theta_a["E_D_p"],
        theta_a["E_D_n"],
        theta_a["E_e"],
        theta_a["h"],
    ])
    # Tight physical bounds around Stage 1 & EIS seeds
    lb = np.array([
        np.log10(2.0e-15), np.log10(1.5e-14), np.log10(7.0e-6), np.log10(8.0e-6),
        1.045, 15000.0, 15000.0, 4000.0, 5.0,
    ])
    ub = np.array([
        np.log10(1.2e-14), np.log10(6.0e-14), np.log10(2.5e-5), np.log10(3.5e-5),
        1.078, 55000.0, 55000.0, 25000.0, 35.0,
    ])

    def unpack(x):
        return dict(
            D_s_p=float(10.0 ** x[0]),
            D_s_n=float(10.0 ** x[1]),
            m_p=float(10.0 ** x[2]),
            m_n=float(10.0 ** x[3]),
            area_scale=float(x[4]),
            E_D_p=float(x[5]),
            E_D_n=float(x[6]),
            E_e=float(x[7]),
            h=float(x[8]),
        )

    def res(x):
        th = unpack(x)
        out = []
        for rate in FIT_RATES:
            qv, vv = get_curve(rate, "V")
            qt, tt = get_curve(rate, "T")
            try:
                Q, V, T = tm.run_discharge(th, AMPS[rate], pts=PTS)
                w_rate = 1.0 if rate != "10A" else 0.7
                out.append((np.interp(qv, Q, V, right=2.5) - vv) * W_V * w_rate)
                out.append((np.interp(qt, Q, T, right=T[-1]) - tt) * W_T)
            except Exception:
                out.append(np.full_like(vv, 50.0))
                out.append(np.full_like(tt, 50.0))
        # Gentle Tikhonov regularization toward Stage 1 electrochemical values
        reg = np.array([
            (x[0] - x0[0]) / 0.15,
            (x[1] - x0[1]) / 0.15,
            (x[2] - x0[2]) / 0.15,
            (x[3] - x0[3]) / 0.15,
            (x[4] - x0[4]) / 0.015,
        ]) * 2.0
        out.append(reg)
        return np.concatenate(out)

    print("\nRunning Pass B: Regularized joint polish (bounded around Stage 1)...")
    x0 = np.clip(x0, lb + 1e-6, ub - 1e-6)
    sol = least_squares(
        res, x0, bounds=(lb, ub),
        x_scale=[0.1, 0.1, 0.1, 0.1, 0.01, 5000.0, 5000.0, 3000.0, 3.0],
        diff_step=0.015, max_nfev=35, verbose=2,
    )
    return unpack(sol.x)


if __name__ == "__main__":
    theta_a = fit_pass_a_thermal_only()
    sims_a, metrics_a = eval_theta(theta_a, ALL_RATES, pts=None)
    print("\nPass A (Thermal-Only) Parameters:", json.dumps(theta_a, indent=2))
    print_table("Pass A — Stage 1 Frozen + Thermal Fit (Full 20x20x20 Grid)", metrics_a)

    theta_b = fit_pass_b_regularized_joint(theta_a)
    sims_b, metrics_b = eval_theta(theta_b, ALL_RATES, pts=None)
    print("\nPass B (Regularized Joint) Parameters:", json.dumps(theta_b, indent=2))
    print_table("Pass B — Regularized Joint Polish (Full 20x20x20 Grid)", metrics_b)

    with open("thermal_fit_v2_results.json", "w", encoding="utf-8") as f:
        json.dump(
            {
                "pass_a_thermal_only": {"params": theta_a, "metrics": metrics_a},
                "pass_b_regularized_joint": {"params": theta_b, "metrics": metrics_b},
            },
            f,
            indent=2,
        )

    # Plot Pass B (solid) vs Datasheet (dots) across all 5 rates (1C to 20A)
    fig, (ax_v, ax_t) = plt.subplots(1, 2, figsize=(12.5, 5.0))
    colors = ["C0", "C1", "C2", "C3", "C4"]
    for rate, col in zip(ALL_RATES, colors):
        qv, vv = get_curve(rate, "V")
        qt, tt = get_curve(rate, "T")
        Q, V, T = sims_b[rate]
        tag = "fit" if rate in FIT_RATES else "valid"
        ax_v.plot(qv, vv, ".", ms=2.5, color=col, alpha=0.65)
        ax_v.plot(Q, V, "-", lw=1.8, color=col, label=f"{rate} ({tag})")
        ax_t.plot(qt, tt, ".", ms=2.5, color=col, alpha=0.65)
        ax_t.plot(Q, T, "-", lw=1.8, color=col, label=f"{rate} ({tag})")

    ax_v.set(xlabel="Capacity [Ah]", ylabel="Voltage [V]", title="Samsung 30Q Thermal DFN v2 — Voltage (dots = datasheet)")
    ax_t.set(xlabel="Capacity [Ah]", ylabel="Cell Temperature [C]", title="Samsung 30Q Thermal DFN v2 — Temperature (dots = datasheet)")
    ax_v.set_ylim([2.5, 4.25]); ax_v.grid(True); ax_v.legend(fontsize=8.5)
    ax_t.grid(True); ax_t.legend(fontsize=8.5)
    plt.tight_layout()
    plt.savefig("thermal_fit_v2_comparison.png", dpi=140)
    plt.show()