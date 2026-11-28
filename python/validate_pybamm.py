"""Validate the PyBaMM electro-thermal DFN of the Samsung INR18650-30Q.

Runs constant-current discharges at 1C (3 A), 5 A, 10 A, 15 A and 20 A (23 C ambient)
and, if data/datasheet_curves_clean.csv exists, overlays the datasheet curves and
reports voltage / temperature RMSE. Without the CSV (not distributed, see
data/README.md) it still runs and plots the simulation only.

Usage (from inside python/):
    python validate_pybamm.py
    python validate_pybamm.py --rates 5A 10A --no-show
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import thermal_coupled_v2 as tm

ROOT = Path(__file__).resolve().parent.parent
CSV_PATH = ROOT / "data" / "datasheet_curves_clean.csv"

# Frozen Stage 2 parameters (data/Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx)
THETA = dict(**tm.STAGE1_FIT, E_D_p=35888.27, E_D_n=38199.16, E_e=5000.05, h=13.8834)

RATES = {"1C": 3.0, "5A": 5.0, "10A": 10.0, "15A": 15.0, "20A": 20.0}
FITTED = {"1C", "5A", "10A"}  # the others are held-out validation


def load_datasheet():
    """Return the datasheet rows as a list of dicts, or None if the CSV is absent."""
    if not CSV_PATH.exists():
        print(f"NOTE: {CSV_PATH.name} not found; skipping datasheet overlay and RMSE.")
        return None
    with open(CSV_PATH, newline="") as f:
        return list(csv.DictReader(f))


def curve(ds, rate: str, kind: str):
    """Datasheet capacity [Ah] and value for one rate and kind ('V' or 'T'), sorted by capacity."""
    rows = [r for r in ds if r["rate"] == rate and r["kind"] == kind]
    cap = np.array([float(r["capacity_Ah"]) for r in rows])
    val = np.array([float(r["value"]) for r in rows])
    order = np.argsort(cap)
    return cap[order], val[order]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rates", nargs="+", default=list(RATES), choices=list(RATES))
    parser.add_argument("--out", default=str(ROOT / "results" / "pybamm_validation_repro.png"))
    parser.add_argument("--no-show", action="store_true", help="save the figure without opening a window")
    args = parser.parse_args()

    ds = load_datasheet()
    fig, (axv, axt) = plt.subplots(1, 2, figsize=(15, 6.5))
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    if ds is not None:
        print(f"{'Rate':<6}| {'Q_sim/ds [Ah]':<15}| {'V RMSE [mV]':<12}| {'T RMSE [C]':<11}| T_end sim/ds [C]")
    else:
        print(f"{'Rate':<6}| {'Q_sim [Ah]':<11}| T_end [C]")
    print("-" * 70)

    for k, rate in enumerate(args.rates):
        Q, V, T = tm.run_discharge(THETA, amps=RATES[rate])
        role = "fit" if rate in FITTED else "valid"
        label_v = label_t = f"{rate} ({role})"
        c = colors[k % len(colors)]

        if ds is not None:
            Qv, Vd = curve(ds, rate, "V")
            Qt, Td = curve(ds, rate, "T")
            # Same RMSE definition as the MATLAB scripts: interpolate sim onto datasheet points
            V_int = np.interp(Qv, Q, V, right=2.5)
            T_int = np.interp(Qt, Q, T, right=T[-1])
            v_rmse = 1000.0 * np.sqrt(np.mean((V_int - Vd) ** 2))
            t_rmse = np.sqrt(np.mean((T_int - Td) ** 2))
            print(f"{rate:<6}| {Q[-1]:5.3f} / {Qv[-1]:5.3f}  | {v_rmse:9.1f}   | {t_rmse:8.2f}   | {T[-1]:5.1f} / {Td[-1]:5.1f}")
            label_v = f"{rate} ({role}, {v_rmse:.1f} mV)"
            label_t = f"{rate} ({role}, {t_rmse:.2f} C)"
            axv.plot(Qv, Vd, ".", color=c, ms=3)
            axt.plot(Qt, Td, ".", color=c, ms=3)
        else:
            print(f"{rate:<6}| {Q[-1]:8.3f}   | {T[-1]:6.1f}")

        axv.plot(Q, V, "-", color=c, lw=2, label=label_v)
        axt.plot(Q, T, "-", color=c, lw=2, label=label_t)

    suffix = " (dots = datasheet)" if ds is not None else ""
    axv.set(title="PyBaMM electro-thermal DFN: voltage" + suffix, xlabel="Discharged capacity [Ah]", ylabel="Terminal voltage [V]", ylim=(2.5, 4.25))
    axt.set(title="PyBaMM electro-thermal DFN: temperature" + suffix, xlabel="Discharged capacity [Ah]", ylabel="Cell temperature [C]")
    for ax in (axv, axt):
        ax.grid(True, alpha=0.4)
        ax.legend()
    fig.tight_layout()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"Saved {out}")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
