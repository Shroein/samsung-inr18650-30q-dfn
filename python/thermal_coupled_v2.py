"""Combined Stage 2 Electro-Thermal DFN Model for Samsung INR18650-30Q (PyBaMM).

Combines:
  - Frozen Stage 1 calibrated electrochemical parameters (data/Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx (Stage 1 values))
  - Explicit whole-cell lumped energy balance (earlier thermal_coupled.py prototype, not included):
        m * cp * dT/dt = I * (OCV_bulk - V) - h * A_cool * (T - T_amb)
    with measured Batemo 30Q mass (45.9 g), geometry (18.2 x 64.8 mm), cp = 1000 J/(kg.K)
  - Fixed Picard under-relaxation with explicit temperature convergence check (< 0.05 K)
  - Configurable electrolyte Arrhenius activation energy E_e (default 17,000 J/mol)
"""

from __future__ import annotations

import numpy as np
import pybamm
from scipy.interpolate import PchipInterpolator

import dfn_30q as d

R_GAS = 8.314
T_REF = 298.15           # Reference temperature [K]
T_AMB_DEFAULT = 296.15   # Datasheet test ambient temperature (23 C) [K]

# Measured Batemo 30Q cell dimensions & lumped thermal capacitance
MASS = 0.0459            # [kg]
CP = 1000.0              # [J/(kg.K)] representative 18650 specific heat
C_TH = MASS * CP         # 45.9 J/K
DIA = 0.0182             # [m]
LEN = 0.0648             # [m]
A_COOL = np.pi * DIA * LEN + 2.0 * (np.pi / 4.0) * DIA**2  # 4.225e-3 m^2

# Stage 1 frozen calibrated values (exact from data/Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx (Stage 1 values))
STAGE1_FIT = dict(
    D_s_p=5.2611539253293723e-15,
    D_s_n=3.2366357638259550e-14,
    m_p=1.4676597128836670e-05,
    m_n=1.7527319150839081e-05,
    area_scale=1.0613631856247809,
)

# Reconstruct exact 411-point Cathode OCP table (identical to dfn_30q.py & Excel)
def _build_up_table():
    soc = np.linspace(0.0, 1.0, 401)
    x_n = d.x_n0 + soc * (d.x_n100 - d.x_n0)
    x_p = d.x_p0 + soc * (d.x_p100 - d.x_p0)
    U = d.ocv(soc) + d.U_n_fun(x_n)
    idx = np.argsort(x_p)
    xp_t, Up_t = x_p[idx], U[idx]
    Up_t = np.convolve(np.pad(Up_t, 8, mode="edge"), np.ones(17) / 17.0, mode="valid")
    Up_t = np.minimum.accumulate(Up_t) - 1e-4 * (xp_t - xp_t[0])
    sl_lo = (Up_t[5] - Up_t[0]) / (xp_t[5] - xp_t[0])
    sl_hi = (Up_t[-1] - Up_t[-6]) / (xp_t[-1] - xp_t[-6])
    xt_lo = np.linspace(xp_t[0] - 0.05, xp_t[0], 6)[:-1]
    xt_hi = np.linspace(xp_t[-1], xp_t[-1] + 0.10, 6)[1:]
    xp_all = np.concatenate([xt_lo, xp_t, xt_hi])
    Up_all = np.concatenate([
        Up_t[0] + sl_lo * (xt_lo - xp_t[0]),
        Up_t,
        Up_t[-1] + sl_hi * (xt_hi - xp_t[-1]),
    ])
    return xp_all, Up_all


XP_TAB, UP_TAB = _build_up_table()
_UP_PCHIP = PchipInterpolator(XP_TAB, UP_TAB, extrapolate=True)


def ocv_bulk(xn: np.ndarray, xp: np.ndarray) -> np.ndarray:
    """Bulk full-cell open-circuit voltage using volume-averaged stoichiometries."""
    return _UP_PCHIP(xp) - d.U_n_fun(xn)


model_iso = pybamm.lithium_ion.DFN(options={"contact resistance": "true"})


def arr(E_act: float, T):
    return pybamm.exp((E_act / R_GAS) * (1.0 / T_REF - 1.0 / T))


def make_params(
    D_s_p: float,
    D_s_n: float,
    m_p: float,
    m_n: float,
    area_scale: float,
    E_Dp: float,
    E_Dn: float,
    E_e: float,
    tdata: np.ndarray,
    T_amb: float = T_AMB_DEFAULT,
) -> pybamm.ParameterValues:
    p = d.make_params(
        D_s_p=D_s_p,
        D_s_n=D_s_n,
        m_p=m_p,
        m_n=m_n,
        area_scale=area_scale,
    )
    p.update(
        {
            "Positive particle diffusivity [m2.s-1]": lambda sto, T: D_s_p * arr(E_Dp, T),
            "Negative particle diffusivity [m2.s-1]": lambda sto, T: D_s_n * arr(E_Dn, T),
            "Electrolyte diffusivity [m2.s-1]": lambda c_e, T: d.D_e(c_e, T) * arr(E_e, T),
            "Electrolyte conductivity [S.m-1]": lambda c_e, T: d.sigma_e(c_e, T) * arr(E_e, T),
            "Ambient temperature [K]": (
                lambda y, z, t: pybamm.Interpolant(tdata[:, 0], tdata[:, 1], t, name="T_cell")
            ),
            "Initial temperature [K]": T_amb,
        },
        check_already_exists=False,
    )
    return p


def _solve_lumped_temp(t: np.ndarray, P: np.ndarray, h: float, T_amb: float) -> np.ndarray:
    """Implicit Euler integration of m*cp*dT/dt = P(t) - h*A*(T - T_amb)."""
    T = np.empty_like(t)
    T[0] = T_amb
    for k in range(1, len(t)):
        dt_k = t[k] - t[k - 1]
        if dt_k <= 0.0:
            T[k] = T[k - 1]
            continue
        Pk = 0.5 * (P[k] + P[k - 1])
        T[k] = (T[k - 1] + dt_k * (Pk + h * A_COOL * T_amb) / C_TH) / (
            1.0 + dt_k * h * A_COOL / C_TH
        )
    return T


def run_discharge(
    theta: dict[str, float],
    amps: float,
    pts: dict[str, int] | None = None,
    n_iter: int = 5,
    tol_K: float = 0.05,
    T_amb: float = T_AMB_DEFAULT,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run constant-current discharge to 2.5 V with converged Picard thermal coupling.

    Returns Q [Ah], V [V], T [C].
    """
    t_horizon = 3600.0 * (3.5 / amps) * 1.2
    t_grid = np.linspace(0.0, t_horizon, 80)
    T_grid = np.full_like(t_grid, T_amb)
    solver = pybamm.IDAKLUSolver(rtol=1e-6, atol=1e-6)
    exp = pybamm.Experiment([f"Discharge at {amps:.4f} A until 2.5 V"])

    for it in range(n_iter):
        p = make_params(
            D_s_p=theta["D_s_p"],
            D_s_n=theta["D_s_n"],
            m_p=theta["m_p"],
            m_n=theta["m_n"],
            area_scale=theta["area_scale"],
            E_Dp=theta["E_D_p"],
            E_Dn=theta["E_D_n"],
            E_e=theta["E_e"],
            tdata=np.column_stack([t_grid, T_grid]),
            T_amb=T_amb,
        )
        sol = pybamm.Simulation(
            model_iso, parameter_values=p, experiment=exp, var_pts=pts, solver=solver
        ).solve()

        t = sol["Time [s]"].entries
        I_vec = sol["Current [A]"].entries
        V = sol["Terminal voltage [V]"].entries
        xn = sol["Negative electrode volume-averaged concentration [mol.m-3]"].entries / d.c_n_max
        xp = sol["Positive electrode volume-averaged concentration [mol.m-3]"].entries / d.c_p_max

        P = I_vec * (ocv_bulk(xn, xp) - V)
        T_new_full = _solve_lumped_temp(t, P, theta["h"], T_amb)

        # Compare against previous temperature trajectory on current time grid
        T_prev_on_t = np.interp(t, t_grid, T_grid)
        max_diff = float(np.max(np.abs(T_new_full - T_prev_on_t)))

        # Under-relaxed update (0.7 new + 0.3 old) for smooth, fast convergence
        t_new_grid = np.linspace(0.0, t[-1], 80)
        T_blended = 0.7 * np.interp(t_new_grid, t, T_new_full) + 0.3 * np.interp(
            t_new_grid, t_grid, T_grid
        )
        t_grid = np.append(t_new_grid, t[-1] * 1.5 + 1.0)
        T_grid = np.append(T_blended, T_blended[-1])

        if it >= 1 and max_diff < tol_K:
            break

    Q = sol["Discharge capacity [A.h]"].entries
    V = sol["Terminal voltage [V]"].entries
    return Q, V, T_new_full - 273.15
