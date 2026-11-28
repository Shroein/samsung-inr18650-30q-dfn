import numpy as np
import pybamm
from scipy.interpolate import PchipInterpolator

F, R = 96485, 8.314

# ---------- Geometry (Heugel2022 + Petz2021; rows 6-10) ----------
L_p, L_n, L_sep = 47.0e-6, 51.2e-6, 14.0e-6
A_cell = 0.10498                       # total 2-sided cathode area [m2]
W = 0.058

# ---------- Microstructure (rows 13-17, 19-20) ----------
eps_s_p, eps_s_n = 0.66531, 0.67151
eps_e_p, eps_e_n, eps_e_sep = 0.23583, 0.29828, 0.470
c_p_max, c_n_max = 49753.3, 33589.8
R_p, R_n = 5.22e-6, 5.86e-6            # seed (LG M50)

# ---------- Seeds to calibrate (rows 27, 30) ----------
D_s_p0, D_s_n0 = 4.0e-15, 3.3e-14
m_p0, m_n0 = 1.064e-5, 1.124e-5

# ---------- Stoichiometry window (row 26-1, Song2023 endpoints) ----------
x_n100, x_n0 = 0.8940, 0.0454
x_p100, x_p0 = 0.2743, 0.9084
c_n_0, c_p_0 = x_n100 * c_n_max, x_p100 * c_p_max     # 100 % SOC

# ---------- OCP: U_n = Chen2020 Eq.9 ; U_p = reconstructed from 30Q OCV (rows 21, 23) ----------
def U_n_fun(x):
    return (1.9793*np.exp(-39.3631*x) + 0.2482 - 0.0909*np.tanh(29.8538*(x-0.1234))
            - 0.04478*np.tanh(14.9159*(x-0.2769)) - 0.0205*np.tanh(30.4444*(x-0.6103)))

ocv_soc = np.linspace(0, 1, 11)
ocv_V = [2.8277, 3.2019, 3.3513, 3.5200, 3.6322, 3.7336, 3.8204, 3.9168, 4.0157, 4.0765, 4.1682]
ocv = PchipInterpolator(ocv_soc, ocv_V, extrapolate=True)

def make_U_p():
    soc = np.linspace(0, 1, 401)
    x_n = x_n0 + soc*(x_n100 - x_n0)
    x_p = x_p0 + soc*(x_p100 - x_p0)
    U = ocv(soc) + U_n_fun(x_n)                       # U_p = U_ocv + U_n (Khalik2021 Eq.19)
    idx = np.argsort(x_p)
    xp_t, Up_t = x_p[idx], U[idx]
    Up_t = np.convolve(np.pad(Up_t, 8, mode="edge"), np.ones(17)/17, mode="valid")   # smooth small bump
    Up_t = np.minimum.accumulate(Up_t) - 1e-4*(xp_t - xp_t[0])                       # strictly decreasing
    sl_lo = (Up_t[5] - Up_t[0]) / (xp_t[5] - xp_t[0])
    sl_hi = (Up_t[-1] - Up_t[-6]) / (xp_t[-1] - xp_t[-6])
    xt_lo = np.linspace(xp_t[0] - 0.05, xp_t[0], 6)[:-1]
    xt_hi = np.linspace(xp_t[-1], xp_t[-1] + 0.10, 6)[1:]
    xp_all = np.concatenate([xt_lo, xp_t, xt_hi])
    Up_all = np.concatenate([Up_t[0] + sl_lo*(xt_lo - xp_t[0]), Up_t,
                             Up_t[-1] + sl_hi*(xt_hi - xp_t[-1])])
    return lambda sto: pybamm.Interpolant(xp_all, Up_all, sto, name="U_p_30Q", interpolator="pchip")

# ---------- Transport (Nyman2008 / Chen2020, row 33) ----------
def D_e(c_e, T):
    c = c_e/1000
    return 8.794e-11*c**2 - 3.972e-10*c + 4.862e-10

def sigma_e(c_e, T):
    c = c_e/1000
    return 0.1297*c**3 - 2.51*c**1.5 + 3.329*c

# ---------- Kinetics (row 30 / sheet 4) ----------
def j0(m, E_r):
    def f(c_e, c_s, c_s_max, T):
        return m*pybamm.exp(E_r/R*(1/298.15 - 1/T))*c_e**0.5*c_s**0.5*(c_s_max - c_s)**0.5
    return f

# ---------- Build ----------
model = pybamm.lithium_ion.DFN(options={"contact resistance": "true"})

def make_params(D_s_p=D_s_p0, D_s_n=D_s_n0, m_p=m_p0, m_n=m_n0, area_scale=1.0):
    p = pybamm.ParameterValues("Chen2020")           # template only
    p.update({
        "Nominal cell capacity [A.h]": 3.0,
        "Lower voltage cut-off [V]": 2.5,
        "Upper voltage cut-off [V]": 4.2,
        "Electrode width [m]": W,
        "Electrode height [m]": area_scale*A_cell/W,
        "Number of electrodes connected in parallel to make a cell": 1,
        "Contact resistance [Ohm]": 0.0085,
        "Negative current collector thickness [m]": 10.2e-6,
        "Positive current collector thickness [m]": 16.8e-6,
        "Negative electrode thickness [m]": L_n,
        "Positive electrode thickness [m]": L_p,
        "Separator thickness [m]": L_sep,
        "Negative electrode porosity": eps_e_n,
        "Positive electrode porosity": eps_e_p,
        "Separator porosity": eps_e_sep,
        "Negative electrode active material volume fraction": eps_s_n,
        "Positive electrode active material volume fraction": eps_s_p,
        "Negative electrode Bruggeman coefficient (electrolyte)": 1.5,
        "Positive electrode Bruggeman coefficient (electrolyte)": 1.5,
        "Separator Bruggeman coefficient (electrolyte)": 1.5,
        "Negative electrode Bruggeman coefficient (electrode)": 1.5,
        "Positive electrode Bruggeman coefficient (electrode)": 1.5,
        "Maximum concentration in negative electrode [mol.m-3]": c_n_max,
        "Maximum concentration in positive electrode [mol.m-3]": c_p_max,
        "Initial concentration in negative electrode [mol.m-3]": c_n_0,
        "Initial concentration in positive electrode [mol.m-3]": c_p_0,
        "Negative particle radius [m]": R_n,
        "Positive particle radius [m]": R_p,
        "Negative particle diffusivity [m2.s-1]": D_s_n,
        "Positive particle diffusivity [m2.s-1]": D_s_p,
        "Negative electrode conductivity [S.m-1]": 215.0,
        "Positive electrode conductivity [S.m-1]": 0.18,
        "Negative electrode OCP [V]": U_n_fun,
        "Positive electrode OCP [V]": make_U_p(),
        "Negative electrode exchange-current density [A.m-2]": j0(m_n, 35000),
        "Positive electrode exchange-current density [A.m-2]": j0(m_p, 17800),
        "Negative electrode charge transfer coefficient": 0.5,
        "Positive electrode charge transfer coefficient": 0.5,
        "Initial concentration in electrolyte [mol.m-3]": 1000.0,
        "Electrolyte diffusivity [m2.s-1]": D_e,
        "Electrolyte conductivity [S.m-1]": sigma_e,
        "Cation transference number": 0.2594,
        "Reference temperature [K]": 298.15,
        "Ambient temperature [K]": 298.15,
        "Initial temperature [K]": 298.15,
    }, check_already_exists=False)
    return p

params = make_params()

def discharge(p, amps):
    exp = pybamm.Experiment([f"Discharge at {amps:.4f} A until 2.5 V"])
    sol = pybamm.Simulation(model, parameter_values=p, experiment=exp).solve()
    return sol["Discharge capacity [A.h]"].entries, sol["Terminal voltage [V]"].entries

# ---------- Run: C/20, 1C, 2C discharge ----------
if __name__ == "__main__":
    import matplotlib.pyplot as plt
    for crate, label in [(1/20, "C/20"), (1, "1C"), (2, "2C")]:
        Q, V = discharge(params, crate*3.0)
        print(f"{label}: {Q[-1]:.3f} Ah")
        plt.plot(Q, V, label=label)
    plt.xlabel("Capacity [Ah]"); plt.ylabel("Voltage [V]"); plt.legend(); plt.grid(); plt.show()
