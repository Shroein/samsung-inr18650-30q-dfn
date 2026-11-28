# Samsung INR18650-30Q — Electro-Thermal DFN Model

Calibrated electro-thermal Doyle-Fuller-Newman (DFN) model of the **Samsung SDI INR18650-30Q** (3.0 Ah) cell implemented across **PyBaMM**, **Standalone MATLAB**, and **MATLAB R2026b Simscape Battery** using one shared parameter set (`data/Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx`).

## Structure

```text
samsung-30q-dfn-model/
├── README.md
├── LICENSE
├── .gitignore
├── setup_paths.m                      # adds MATLAB folders to the path
├── data/
│   ├── Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx   # shared parameter set
│   └── README.md                                       # how to add your own datasheet CSV (not included)
├── python/                            # PyBaMM implementation
│   ├── requirements.txt
│   ├── dfn_30q.py                     # Stage 1 isothermal DFN
│   ├── thermal_coupled_v2.py          # Stage 2 electro-thermal DFN
│   ├── validate_pybamm.py             # runs 1C-20 A, RMSE + plots
│   └── fit_thermal_v2.py              # Stage 2 thermal calibration (needs datasheet CSV)
├── matlab_standalone/                 # pure MATLAB, no toolboxes
│   ├── samsung_30q_parameters_thermal.m
│   └── samsung_30q_dfn_thermal.m
├── matlab_simscape/                   # Simscape Battery (R2026b)
│   ├── DFNParameterSet_Samsung30Q_Thermal.m
│   ├── validate_simscape_dfn_30q_thermal.m
│   └── DFN_Samsung30Q_Thermal.slx     # R2026b model
└── results/                           # validation plots (PNG)
```

## Validation Summary (23 °C vs. Samsung 30Q Datasheet)

| Rate | PyBaMM (V / T RMSE) | MATLAB Standalone (V / T RMSE) | Simscape Battery (V / T RMSE) |
| --- | --- | --- | --- |
| **1C (3 A)** | `30.0 mV` / `1.06 °C` | `28.0 mV` / `0.99 °C` | `29.8 mV` / `1.13 °C` |
| **5 A** | `29.8 mV` / `1.31 °C` | `28.4 mV` / `1.29 °C` | `29.5 mV` / `1.25 °C` |
| **10 A** | `24.9 mV` / `1.00 °C` | `23.4 mV` / `1.07 °C` | `29.2 mV` / `1.92 °C` |
| **15 A (5C)** | `28.2 mV` / `0.92 °C` | `29.8 mV` / `0.96 °C` | `68.5 mV` / `2.64 °C` |
| **20 A** (held out) | `56.1 mV` / `3.64 °C` | n/a | n/a |

RMSE is computed by interpolating the simulation onto the digitized datasheet points. The datasheet curves are not distributed (see `data/README.md`). With your own `data/datasheet_curves_clean.csv`, `python/validate_pybamm.py` reproduces the PyBaMM column; without it the scripts still run and plot simulation results only.

**PyBaMM** (1C, 5 A, 10 A fitted; 15 A and 20 A held out)
![PyBaMM validation](results/pybamm_validation.png)

**MATLAB Standalone**
![MATLAB standalone validation](results/standalone_matlab_validation.png)

**Simscape Battery**
![Simscape validation](results/simscape_validation.png)

## How to Run

### 1. PyBaMM (Python)
```bash
cd python
pip install -r requirements.txt   # pybamm 26.10.1.1, numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2
```
```python
import thermal_coupled_v2 as tm   # run from inside python/

theta = dict(
    **tm.STAGE1_FIT,
    E_D_p=35888.27, E_D_n=38199.16, E_e=5000.05, h=13.8834,
)
Q, V, T_C = tm.run_discharge(theta, amps=5.0)
```
```bash
python validate_pybamm.py            # 1C to 20 A: table + plot (RMSE needs your datasheet CSV)
python validate_pybamm.py --rates 5A 10A --no-show
python fit_thermal_v2.py             # re-run the Stage 2 calibration (needs your datasheet CSV)
```

### 2. MATLAB Standalone (zero toolboxes)
```matlab
run('setup_paths.m')          % once per session, from the repo root
samsung_30q_dfn_thermal();    % validation suite: 1C, 5 A, 10 A, 15 A
sol = samsung_30q_dfn_thermal(10.0);   % single constant-current run
```

### 3. MATLAB R2026b Simscape Battery
Requires MATLAB R2026b with Simscape Battery. `DFN_Samsung30Q_Thermal.slx` is included (`Thermal Resistance` = `1 / (CoolingArea * ConvectionHeatTransferCoefficient)`). It is based on MathWorks' [BatteryDFN example](https://www.mathworks.com/help/simscape-battery/ug/simulate-battery-using-doyle-fuller-newman-model.html).
```matlab
run('setup_paths.m')
validate_simscape_dfn_30q_thermal
```

## Notes
* **Current sign:** PyBaMM & MATLAB Standalone use `I > 0` for discharge; Simscape `BatteryDFN` uses `I < 0` for discharge.
* **References:** Cell mass from [Batemo 30Q](https://www.batemo.com/products/batemo-cell-explorer/samsung-sdi-inr18650-30q/), 18650 specific heat from [WiredWhite](https://wiredwhite.com/calcs/battery-thermal-runaway-cell-spacing-and-barrier-margin/), and Simscape setup from [MathWorks BatteryDFN](https://www.mathworks.com/help/simscape-battery/ug/simulate-battery-using-doyle-fuller-newman-model.html).
* **Parameters:** the `.xlsx` is the source of truth; values are copied into the Python and MATLAB files. If you change a parameter, update all three implementations.
* **License:** MIT for the code, except `DFN_Samsung30Q_Thermal.slx`, which is derived from a MathWorks example; check MathWorks' terms before redistributing.
* **Datasheet source:** the validation curves are digitized from Samsung SDI, *Introduction of INR18650-30Q* (Energy Business Division, Aug 2014), [hosted by Blue Robotics](https://bluerobotics.com/wp-content/uploads/2018/10/INR18650-30Q-Data-Sheet.pdf). The datasheet is marked proprietary by Samsung SDI, so the digitized CSV is not distributed in this repo.
