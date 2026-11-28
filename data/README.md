# data/

- `Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx` — shared parameter set used by all three models.
- `datasheet_curves_clean.csv` — **not included** (git-ignored). The Samsung SDI datasheet is marked proprietary, so the digitized curves are not redistributed.

## Using your own datasheet data (optional)

Get the datasheet ([Samsung SDI, *Introduction of INR18650-30Q*, Aug 2014, hosted by Blue Robotics](https://bluerobotics.com/wp-content/uploads/2018/10/INR18650-30Q-Data-Sheet.pdf)), digitize the "Capacity & temperature vs. discharge capacity" curves (for example with WebPlotDigitizer), and save them here as `datasheet_curves_clean.csv`:

| Column | Meaning |
| --- | --- |
| `rate` | `1C`, `5A`, `10A`, `15A` (and optionally `20A`) |
| `current_A` | Discharge current in A (3, 5, 10, 15, 20) |
| `kind` | `V` = terminal voltage [V], `T` = cell temperature [°C] |
| `capacity_Ah` | Discharged capacity [Ah] |
| `value` | Voltage [V] or temperature [°C], depending on `kind` |

Example rows:
```text
rate,current_A,kind,capacity_Ah,value
1C,3.0,V,<capacity>,<voltage>
1C,3.0,T,<capacity>,<temperature>
```

With the file present, the MATLAB scripts overlay the datasheet and report V/T RMSE. Without it they still run and plot simulation results only.
