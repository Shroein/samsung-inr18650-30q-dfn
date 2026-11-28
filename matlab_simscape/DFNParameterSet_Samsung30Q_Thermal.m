%% Simulate Samsung INR18650-30Q — Stage 2 Electro-Thermal Parameter Set (Simscape Battery R2026b)
% Initializes the frozen Stage 2 Pass A Electro-Thermal DFN parameter set
% (from Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx) for Simscape Battery DFN.slx.
%
% Stage 1 electrochemical parameters are kept 100% frozen; Stage 2 adds:
%   - Measured Batemo 18650-30Q thermal mass (45.9 J/K) & cooling area (4.225e-3 m^2)
%   - Calibrated convective heat transfer coefficient h_conv = 13.8834 W/(m^2*K)
%   - Temperature-dependent solid diffusivities D_s,n(T) (E_D,n = 38,199 J/mol)
%     and D_s,p(T) (E_D,p = 35,888 J/mol) across 275-385 K
%   - Electrolyte transport activation energy E_e = 5,000 J/mol
%
% Validated against Samsung 30Q datasheet at 23 C ambient:
%   1C (3A):  30.0 mV / 1.24 C  |  5A:  29.8 mV / 1.40 C
%   10A:      26.6 mV / 0.97 C  |  15A (unseen): 28.6 mV / 0.98 C

F_const = 96485.0; % Faraday constant [C/mol]
R_gas   = 8.314;   % Universal gas constant [J/(mol*K)]
T_ref   = 298.15;  % Reference temperature [K]

%% Initial conditions (100% SOC, 23 C datasheet ambient)
InitialElectrolyteConcentration = 1000;                  % mol/m^3 (ID 45)
InitialConcentrationAnode       = 33589.8 * 0.8940;      % mol/m^3 (ID 36: x_n,100 * c_n,max)
InitialConcentrationCathode     = 49753.3 * 0.2743;      % mol/m^3 (ID 37: x_p,100 * c_p,max)
InitialTemperature              = 296.15;                % K (23.0 C datasheet test condition)

%% Load case (Simscape BatteryDFN: negative = discharge, positive = charge)
Current        = -3.0;    % Amps (-3.0 = 1C, -5.0 = 5A, -10.0 = 10A, -15.0 = 15A)
AmbTemp        = 296.15;  % K (23.0 C ambient; change to 298.15 K for 25 C)
SimulationTime = 3495;    % Seconds

%% Battery DFN Model Parameters
% Geometry (Stage 1 frozen, IDs 7-15)
ThicknessAnode                  = 5.12e-05;                     % m (ID 14)
ElectrolyteLayerCountAnode      = 20;
ThicknessSeparator              = 1.40e-05;                     % m (ID 15)
ElectrolyteLayerCountSeparator  = 20;
ThicknessCathode                = 4.70e-05;                     % m (ID 13)
ElectrolyteLayerCountCathode    = 20;
ElectrodePlateArea              = 0.10498 * 1.0613631856247809; % m^2 (ID 09)
ParticleRadiusAnode             = 5.86e-06;                     % m (ID 27)
ShellCountAnode                 = 20;
ParticleRadiusCathode           = 5.22e-06;                     % m (ID 26)
ShellCountCathode               = 20;
ParticleGridSpacingCoefficient  = 0.1;

% Electrode properties (Stage 1 frozen, IDs 18-35, 44)
ActiveMaterialVolumeFractionAnode   = 0.67151;                  % (ID 19)
ActiveMaterialVolumeFractionCathode = 0.66531;                  % (ID 18)

% Anode OCP U_n(x_n) — Chen2020 Eq. 9 (ID 24)
U_n_fun = @(x) 1.9793 * exp(-39.3631 * x) + 0.2482 ...
             - 0.0909  * tanh(29.8538 * (x - 0.1234)) ...
             - 0.04478 * tanh(14.9159 * (x - 0.2769)) ...
             - 0.0205  * tanh(30.4444 * (x - 0.6103));

AnodeStoichiometryBreakpoints = linspace(0.01, 0.99, 100);
OpenCircuitPotentialAnode     = U_n_fun(AnodeStoichiometryBreakpoints(:));

% Cathode OCP U_p(x_p) — Reconstructed from Song2023 30Q OCV + U_n (matching dfn_30q.py)
ocv_soc_30q = linspace(0, 1, 11);
ocv_V_30q   = [2.8277, 3.2019, 3.3513, 3.5200, 3.6322, ...
               3.7336, 3.8204, 3.9168, 4.0157, 4.0765, 4.1682];
soc_dense   = linspace(0, 1, 401);
xn_dense    = 0.0454 + soc_dense * (0.8940 - 0.0454);
xp_dense    = 0.9084 + soc_dense * (0.2743 - 0.9084);
Up_raw      = pchip(ocv_soc_30q, ocv_V_30q, soc_dense) + U_n_fun(xn_dense);

[xp_sorted, sort_idx] = sort(xp_dense);
Up_sorted = Up_raw(sort_idx);
Up_pad    = [repmat(Up_sorted(1), 1, 8), Up_sorted, repmat(Up_sorted(end), 1, 8)];
Up_smooth = conv(Up_pad, ones(1, 17) / 17, 'valid');
Up_mono   = cummin(Up_smooth) - 1e-4 * (xp_sorted - xp_sorted(1));
sl_lo     = (Up_mono(6) - Up_mono(1)) / (xp_sorted(6) - xp_sorted(1));
sl_hi     = (Up_mono(end) - Up_mono(end-5)) / (xp_sorted(end) - xp_sorted(end-5));
xt_lo     = linspace(0.01, xp_sorted(1), 10); xt_lo = xt_lo(1:end-1);
xt_hi     = linspace(xp_sorted(end), 0.995, 10); xt_hi = xt_hi(2:end);
xp_full   = [xt_lo, xp_sorted, xt_hi];
Up_full   = [Up_mono(1) + sl_lo * (xt_lo - xp_sorted(1)), Up_mono, ...
             Up_mono(end) + sl_hi * (xt_hi - xp_sorted(end))];

CathodeStoichiometryBreakpoints = linspace(0.01, 0.995, 200);
OpenCircuitPotentialCathode     = pchip(xp_full, Up_full, CathodeStoichiometryBreakpoints(:));

MaximumConcentrationAnode                 = 33589.8;            % mol/m^3 (ID 25)
MaximumStoichiometryAnode                 = 0.8940;             % (ID 32)
MinimumStoichiometryAnode                 = 0.0454;             % (ID 33)
MaximumConcentrationCathode               = 49753.3;            % mol/m^3 (ID 24)
MaximumStoichiometryCathode               = 0.9084;             % (ID 35)
MinimumStoichiometryCathode               = 0.2743;             % (ID 34)

% Temperature-dependent Solid Diffusivities D_s(T) = D_s,ref * exp(E_D/R * (1/298.15 - 1/T))
% Covers 275 K to 385 K (2 C to 112 C) for high-rate 10A-20A operation
DiffusionStoichiometryBreakpoints = [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0];
DiffusionTempBreakpoints          = [275, 285, 295, 298.15, 310, 325, 345, 365, 385]; % K

E_D_n = 38199.159610955736; % J/mol (Stage 2 Pass A fitted)
E_D_p = 35888.270075891790; % J/mol (Stage 2 Pass A fitted)
D_s_n_row = 3.2366357638259550e-14 * exp((E_D_n / R_gas) * (1.0 / T_ref - 1.0 ./ DiffusionTempBreakpoints));
D_s_p_row = 5.2611539253293723e-15 * exp((E_D_p / R_gas) * (1.0 / T_ref - 1.0 ./ DiffusionTempBreakpoints));

ActiveMaterialDiffusionCoefficientAnode   = repmat(D_s_n_row, numel(DiffusionStoichiometryBreakpoints), 1);
ActiveMaterialDiffusionCoefficientCathode = repmat(D_s_p_row, numel(DiffusionStoichiometryBreakpoints), 1);

ConductivityAnode                         = 215.0;              % S/m (ID 31)
ConductivityCathode                       = 0.18;               % S/m (ID 30)
CurrentCollectorResistance                = 0.0085;             % Ohm (ID 44)

% Electrolyte properties (Nyman2008 / Chen2020 + Stage 2 E_e = 5000 J/mol)
ElectrolyteVolumeFractionAnode      = 0.29828;                  % (ID 21)
ElectrolyteVolumeFractionSeparator  = 0.47;                     % (ID 22)
ElectrolyteVolumeFractionCathode    = 0.23583;                  % (ID 20)

% Expanded 21-point concentration grid (10-4000 mol/m^3) to prevent clipping at 10A-20A
ElectrolyteConcentrationBreakpoints = [10, 50, 100, 200, 350, 500, 650, 800, 1000, ...
                                       1200, 1400, 1600, 1800, 2000, 2250, 2500, ...
                                       2750, 3000, 3250, 3500, 4000]; % mol/m^3
ElectrolyteTemperatureBreakpoints   = [275, 285, 295, 298.15, 310, 325, 345, 365, 385];   % K
c_dm3 = (ElectrolyteConcentrationBreakpoints(:) / 1000.0);

sigma_e_25 = max(0.1297 * c_dm3.^3 - 2.5100 * c_dm3.^1.5 + 3.3290 * c_dm3, 1e-4); % S/m at 25 C
D_e_25     = max(8.794e-11 * c_dm3.^2 - 3.972e-10 * c_dm3 + 4.862e-10, 1e-11);    % m^2/s at 25 C

% Keep base 25 C table here; Simscape BatteryDFN applies Electrolyte*ActivationEnergy internally
ElectrolyteConductivity             = repmat(sigma_e_25, 1, numel(ElectrolyteTemperatureBreakpoints));
ElectrolyteDiffusionCoefficient     = repmat(D_e_25,     1, numel(ElectrolyteTemperatureBreakpoints));

BruggemanExponentAnode              = 1.5;                      % (ID 23)
BruggemanExponentSeparator          = 1.5;                      % (ID 23)
BruggemanExponentCathode            = 1.5;                      % (ID 23)
TransferenceNumber                  = 0.2594;                   % (ID 46)

% Reaction kinetics (Stage 1 frozen, converted k = m / F)
ChargeTransferRateAnode             = 1.7527319150839081e-05 / F_const; % m^(5/2)/(mol^(1/2)*s)
ChargeTransferRateCathode           = 1.4676597128836670e-05 / F_const; % m^(5/2)/(mol^(1/2)*s)
ChargeTransferCoefficientAnode      = 0.5;
ChargeTransferCoefficientCathode    = 0.5;

% Thermal & Convective Cooling (Stage 2 Pass A)
CellMass_kg                             = 0.0459;               % kg (Batemo measured 45.9 g)
CellSpecificHeat_J_kgK                  = 1000.0;               % J/(kg*K)
BatteryThermalMass                      = CellMass_kg * CellSpecificHeat_J_kgK; % 45.9 J/K

CellDiameter_m                          = 0.0182;               % m (Batemo measured 18.2 mm)
CellLength_m                            = 0.0648;               % m (Batemo measured 64.8 mm)
CoolingArea                             = pi * CellDiameter_m * CellLength_m + ...
                                          2 * (pi/4) * CellDiameter_m^2; % 4.225e-3 m^2
ConvectionHeatTransferCoefficient       = 13.88343085248597;    % W/(m^2*K) (Stage 2 Pass A fitted)

AnodeEntropicCoefficient                = zeros(1, numel(AnodeStoichiometryBreakpoints));
CathodeEntropicCoefficient              = zeros(1, numel(CathodeStoichiometryBreakpoints));
ArrheniusReferenceTemperature           = 298.15;               % K
ElectrolyteDiffusionActivationEnergy    = 5000.0501669237065;   % J/mol (Stage 2 Pass A fitted)
ElectrolyteConductivityActivationEnergy = 5000.0501669237065;   % J/mol (Stage 2 Pass A fitted)
ConductivityActivationEnergyAnode       = 0;                    % J/mol
ConductivityActivationEnergyCathode     = 0;                    % J/mol
ChargeTransferActivationEnergyAnode     = 35000;                % J/mol (ID 41: Chen2020)
ChargeTransferActivationEnergyCathode   = 17800;                % J/mol (ID 40: Chen2020)
