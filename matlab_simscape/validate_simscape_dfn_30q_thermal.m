%% Stage 2 Electro-Thermal Simscape Battery Validation (1C, 5A, 10A, 15A)
% 1) Copies MathWorks' DFN.slx -> DFN_Samsung30Q_Thermal.slx
% 2) Automatically configures the Convective Heat Transfer block (if present)
%    with CoolingArea = 4.225e-3 m^2 and ConvectionHeatTransferCoefficient = 13.88 W/(m^2*K)
% 3) Runs 1C, 5A, 10A, and 15A discharges and compares Voltage & Temperature
%    against datasheet_curves_clean.csv in crisp light-theme plots.
%
% Place in the same folder as DFN.slx, DFNParameterSet_Samsung30Q_Thermal.m,
% and datasheet_curves_clean.csv, then run:
%   validate_simscape_dfn_30q_thermal

clearvars -except dfnOut;
srcModel = "DFN";
thmModel = "DFN_Samsung30Q_Thermal";

if ~bdIsLoaded(thmModel)
    if exist(thmModel + ".slx", "file") == 4
        load_system(thmModel);
    else
        if ~bdIsLoaded(srcModel), load_system(srcModel); end
        save_system(srcModel, thmModel);
        close_system(srcModel, 0);
    end
end

% Load Stage 2 frozen thermal parameters into base workspace
evalin('base', 'run("DFNParameterSet_Samsung30Q_Thermal.m");');

% Auto-configure a Convective Heat Transfer block if the model has one. The bundled
% DFN_Samsung30Q_Thermal.slx uses a Thermal Resistance block instead (see README), so
% nothing is changed or printed in that case.
conv_blks = find_system(thmModel, 'LookUnderMasks', 'all', 'FollowLinks', 'on', ...
    'Regexp', 'on', 'ReferenceBlock', 'convective');
if ~isempty(conv_blks)
    for b = 1:numel(conv_blks)
        set_param(conv_blks{b}, 'area', 'CoolingArea', 'heat_tr_coeff', 'ConvectionHeatTransferCoefficient');
    end
    save_system(thmModel);
    fprintf('Configured Convective Heat Transfer block(s) with A=4.225e-3 m^2, h=13.88 W/(m^2*K).\n');
end

% Datasheet curves are optional: the CSV is not distributed (see data/README.md).
% Without it, the simulations still run and plot; the datasheet overlay and RMSE are skipped.
has_ds = exist('datasheet_curves_clean.csv', 'file') == 2;
if has_ds
    ds = readtable('datasheet_curves_clean.csv');
else
    ds = [];
    fprintf('NOTE: datasheet_curves_clean.csv not found; skipping datasheet overlay and RMSE.\n');
end

tests = struct( ...
    'rate',  {'1C',  '5A',  '10A',  '15A'}, ...
    'I_sim', {-3.0,  -5.0,  -10.0,  -15.0}, ...
    't_end', {3495,  2090,   1040,    690} ...
);

fig = figure('Name', 'Stage 2 Simscape Battery DFN vs. Samsung 30Q Datasheet (23 C)', ...
             'Color', 'w', 'Position', [80, 80, 1220, 520]);
theme(fig, 'light');
colors = lines(numel(tests));

fprintf('=========================================================================================\n');
fprintf('  Stage 2 Simscape Battery DFN (Pass A Thermal) vs. Samsung 30Q Datasheet (23 C)\n');
fprintf('=========================================================================================\n');
if has_ds
    fprintf('%-6s | %-15s | %-11s | %-10s | %-16s\n', ...
        'Rate', 'Q_sim/ds [Ah]', 'V RMSE [mV]', 'T RMSE [C]', 'T_end sim/ds [C]');
else
    fprintf('%-6s | %-11s | %-10s\n', 'Rate', 'Q_sim [Ah]', 'T_end [C]');
end
fprintf('-----------------------------------------------------------------------------------------\n');

for k = 1:numel(tests)
    r = tests(k).rate;
    assignin('base', 'Current', tests(k).I_sim);
    assignin('base', 'SimulationTime', tests(k).t_end);
    simOut = sim(thmModel);

    [t, V, I_val, T_K] = extract_dfn_signals(simOut);
    Q_all = cumtrapz(t, abs(I_val)) / 3600.0;

    idx_cut = find(V <= 2.5, 1, 'first');
    if ~isempty(idx_cut) && idx_cut > 1
        frac = (V(idx_cut-1) - 2.5) / (V(idx_cut-1) - V(idx_cut));
        Q_sim = [Q_all(1:idx_cut-1); Q_all(idx_cut-1) + frac*(Q_all(idx_cut) - Q_all(idx_cut-1))];
        V_sim = [V(1:idx_cut-1); 2.5];
        T_sim = [T_K(1:idx_cut-1); T_K(idx_cut-1) + frac*(T_K(idx_cut) - T_K(idx_cut-1))] - 273.15;
    else
        Q_sim = Q_all;
        V_sim = V;
        T_sim = T_K - 273.15;
    end

    if has_ds
        % Datasheet V and T
        subV = ds(strcmp(ds.rate, r) & strcmp(ds.kind, 'V'), :);
        subT = ds(strcmp(ds.rate, r) & strcmp(ds.kind, 'T'), :);
        [Qv, ov] = sort(subV.capacity_Ah); Vd = subV.value(ov);
        [Qt, ot] = sort(subT.capacity_Ah); Td = subT.value(ot);

        [Qu, ia] = unique(Q_sim);
        Vu = V_sim(ia); Tu = T_sim(ia);
        V_int = interp1(Qu, Vu, Qv, 'linear', 2.5);
        T_int = interp1(Qu, Tu, Qt, 'linear', Tu(end));
        v_rmse = sqrt(mean((V_int - Vd).^2)) * 1000.0;
        t_rmse = sqrt(mean((T_int - Td).^2));

        fprintf('%-6s | %5.3f / %5.3f   | %8.1f    | %7.2f    | %5.1f / %5.1f\n', ...
            r, Q_sim(end), Qv(end), v_rmse, t_rmse, T_sim(end), Td(end));
        lblV = sprintf('%s (%.1f mV)', r, v_rmse);
        lblT = sprintf('%s (%.2f ^\\circC)', r, t_rmse);
    else
        fprintf('%-6s | %8.3f    | %7.1f\n', r, Q_sim(end), T_sim(end));
        lblV = r;
        lblT = r;
    end

    subplot(1, 2, 1); hold on; grid on; box on;
    if has_ds
        plot(Qv, Vd, '.', 'Color', colors(k, :), 'MarkerSize', 6, 'HandleVisibility', 'off');
    end
    plot(Q_sim, V_sim, '-', 'Color', colors(k, :), 'LineWidth', 2.0, 'DisplayName', lblV);

    subplot(1, 2, 2); hold on; grid on; box on;
    if has_ds
        plot(Qt, Td, '.', 'Color', colors(k, :), 'MarkerSize', 6, 'HandleVisibility', 'off');
    end
    plot(Q_sim, T_sim, '-', 'Color', colors(k, :), 'LineWidth', 2.0, 'DisplayName', lblT);
end
fprintf('=========================================================================================\n');

sfx = '';
if has_ds, sfx = ' (dots = datasheet)'; end

subplot(1, 2, 1);
xlabel('Discharged Capacity [Ah]', 'FontWeight', 'bold');
ylabel('Terminal Voltage [V]', 'FontWeight', 'bold');
title(['Simscape Battery DFN — Voltage' sfx], 'FontWeight', 'bold');
ylim([2.5, 4.25]); xlim([0, 3.05]); legend('Location', 'southwest');

subplot(1, 2, 2);
xlabel('Discharged Capacity [Ah]', 'FontWeight', 'bold');
ylabel('Cell Temperature [^\circC]', 'FontWeight', 'bold');
title(['Simscape Battery DFN — Temperature' sfx], 'FontWeight', 'bold');
xlim([0, 3.05]); legend('Location', 'northwest');

function [t, V, I_val, T_K] = extract_dfn_signals(simOut)
    w_names = simOut.who;
    simlogObj = [];
    for i = 1:numel(w_names)
        cand = simOut.get(w_names{i});
        if isa(cand, 'simscape.logging.Node')
            simlogObj = cand;
            break;
        end
    end
    children = childIds(simlogObj);
    dfnNode = [];
    for i = 1:numel(children)
        if contains(children{i}, 'BatteryDFN', 'IgnoreCase', true) || contains(children{i}, 'DFN', 'IgnoreCase', true)
            dfnNode = simlogObj.child(children{i});
            break;
        end
    end
    t     = dfnNode.batteryVoltage.series.time;
    V     = dfnNode.batteryVoltage.series.values('V');
    I_val = dfnNode.batteryCurrent.series.values('A');
    T_K   = dfnNode.batteryTemperature.series.values('K');
end
