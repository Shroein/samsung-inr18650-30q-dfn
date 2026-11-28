function out = samsung_30q_dfn_thermal(I_app, opts)
%SAMSUNG_30Q_DFN_THERMAL Standalone Stage 2 Electro-Thermal DFN Model for
%Samsung INR18650-30Q (pure MATLAB, zero toolboxes required).
%
%   Implements the finite-volume Doyle-Fuller-Newman (DFN / P2D) model with
%   coupled whole-cell lumped thermal energy balance and Arrhenius transport/
%   kinetic scaling, matching `thermal_coupled_v2.py` (Pass A frozen) and
%   `Samsung_30Q_DFN_Thermal_Final_Parameters.xlsx`:
%       m * c_p * dT/dt = I * (U_p(x_p_avg) - U_n(x_n_avg) - V) - h * A_cool * (T - T_amb)
%
%   USAGE:
%     1) Run directly with no arguments (or press F5 in MATLAB) to execute the
%        Stage 2 validation suite across 1C (3 A), 5 A, 10 A, and 15 A at 23 C
%        (automatically overlays `datasheet_curves_clean.csv` if present):
%            samsung_30q_dfn_thermal()
%
%     2) Simulate a constant current [A] (positive = discharge, negative = charge):
%            sol = samsung_30q_dfn_thermal(10.0);
%
%     3) Simulate a custom ambient temperature, initial SOC, or dynamic I(t):
%            opts = struct('T_amb_C', 35.0, 'SOC_init', 1.0, 'dt', 0.5);
%            sol  = samsung_30q_dfn_thermal(3.0, opts);
%
%            opts_chg = struct('T_amb_C', 25.0, 'SOC_init', 0.0, 'dt', 1.0);
%            sol_chg  = samsung_30q_dfn_thermal(-4.0, opts_chg); % 4 A CC charge to 4.2 V
%
%   Requires `samsung_30q_parameters_thermal.m` in the same folder.

    if nargin < 1 || isempty(I_app)
        out = run_stage2_validation_suite();
        return;
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    % Default options
    if ~isfield(opts, 'T_amb_C'),   opts.T_amb_C  = 23.0;  end
    if ~isfield(opts, 'SOC_init'),  opts.SOC_init = 1.0;   end
    if ~isfield(opts, 'Nn'),        opts.Nn       = 20;    end
    if ~isfield(opts, 'Ns'),        opts.Ns       = 20;    end
    if ~isfield(opts, 'Np'),        opts.Np       = 20;    end
    if ~isfield(opts, 'Nrn'),       opts.Nrn      = 20;    end
    if ~isfield(opts, 'Nrp'),       opts.Nrp      = 20;    end
    if ~isfield(opts, 'verbose'),   opts.verbose  = false; end

    % Load frozen Stage 2 Pass A parameters
    if exist('samsung_30q_parameters_thermal', 'file') ~= 2
        error('samsung_30q_dfn_thermal:MissingParams', ...
            'Place samsung_30q_parameters_thermal.m in the same folder as samsung_30q_dfn_thermal.m.');
    end
    params = samsung_30q_parameters_thermal(opts.T_amb_C);

    % Build FVM spatial operators and unit-diffusivity radial operators
    mesh = build_dfn_mesh_thermal(params, opts);

    % Determine simulation horizon and default time step
    if isa(I_app, 'function_handle')
        I_nom = abs(I_app(0.0));
        if I_nom < 1e-3, I_nom = params.Q_nom; end
        I_func = I_app;
    else
        I_nom = abs(double(I_app));
        I_func = @(t) double(I_app);
    end
    if ~isfield(opts, 't_end')
        opts.t_end = 3600.0 * (3.5 / max(I_nom, 0.05));
    end
    if ~isfield(opts, 'dt')
        opts.dt = min(5.0, max(0.25, 3.0 / max(I_nom, 0.1)));
    end

    out = solve_dfn_thermal_schur_bdf2(I_func, params, mesh, opts);
end

%% ========================================================================
%  STAGE 2 VALIDATION SUITE (1C, 5A, 10A, 15A AT 23 C AMBIENT)
%  ========================================================================
function results = run_stage2_validation_suite()
    fprintf('==================================================================================\n');
    fprintf('  Samsung INR18650-30Q Stage 2 Electro-Thermal DFN (Standalone MATLAB)\n');
    fprintf('  Frozen Pass A Parameters | Whole-Cell Lumped Thermal + Arrhenius Coupling\n');
    fprintf('==================================================================================\n');

    params = samsung_30q_parameters_thermal(23.0);
    rates_I   = [3.0,   5.0,   10.0,  15.0];
    rates_dt  = [1.0,   0.5,   0.25,  0.25];
    rates_lbl = {'1C', '5A', '10A', '15A'};

    has_ds = exist('datasheet_curves_clean.csv', 'file') == 2;
    if has_ds
        ds = readtable('datasheet_curves_clean.csv');
    else
        ds = [];
        fprintf('NOTE: datasheet_curves_clean.csv not found in folder; skipping RMSE overlay.\n\n');
    end

    results = struct();
    if has_ds
        fprintf('%-5s | %-13s | %-11s | %-11s | %-14s | %-14s\n', ...
            'Rate', 'Q_sim / ds', 'V RMSE [mV]', 'T RMSE [C]', 'T_end sim/ds', 'PyBaMM V/T');
        fprintf('----------------------------------------------------------------------------------\n');
    else
        fprintf('%-5s | %-10s | %-10s | %-10s | %-10s\n', ...
            'Rate', 'Q_sim [Ah]', 'T_end [C]', 'T_max [C]', 'Runtime [s]');
        fprintf('----------------------------------------------------------------------------------\n');
    end

    for k = 1:numel(rates_I)
        t0 = tic;
        sol = samsung_30q_dfn_thermal(rates_I(k), struct('T_amb_C', 23.0, 'dt', rates_dt(k)));
        elapsed = toc(t0);

        lbl = rates_lbl{k};
        results.sol(k) = sol;
        results.rates{k} = lbl;

        if has_ds
            % Extract datasheet V and T for this rate
            mask_v = strcmp(ds.rate, lbl) & strcmp(ds.kind, 'V');
            mask_t = strcmp(ds.rate, lbl) & strcmp(ds.kind, 'T');
            Qv_ds = ds.capacity_Ah(mask_v); V_ds = ds.value(mask_v);
            Qt_ds = ds.capacity_Ah(mask_t); T_ds = ds.value(mask_t);
            [Qv_ds, iv] = unique(Qv_ds); V_ds = V_ds(iv);
            [Qt_ds, it] = unique(Qt_ds); T_ds = T_ds(it);

            [Q_sim_u, iu] = unique(sol.Q_Ah);
            V_sim_u = sol.V(iu);
            T_sim_u = sol.T_C(iu);

            Q_v_max = min(max(Q_sim_u), max(Qv_ds));
            q_v_grid = Qv_ds(Qv_ds >= min(Q_sim_u) & Qv_ds <= Q_v_max);
            V_rmse = 1000.0 * sqrt(mean((interp1(Q_sim_u, V_sim_u, q_v_grid) - interp1(Qv_ds, V_ds, q_v_grid)).^2));

            Q_t_max = min(max(Q_sim_u), max(Qt_ds));
            q_t_grid = Qt_ds(Qt_ds >= min(Q_sim_u) & Qt_ds <= Q_t_max);
            T_rmse = sqrt(mean((interp1(Q_sim_u, T_sim_u, q_t_grid) - interp1(Qt_ds, T_ds, q_t_grid)).^2));

            results.V_rmse_mV(k) = V_rmse;
            results.T_rmse_C(k)  = T_rmse;

            fprintf('%-5s | %5.3f / %5.3f | %11.1f | %11.2f | %6.1f / %5.1f | %4.1fmV / %4.2fC\n', ...
                lbl, sol.Q_dis_Ah, max(Qv_ds), V_rmse, T_rmse, sol.T_end_C, T_ds(end), ...
                params.ref_pybamm.V_rmse_mV(k), params.ref_pybamm.T_rmse_C(k));
        else
            fprintf('%-5s | %10.4f | %10.2f | %10.2f | %10.2f\n', ...
                lbl, sol.Q_dis_Ah, sol.T_end_C, sol.T_max_C, elapsed);
        end
    end
    fprintf('==================================================================================\n');

    plot_stage2_results(results, ds, has_ds);
end

%% ========================================================================
%  FINITE-VOLUME SPATIAL DISCRETIZATION (UNIT-DIFFUSIVITY SPHERICAL OPERATORS)
%  ========================================================================
function mesh = build_dfn_mesh_thermal(params, opts)
    Nn  = opts.Nn;  Ns  = opts.Ns;  Np  = opts.Np;
    Nrn = opts.Nrn; Nrp = opts.Nrp; Nx  = Nn + Ns + Np;

    mesh = struct('Nn', Nn, 'Ns', Ns, 'Np', Np, 'Nrn', Nrn, 'Nrp', Nrp, 'Nx', Nx);

    dx_n = params.L_n / Nn;
    dx_s = params.L_sep / Ns;
    dx_p = params.L_p / Np;
    mesh.dx_n = dx_n;
    mesh.dx_s = dx_s;
    mesh.dx_p = dx_p;
    mesh.dx   = [repmat(dx_n, Nn, 1); repmat(dx_s, Ns, 1); repmat(dx_p, Np, 1)];

    mesh.x_n   = ((0.5:1:Nn-0.5).' * dx_n);
    mesh.x_sep = params.L_n + ((0.5:1:Ns-0.5).' * dx_s);
    mesh.x_p   = params.L_n + params.L_sep + ((0.5:1:Np-0.5).' * dx_p);
    mesh.x     = [mesh.x_n; mesh.x_sep; mesh.x_p];

    mesh.eps_e   = [repmat(params.eps_e_n, Nn, 1); ...
                    repmat(params.eps_e_sep, Ns, 1); ...
                    repmat(params.eps_e_p, Np, 1)];
    mesh.brugg_e = mesh.eps_e .^ params.b_brugg;

    % Unit-diffusivity spherical FVM operators: A_r(T) = D_s(T) * Ar_unit
    [mesh.Ar_n_unit, mesh.br_n, mesh.r_n, mesh.dr_n, mesh.w_rn] = build_spherical_fvm_unit(Nrn, params.R_n);
    [mesh.Ar_p_unit, mesh.br_p, mesh.r_p, mesh.dr_p, mesh.w_rp] = build_spherical_fvm_unit(Nrp, params.R_p);

    % Solid electronic conduction matrices (temperature-independent sigma_s)
    A_sn = zeros(Nn, Nn);
    A_sn(1, 1) = A_sn(1, 1) + 2.0 * params.sigma_eff_n / dx_n;
    for k = 1:Nn
        if k > 1
            A_sn(k, k)   = A_sn(k, k)   + params.sigma_eff_n / dx_n;
            A_sn(k, k-1) = A_sn(k, k-1) - params.sigma_eff_n / dx_n;
        end
        if k < Nn
            A_sn(k, k)   = A_sn(k, k)   + params.sigma_eff_n / dx_n;
            A_sn(k, k+1) = A_sn(k, k+1) - params.sigma_eff_n / dx_n;
        end
    end
    mesh.A_sn = A_sn;

    A_sp = zeros(Np, Np);
    for k = 1:Np
        if k > 1
            A_sp(k, k)   = A_sp(k, k)   + params.sigma_eff_p / dx_p;
            A_sp(k, k-1) = A_sp(k, k-1) - params.sigma_eff_p / dx_p;
        end
        if k < Np
            A_sp(k, k)   = A_sp(k, k)   + params.sigma_eff_p / dx_p;
            A_sp(k, k+1) = A_sp(k, k+1) - params.sigma_eff_p / dx_p;
        end
    end
    mesh.A_sp = A_sp;
end

function [A_unit, b_vec, r_centers, dr, w_vol] = build_spherical_fvm_unit(Nr, Rs)
    dr = Rs / Nr;
    rf = linspace(0.0, Rs, Nr + 1).';
    r_centers = 0.5 * (rf(1:end-1) + rf(2:end));
    V_shell = (rf(2:end).^3 - rf(1:end-1).^3) / 3.0;
    w_vol   = (rf(2:end).^3 - rf(1:end-1).^3) / (Rs^3);
    A_face  = rf.^2;

    A_unit = zeros(Nr, Nr);
    for k = 1:Nr
        if k > 1
            c_in = A_face(k) / (dr * V_shell(k));
            A_unit(k, k)   = A_unit(k, k)   - c_in;
            A_unit(k, k-1) = A_unit(k, k-1) + c_in;
        end
        if k < Nr
            c_out = A_face(k+1) / (dr * V_shell(k));
            A_unit(k, k)   = A_unit(k, k)   - c_out;
            A_unit(k, k+1) = A_unit(k, k+1) + c_out;
        end
    end
    b_vec = zeros(Nr, 1);
    b_vec(end) = -A_face(end) / V_shell(end);
end

%% ========================================================================
%  COUPLED ELECTRO-THERMAL SCHUR-COMPLEMENT IMPLICIT BDF2 SOLVER
%  ========================================================================
function sol = solve_dfn_thermal_schur_bdf2(I_func, params, mesh, opts)
    Nn  = mesh.Nn;  Ns  = mesh.Ns;  Np  = mesh.Np;
    Nrn = mesh.Nrn; Nrp = mesh.Nrp; Nx  = mesh.Nx;
    dx  = mesh.dx;  dx_n = mesh.dx_n; dx_p = mesh.dx_p;

    % Initial concentrations from SOC_init
    soc0  = opts.SOC_init;
    x_n_0 = params.x_n_0 + soc0 * (params.x_n_100 - params.x_n_0);
    x_p_0 = params.x_p_0 - soc0 * (params.x_p_0 - params.x_p_100);
    cs_n  = repmat(x_n_0 * params.c_n_max, Nn, Nrn);
    cs_p  = repmat(x_p_0 * params.c_p_max, Np, Nrp);
    ce    = repmat(params.c_e_0, Nx, 1);

    T_now = params.T_amb;
    P_prev = 0.0;

    Un0 = params.U_n(x_n_0);
    Up0 = params.U_p(x_p_0);
    z   = [zeros(Nn, 1); repmat(Up0 - Un0, Np, 1); repmat(-Un0, Nx, 1)];

    dt  = opts.dt;
    dt2 = (2.0 / 3.0) * dt;
    I_Nrn = eye(Nrn);
    I_Nrp = eye(Nrp);
    I_Nx  = eye(Nx);

    max_steps = ceil(opts.t_end / dt) + 2;

    % Preallocate output histories
    t_hist       = zeros(max_steps, 1);
    V_hist       = zeros(max_steps, 1);
    I_hist       = zeros(max_steps, 1);
    T_hist       = zeros(max_steps, 1);
    P_hist       = zeros(max_steps, 1);
    Q_hist       = zeros(max_steps, 1);
    SOC_n_hist   = zeros(max_steps, 1);
    SOC_p_hist   = zeros(max_steps, 1);
    ce_hist      = zeros(max_steps, Nx);
    x_nsurf_hist = zeros(max_steps, Nn);
    x_psurf_hist = zeros(max_steps, Np);
    phi_sn_hist  = zeros(max_steps, Nn);
    phi_sp_hist  = zeros(max_steps, Np);
    phi_e_hist   = zeros(max_steps, Nx);

    I_0 = I_func(0.0);
    i_0 = I_0 / params.A_eff;
    j_n = repmat(i_0 / (params.a_n * params.L_n), Nn, 1);
    j_p = repmat(-i_0 / (params.a_p * params.L_p), Np, 1);

    cs_n_old = cs_n;
    cs_p_old = cs_p;
    ce_old   = ce;

    idx_sn = 1:Nn;
    idx_sp = Nn+1:Nn+Np;
    idx_en = Nn+Np+1:Nn+Np+Nn;
    idx_ep = Nn+Np+Nn+Ns+1:Nn+Np+Nx;
    idx_e  = Nn+Np+1:Nn+Np+Nx;

    hA = params.h_conv * params.A_cool;
    t = 0.0;
    Q_Ah = 0.0;
    V_prev = Up0 - Un0;
    T_prev = T_now;
    step_idx = 0;

    while t <= opts.t_end
        I_now = I_func(t);
        i_app = I_now / params.A_eff;

        % Predictor temperature for current step via implicit Euler on lumped ODE
        if step_idx == 0
            T_eff = T_now;
            dt_eff = 0.0;
            cs_n_free = cs_n;
            cs_p_free = cs_p;
            gn = 0.0; gp = 0.0;
            ce_pred = ce;
            rhs_ce_base = ce;
        else
            T_eff = (T_now + (dt / params.C_th) * (P_prev + hA * params.T_amb)) ...
                  / (1.0 + dt * hA / params.C_th);

            if step_idx == 1
                dt_eff = dt;
                cs_n_hist_rhs = cs_n;
                cs_p_hist_rhs = cs_p;
                ce_pred = ce;
                rhs_ce_base = ce;
            else
                dt_eff = dt2;
                cs_n_hist_rhs = (4.0 / 3.0) * cs_n - (1.0 / 3.0) * cs_n_old;
                cs_p_hist_rhs = (4.0 / 3.0) * cs_p - (1.0 / 3.0) * cs_p_old;
                ce_pred = max(2.0 * ce - ce_old, 10.0);
                rhs_ce_base = (4.0 / 3.0) * ce - (1.0 / 3.0) * ce_old;
            end

            % Temperature-dependent radial resolvents at T_eff (20x20 solve)
            Dsn_T = params.D_s_n(T_eff);
            Dsp_T = params.D_s_p(T_eff);
            M_rn = inv(I_Nrn - (dt_eff * Dsn_T) * mesh.Ar_n_unit);
            M_rp = inv(I_Nrp - (dt_eff * Dsp_T) * mesh.Ar_p_unit);
            v_rn = (dt_eff / params.F) * (M_rn * mesh.br_n);
            v_rp = (dt_eff / params.F) * (M_rp * mesh.br_p);
            gn   = 1.5 * v_rn(end) - 0.5 * v_rn(end-1);
            gp   = 1.5 * v_rp(end) - 0.5 * v_rp(end-1);

            cs_n_free = cs_n_hist_rhs * M_rn.';
            cs_p_free = cs_p_hist_rhs * M_rp.';
        end

        cs_surf_n_free = 1.5 * cs_n_free(:, end) - 0.5 * cs_n_free(:, end-1);
        cs_surf_p_free = 1.5 * cs_p_free(:, end) - 0.5 * cs_p_free(:, end-1);
        alpha_F_RT = 0.5 * params.F / (params.R * T_eff);

        % Temperature-dependent electrolyte diffusion matrix
        if step_idx > 0
            De_cell = mesh.brugg_e .* params.D_e(ce_pred, T_eff);
            r_De    = 0.5 * dx ./ De_cell;
            De_face = 1.0 ./ (r_De(1:end-1) + r_De(2:end));
            A_ce    = zeros(Nx, Nx);
            for k = 1:Nx
                if k > 1
                    c_in = De_face(k-1) / (dx(k) * mesh.eps_e(k));
                    A_ce(k, k)   = A_ce(k, k)   - c_in;
                    A_ce(k, k-1) = A_ce(k, k-1) + c_in;
                end
                if k < Nx
                    c_out = De_face(k) / (dx(k) * mesh.eps_e(k));
                    A_ce(k, k)   = A_ce(k, k)   - c_out;
                    A_ce(k, k+1) = A_ce(k, k+1) + c_out;
                end
            end
            M_ce_lhs = I_Nx - dt_eff * A_ce;
        end

        % Coupled implicit Newton solve for potentials z and reaction fluxes j_n, j_p
        for it = 1:25
            if it == 1 || it == 3
                if step_idx > 0
                    j_vol_iter = [params.a_n * j_n; zeros(Ns, 1); params.a_p * j_p];
                    rhs_ce = rhs_ce_base + dt_eff * ((1.0 - params.t_plus) ./ (params.F * mesh.eps_e)) .* j_vol_iter;
                    ce_new = M_ce_lhs \ rhs_ce;
                else
                    ce_new = ce;
                end

                ce_n = max(ce_new(1:Nn), 1.0);
                ce_p = max(ce_new(Nn+Ns+1:end), 1.0);

                kappa_cell = mesh.brugg_e .* params.sigma_e(ce_new, T_eff);
                r_kappa    = 0.5 * dx ./ kappa_cell;
                kappa_face = 1.0 ./ (r_kappa(1:end-1) + r_kappa(2:end));
                A_e        = zeros(Nx, Nx);
                for k = 1:Nx
                    if k > 1
                        A_e(k, k)   = A_e(k, k)   + kappa_face(k-1);
                        A_e(k, k-1) = A_e(k, k-1) - kappa_face(k-1);
                    end
                    if k < Nx
                        A_e(k, k)   = A_e(k, k)   + kappa_face(k);
                        A_e(k, k+1) = A_e(k, k+1) - kappa_face(k);
                    end
                end
                dlnc_e = log(max(ce_new(2:end), 1.0)) - log(max(ce_new(1:end-1), 1.0));
                ie_diff_int = kappa_face .* ((2.0 * params.R * T_eff * (1.0 - params.t_plus) / params.F) * dlnc_e);
                b_e_diff = [ie_diff_int; 0.0] - [0.0; ie_diff_int];
            end

            phi_s_n = z(idx_sn);
            phi_s_p = z(idx_sp);
            phi_e   = z(idx_e);

            % Inner scalar Newton refinement for j_n, j_p with exact product-rule derivative
            for inner = 1:8
                cs_sn = min(max(cs_surf_n_free + gn * j_n, 1e-3), params.c_n_max - 1e-3);
                cs_sp = min(max(cs_surf_p_free + gp * j_p, 1e-3), params.c_p_max - 1e-3);

                j0_n = params.j0_n(ce_n, cs_sn, T_eff);
                j0_p = params.j0_p(ce_p, cs_sp, T_eff);

                Un = params.U_n(cs_sn / params.c_n_max);
                Up = params.U_p(cs_sp / params.c_p_max);

                eta_n = min(max(phi_s_n - phi_e(1:Nn) - Un, -4.0), 4.0);
                eta_p = min(max(phi_s_p - phi_e(Nn+Ns+1:end) - Up, -4.0), 4.0);

                j_bv_n = 2.0 * j0_n .* sinh(alpha_F_RT * eta_n);
                j_bv_p = 2.0 * j0_p .* sinh(alpha_F_RT * eta_p);

                f_jn = j_n - j_bv_n;
                f_jp = j_p - j_bv_p;
                if max(abs(f_jn)) < 1e-11 && max(abs(f_jp)) < 1e-11
                    break;
                end

                dj_deta_n_raw = 2.0 * j0_n * alpha_F_RT .* cosh(alpha_F_RT * eta_n);
                dj_deta_p_raw = 2.0 * j0_p * alpha_F_RT .* cosh(alpha_F_RT * eta_p);

                dUn_dcs = params.dU_n(cs_sn / params.c_n_max) / params.c_n_max;
                dUp_dcs = params.dU_p(cs_sp / params.c_p_max) / params.c_p_max;

                dj_bv_dcs_n = j_bv_n .* (params.c_n_max - 2.0 * cs_sn) ./ (2.0 * cs_sn .* (params.c_n_max - cs_sn)) - dj_deta_n_raw .* dUn_dcs;
                dj_bv_dcs_p = j_bv_p .* (params.c_p_max - 2.0 * cs_sp) ./ (2.0 * cs_sp .* (params.c_p_max - cs_sp)) - dj_deta_p_raw .* dUp_dcs;

                df_djn = 1.0 - dj_bv_dcs_n * gn;
                df_djp = 1.0 - dj_bv_dcs_p * gp;

                j_n = j_n - 0.8 * (f_jn ./ df_djn);
                j_p = j_p - 0.8 * (f_jp ./ df_djp);
            end

            cs_sn = min(max(cs_surf_n_free + gn * j_n, 1e-3), params.c_n_max - 1e-3);
            cs_sp = min(max(cs_surf_p_free + gp * j_p, 1e-3), params.c_p_max - 1e-3);
            j0_n = params.j0_n(ce_n, cs_sn, T_eff);
            j0_p = params.j0_p(ce_p, cs_sp, T_eff);
            Un = params.U_n(cs_sn / params.c_n_max);
            Up = params.U_p(cs_sp / params.c_p_max);
            eta_n = min(max(phi_s_n - phi_e(1:Nn) - Un, -4.0), 4.0);
            eta_p = min(max(phi_s_p - phi_e(Nn+Ns+1:end) - Up, -4.0), 4.0);
            j_bv_n = 2.0 * j0_n .* sinh(alpha_F_RT * eta_n);
            j_bv_p = 2.0 * j0_p .* sinh(alpha_F_RT * eta_p);
            dj_deta_n_raw = 2.0 * j0_n * alpha_F_RT .* cosh(alpha_F_RT * eta_n);
            dj_deta_p_raw = 2.0 * j0_p * alpha_F_RT .* cosh(alpha_F_RT * eta_p);
            dUn_dcs = params.dU_n(cs_sn / params.c_n_max) / params.c_n_max;
            dUp_dcs = params.dU_p(cs_sp / params.c_p_max) / params.c_p_max;
            dj_bv_dcs_n = j_bv_n .* (params.c_n_max - 2.0 * cs_sn) ./ (2.0 * cs_sn .* (params.c_n_max - cs_sn)) - dj_deta_n_raw .* dUn_dcs;
            dj_bv_dcs_p = j_bv_p .* (params.c_p_max - 2.0 * cs_sp) ./ (2.0 * cs_sp .* (params.c_p_max - cs_sp)) - dj_deta_p_raw .* dUp_dcs;

            dj_deta_n = dj_deta_n_raw ./ (1.0 - dj_bv_dcs_n * gn);
            dj_deta_p = dj_deta_p_raw ./ (1.0 - dj_bv_dcs_p * gp);

            j_vol  = [params.a_n * j_n; zeros(Ns, 1); params.a_p * j_p];
            res_sn = mesh.A_sn * phi_s_n + params.a_n * j_n * dx_n;
            res_sp = mesh.A_sp * phi_s_p + params.a_p * j_p * dx_p;
            res_sp(end) = res_sp(end) + i_app;
            res_e  = A_e * phi_e + b_e_diff - j_vol .* dx;

            res = [res_sn; res_sp; res_e];
            if max(abs(res)) < 1e-9
                break;
            end

            % Exact 100x100 Jacobian
            J = zeros(Nn + Np + Nx, Nn + Np + Nx);
            D_jn = diag(params.a_n * dj_deta_n * dx_n);
            D_jp = diag(params.a_p * dj_deta_p * dx_p);

            J(idx_sn, idx_sn) = mesh.A_sn + D_jn;
            J(idx_sn, idx_en) = -D_jn;
            J(idx_sp, idx_sp) = mesh.A_sp + D_jp;
            J(idx_sp, idx_ep) = -D_jp;
            J(idx_e,  idx_e)  = A_e;
            J(idx_en, idx_sn) = -D_jn;
            J(idx_en, idx_en) = J(idx_en, idx_en) + D_jn;
            J(idx_ep, idx_sp) = -D_jp;
            J(idx_ep, idx_ep) = J(idx_ep, idx_ep) + D_jp;

            dz = -J \ res;
            max_dz = max(abs(dz));
            step_scale = 1.0;
            if max_dz > 0.1
                step_scale = 0.1 / max_dz;
            end
            z = z + step_scale * dz;
        end

        % Advance differential electrochemical states
        if step_idx > 0
            cs_n_old = cs_n;
            cs_p_old = cs_p;
            ce_old   = ce;
            cs_n = cs_n_free + j_n * (v_rn.');
            cs_p = cs_p_free + j_p * (v_rp.');
            ce   = ce_new;
            Q_Ah = Q_Ah + 0.5 * (I_hist(step_idx) + I_now) * dt / 3600.0;
        end

        phi_s_n = z(idx_sn);
        phi_s_p = z(idx_sp);
        phi_e   = z(idx_e);

        phi_sn_0 = 0.0;
        phi_sp_L = phi_s_p(end) - 0.5 * dx_p * (i_app / params.sigma_eff_p);
        V_term   = phi_sp_L - phi_sn_0 - I_now * params.R_contact;

        cs_surf_n = 1.5 * cs_n(:, end) - 0.5 * cs_n(:, end-1);
        cs_surf_p = 1.5 * cs_p(:, end) - 0.5 * cs_p(:, end-1);
        x_n_avg   = mean(cs_n * mesh.w_rn) / params.c_n_max;
        x_p_avg   = mean(cs_p * mesh.w_rp) / params.c_p_max;

        % Whole-cell irreversible heat generation P = I * (OCV_bulk - V) >= 0
        P_now = I_now * (params.ocv_bulk(x_n_avg, x_p_avg) - V_term);

        % Corrector temperature update via trapezoidal / implicit Euler energy balance
        if step_idx > 0
            P_mid = 0.5 * (P_prev + P_now);
            T_now = (T_prev + (dt / params.C_th) * (P_mid + hA * params.T_amb)) ...
                  / (1.0 + dt * hA / params.C_th);
        end

        rec = step_idx + 1;
        t_hist(rec)          = t;
        V_hist(rec)          = V_term;
        I_hist(rec)          = I_now;
        T_hist(rec)          = T_now - 273.15;
        P_hist(rec)          = P_now;
        Q_hist(rec)          = Q_Ah;
        SOC_n_hist(rec)      = (x_n_avg - params.x_n_0) / (params.x_n_100 - params.x_n_0);
        SOC_p_hist(rec)      = (params.x_p_0 - x_p_avg) / (params.x_p_0 - params.x_p_100);
        ce_hist(rec, :)      = ce.';
        x_nsurf_hist(rec, :) = (cs_surf_n / params.c_n_max).';
        x_psurf_hist(rec, :) = (cs_surf_p / params.c_p_max).';
        phi_sn_hist(rec, :)  = phi_s_n.';
        phi_sp_hist(rec, :)  = phi_s_p.';
        phi_e_hist(rec, :)   = phi_e.';

        % Voltage cut-off check with linear interpolation at boundary crossing
        if step_idx > 0 && ((I_now > 0 && V_term <= params.V_min) || (I_now < 0 && V_term >= params.V_max))
            V_cut = params.V_min * (I_now > 0) + params.V_max * (I_now < 0);
            frac  = min(max((V_prev - V_cut) / (V_prev - V_term), 0.0), 1.0);
            t_hist(rec) = (t - dt) + frac * dt;
            V_hist(rec) = V_cut;
            Q_hist(rec) = Q_hist(rec - 1) + frac * (Q_Ah - Q_hist(rec - 1));
            T_hist(rec) = (T_prev - 273.15) + frac * ((T_now - 273.15) - (T_prev - 273.15));
            break;
        end

        V_prev   = V_term;
        T_prev   = T_now;
        P_prev   = P_now;
        step_idx = step_idx + 1;
        t        = step_idx * dt;
    end

    sol = struct();
    sol.t            = t_hist(1:rec);
    sol.V            = V_hist(1:rec);
    sol.I            = I_hist(1:rec);
    sol.T_C          = T_hist(1:rec);
    sol.T_K          = T_hist(1:rec) + 273.15;
    sol.P_heat       = P_hist(1:rec);
    sol.Q_Ah         = Q_hist(1:rec);
    sol.Q_dis_Ah     = Q_hist(rec);
    sol.T_end_C      = T_hist(rec);
    sol.T_max_C      = max(T_hist(1:rec));
    sol.SOC_n        = SOC_n_hist(1:rec);
    sol.SOC_p        = SOC_p_hist(1:rec);
    sol.ce           = ce_hist(1:rec, :);
    sol.x_nsurf      = x_nsurf_hist(1:rec, :);
    sol.x_psurf      = x_psurf_hist(1:rec, :);
    sol.phi_sn       = phi_sn_hist(1:rec, :);
    sol.phi_sp       = phi_sp_hist(1:rec, :);
    sol.phi_e        = phi_e_hist(1:rec, :);
    sol.mesh         = mesh;
    sol.params       = params;
end

%% ========================================================================
%  DIAGNOSTIC PLOTTING (2-PANEL VOLTAGE & TEMPERATURE OVERLAY)
%  ========================================================================
function plot_stage2_results(results, ds, has_ds)
    colors = [0.000, 0.447, 0.741; ...
              0.850, 0.325, 0.098; ...
              0.929, 0.694, 0.125; ...
              0.494, 0.184, 0.556];

    fig = figure('Name', 'Stage 2 Standalone MATLAB Electro-Thermal DFN (Samsung 30Q)', ...
                 'Color', 'w', 'Position', [100, 120, 1150, 480]);
    try, theme(fig, 'light'); catch, end

    % Panel 1: Terminal Voltage
    subplot(1, 2, 1); hold on; grid on; box on;
    leg_v = cell(1, numel(results.sol));
    for k = 1:numel(results.sol)
        s = results.sol(k);
        lbl = results.rates{k};
        plot(s.Q_Ah, s.V, '-', 'Color', colors(k, :), 'LineWidth', 1.8);
        if has_ds
            m = strcmp(ds.rate, lbl) & strcmp(ds.kind, 'V');
            plot(ds.capacity_Ah(m), ds.value(m), '.', 'Color', colors(k, :), ...
                'MarkerSize', 6, 'HandleVisibility', 'off');
            leg_v{k} = sprintf('%s (%.1f mV)', lbl, results.V_rmse_mV(k));
        else
            leg_v{k} = sprintf('%s (%.3f Ah)', lbl, s.Q_dis_Ah);
        end
    end
    xlabel('Discharged Capacity [Ah]', 'FontWeight', 'bold');
    ylabel('Terminal Voltage [V]', 'FontWeight', 'bold');
    title('Standalone MATLAB DFN — Voltage (dots = datasheet)');
    ylim([2.5, 4.25]); xlim([0, 3.05]);
    legend(leg_v, 'Location', 'southwest');

    % Panel 2: Cell Temperature
    subplot(1, 2, 2); hold on; grid on; box on;
    leg_t = cell(1, numel(results.sol));
    for k = 1:numel(results.sol)
        s = results.sol(k);
        lbl = results.rates{k};
        plot(s.Q_Ah, s.T_C, '-', 'Color', colors(k, :), 'LineWidth', 1.8);
        if has_ds
            m = strcmp(ds.rate, lbl) & strcmp(ds.kind, 'T');
            plot(ds.capacity_Ah(m), ds.value(m), '.', 'Color', colors(k, :), ...
                'MarkerSize', 6, 'HandleVisibility', 'off');
            leg_t{k} = sprintf('%s (%.2f ^oC)', lbl, results.T_rmse_C(k));
        else
            leg_t{k} = sprintf('%s (T_{end}=%.1f ^oC)', lbl, s.T_end_C);
        end
    end
    xlabel('Discharged Capacity [Ah]', 'FontWeight', 'bold');
    ylabel('Cell Temperature [^oC]', 'FontWeight', 'bold');
    title('Standalone MATLAB DFN — Temperature (dots = datasheet)');
    ylim([20, 90]); xlim([0, 3.05]);
    legend(leg_t, 'Location', 'northwest');
end
