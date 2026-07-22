classdef BS_PileUQApp < matlab.apps.AppBase

    properties (Access = public)
        UIFigure                     matlab.ui.Figure
        MainGrid                     matlab.ui.container.GridLayout
        TitleLabel                   matlab.ui.control.Label
        InputPanel                   matlab.ui.container.Panel
        InputGrid                    matlab.ui.container.GridLayout

        % Pile parameters
        DiameterEditField            matlab.ui.control.NumericEditField
        LengthEditField              matlab.ui.control.NumericEditField
        FreeLengthEditField          matlab.ui.control.NumericEditField
        ElasticModulusEditField      matlab.ui.control.NumericEditField
        InertiaEditField             matlab.ui.control.NumericEditField
        SegFactorEditField           matlab.ui.control.NumericEditField

        % Soil primary parameters
        SuInterceptEditField         matlab.ui.control.NumericEditField
        SuSlopeEditField             matlab.ui.control.NumericEditField
        COVEditField                 matlab.ui.control.NumericEditField
        DependencyLengthEditField    matlab.ui.control.NumericEditField
        SplineDegreeEditField        matlab.ui.control.NumericEditField

        % Soil secondary parameters
        GsSuRatioEditField           matlab.ui.control.NumericEditField
        RhoGsEditField               matlab.ui.control.NumericEditField
        RhoOmegaEditField            matlab.ui.control.NumericEditField

        % Load
        LoadTypeDropDown             matlab.ui.control.DropDown
        LoadValueEditField           matlab.ui.control.NumericEditField

        % LHS
        NumSamplesEditField          matlab.ui.control.NumericEditField

        % Measurement table
        MeasurementTable             matlab.ui.control.Table

        % Buttons
        RunButton                    matlab.ui.control.Button
        StopButton                   matlab.ui.control.Button
        ResetButton                  matlab.ui.control.Button   % 新增重置按钮

        % Status
        StatusLabel                  matlab.ui.control.Label
        ComputationTimeLabel         matlab.ui.control.Label
        ProgressLabel                matlab.ui.control.Label

        % Output Panel
        OutputPanel                  matlab.ui.container.Panel
        OutputGrid                   matlab.ui.container.GridLayout

        % Geometry axes
        GeometryAxes                 matlab.ui.control.UIAxes

        % Field Bounds section
        FieldBoundsGrid              matlab.ui.container.GridLayout
        Axes_su                      matlab.ui.control.UIAxes
        Axes_Gs                      matlab.ui.control.UIAxes
        Axes_omega                   matlab.ui.control.UIAxes

        % Realization section
        RealGrid                     matlab.ui.container.GridLayout
        RealizationAxes_su           matlab.ui.control.UIAxes
        RealizationAxes_Gs           matlab.ui.control.UIAxes
        RealizationAxes_omega        matlab.ui.control.UIAxes

        % Response bounds text area
        ResponseTextArea             matlab.ui.control.TextArea

        StopFlag                     logical = false
    end

    methods (Access = private)

        % ---------- 区间场生成 ----------
        function [z, su_lower, su_upper, c_su, B, xi_fixed_vals, is_fixed, r_su_nominal] = ...
                BSplineIntervalField(app, z_max, c_fun, COV, r_d, k, z_meas, h_meas)
            % 生成 B 样条基函数和节点
            nz = 500; z = linspace(0, z_max, nz)'; c_su = c_fun(z); r_su_nominal = COV * c_su;
            delta_t = 2 * r_d / (k + 1); extra = k * delta_t;
            knots = (0 - extra) : delta_t : (z_max + extra); N = length(knots) - k - 1;
            B = zeros(nz, N);
            for i = 1:N, coefs = zeros(1,N); coefs(i)=1; sp = spmak(knots,coefs); B(:,i) = fnval(sp,z)'; end

            % ---------- 全局联立求解局部约束 ----------
            xi_fixed = nan(N,1);
            if ~isempty(z_meas) && ~isempty(h_meas)
                active_all = [];
                for j = 1:length(z_meas)
                    x0 = z_meas(j);
                    idx = find(knots <= x0, 1, 'last');
                    m = max(1, min(idx - k, N - k));
                    active = m : m+k;
                    active_all = union(active_all, active);
                end
                n_active = length(active_all);
                C = zeros(length(z_meas), n_active);
                rhs_vec = zeros(length(z_meas), 1);
                for j = 1:length(z_meas)
                    x0 = z_meas(j); h0 = h_meas(j);
                    b_active = zeros(1, n_active);
                    for ii = 1:n_active
                        coefs = zeros(1,N); coefs(active_all(ii)) = 1;
                        sp = spmak(knots, coefs);
                        b_active(ii) = fnval(sp, x0);
                    end
                    C(j, :) = b_active;
                    rhs_vec(j) = (h0 - c_fun(x0)) / (COV * c_fun(x0));
                end
                % 最小二乘解（严格通过所有约束点）
                xi_active = C' * ((C * C') \ rhs_vec);
                xi_fixed(active_all) = xi_active;
            end

            is_fixed = ~isnan(xi_fixed); xi_fixed_vals = xi_fixed(is_fixed);
            B_fixed = B(:,is_fixed); B_free = B(:,~is_fixed);
            fixed_contrib = B_fixed * xi_fixed_vals; sum_abs_free = sum(abs(B_free),2);
            su_upper = c_su + r_su_nominal .* (fixed_contrib + sum_abs_free);
            su_lower = c_su + r_su_nominal .* (fixed_contrib - sum_abs_free);
            su_lower = max(su_lower, 1e-5);
        end

        % ---------- 竖向求解器 ----------
        function [s0, s_tip] = solve_pile_response_vertical(~, su, Gs, omega, Fv, pile_params)
            su = su(:); Gs = Gs(:); omega = omega(:);
            L = pile_params.L; e = pile_params.e; d = pile_params.d;
            EA = pile_params.EA; h = pile_params.h;
            n0 = round(e / h); n1 = round(L / h);
            su_embed = su(n0+1:end); Gs_embed = Gs(n0+1:end); omega_embed = omega(n0+1:end);
            su_embed = max(su_embed, 1e-5); Gs_embed = max(Gs_embed, 1e-5);
            omega_embed = max(min(omega_embed, 1), 0);
            tau_u = omega_embed .* su_embed;
            A_pile = pi * d^2 / 4;
            kt_ini = 1.25 * Gs_embed ./ d;
            kb_ini = 16 * Gs_embed(end) / (pi * d);
            max_iter = 100; tol = 1e-4; relax = 0.5;
            s_embed = zeros(n1+1, 1); kt = kt_ini; kb = kb_ini;
            for iter = 1:max_iter
                T_sum = eye(2);
                for i = 1:n1
                    alpha = sqrt(kt(i) * pi * d / EA); alpha = max(alpha, 1e-5);
                    lh = alpha * h;
                    U = [cosh(lh), -sinh(lh)/(alpha*EA); -alpha*EA*sinh(lh), cosh(lh)];
                    T_sum = U * T_sum;
                end
                A_mat = [T_sum(1,1), -1; T_sum(2,1), -kb * A_pile];
                b_vec = [-T_sum(1,2)*Fv; -T_sum(2,2)*Fv];
                if rcond(A_mat) < 1e-12, A_mat = A_mat + 1e-8 * eye(2); end
                X = A_mat \ b_vec; s0 = X(1); s_tip = X(2);
                s_embed_new = zeros(n1+1, 1); s_embed_new(end) = s_tip;
                X_cur = [s0; Fv];
                for i = 1:n1
                    alpha = sqrt(kt(i) * pi * d / EA); alpha = max(alpha, 1e-5);
                    U = [cosh(alpha*h), -sinh(alpha*h)/(alpha*EA); -alpha*EA*sinh(alpha*h), cosh(alpha*h)];
                    X_cur = U * X_cur; s_embed_new(i+1) = X_cur(1);
                end
                err = norm(s_embed_new - s_embed) / (norm(s_embed_new) + 1e-10);
                s_embed = s_embed_new;
                if err < tol, break; end
                for i = 1:n1
                    tau_mob = min(abs(s_embed(i)) * kt(i), tau_u(i));
                    kt_new = tau_mob / max(abs(s_embed(i)), 1e-10);
                    kt(i) = relax * kt_new + (1-relax) * kt(i);
                end
                q_mob = min(abs(s_tip) * kb, 9 * su_embed(end));
                kb_new = q_mob / max(abs(s_tip), 1e-10);
                kb = relax * kb_new + (1-relax) * kb;
                kt = max(kt, 1e-3); kb = max(kb, 1e-3);
            end
        end

        % ---------- 水平求解器 ----------
        function [y0, theta0, Mmax, Mmax_depth] = solve_pile_response_full(~, su, Gs, omega, H, pile_params)
            su = su(:); Gs = Gs(:); omega = omega(:);
            M0 = 0;     
            L = pile_params.L; e = pile_params.e; d = pile_params.d;
            EI = pile_params.EI; h = pile_params.h; miu_s = 0.5;
            n0 = round(e/h); n1 = round(L/h); n_total = n0 + n1 + 1;
            su_embed = su(n0+1:end); Gs_embed = Gs(n0+1:end); omega_embed = omega(n0+1:end);
            su_embed = max(su_embed, 1e-5); Gs_embed = max(Gs_embed, 1e-5);
            Es = 2*(1+miu_s)*Gs_embed;
            Np0 = 2 + 1.5*omega_embed; lamda_p = 0.55 - 0.15*omega_embed;
            A = asin(omega_embed); Npu = pi + 2*A + 2*cos(A) + 4*(cos(A/2)+sin(A/2));
            z_rel = ((1:n1+1)'-1)*h;
            Np = Npu - (Npu - Np0) .* exp(-lamda_p .* z_rel / d);
            Pu = Np .* su_embed * d;
            k0h = 22.4 * Es .* 0.5 / 1.5 / 1 ./ (2*log(2*L/d) - 0.443);
            kh = max(k0h, 1e-3); y_embed = zeros(size(su_embed));
            max_iter = 100; tol = 1e-4; relax = 0.5;
            for iter = 1:max_iter
                lamda = (kh / (4*EI)).^0.25; lamda = max(lamda, 1e-5);
                T_cell = cell(n1,1); T_sum = eye(4);
                for i = 1:n1
                    lh = lamda(i)*h;
                    C1 = cos(lh)*cosh(lh); C2 = cos(lh)*sinh(lh)+sin(lh)*cosh(lh);
                    C3 = sin(lh)*sinh(lh); C4 = cos(lh)*sinh(lh)-sin(lh)*cosh(lh);
                    T = zeros(4);
                    T(1,1) = C1; T(1,2) = C2/(2*lamda(i)); T(1,3) = C3/(2*lamda(i)^2*EI); T(1,4) = C4/(4*lamda(i)^3*EI);
                    T(2,1) = -lamda(i)*C4; T(2,2) = C1; T(2,3) = C2/(2*lamda(i)*EI); T(2,4) = C3/(2*lamda(i)^2*EI);
                    T(3,1) = -2*lamda(i)^2*EI*C3; T(3,2) = -lamda(i)*EI*C4; T(3,3) = C1; T(3,4) = C2/(2*lamda(i));
                    T(4,1) = -2*lamda(i)^3*EI*C2; T(4,2) = -2*lamda(i)^2*EI*C3; T(4,3) = -lamda(i)*C4; T(4,4) = C1;
                    T_cell{i} = T; T_sum = T * T_sum;
                end
                A_mat = [T_sum(3,1), T_sum(3,2); T_sum(4,1), T_sum(4,2)];
                b = -[T_sum(3,3); T_sum(4,3)] * M0 - [T_sum(3,4); T_sum(4,4)] * H;
                if rcond(A_mat) < 1e-12, A_mat = A_mat + 1e-8 * eye(2); end
                X = A_mat \ b; y0 = X(1); theta0 = X(2);
                X_cur = [y0; theta0; M0; H];
                y = zeros(n_total,1); theta = zeros(n_total,1); M = zeros(n_total,1); Q = zeros(n_total,1);
                y(1) = X_cur(1); theta(1) = X_cur(2); M(1) = X_cur(3); Q(1) = X_cur(4);
                for i = 1:n1
                    X_cur = T_cell{i} * X_cur;
                    y(i+1) = X_cur(1); theta(i+1) = X_cur(2); M(i+1) = X_cur(3); Q(i+1) = X_cur(4);
                end
                y_embed_new = y(n0+1:end); err = norm(y_embed_new - y_embed) / (norm(y_embed_new)+1e-10);
                y_embed = y_embed_new; if err < tol, break; end
                for i = 1:n1
                    kh_new = 1 / (abs(y_embed(i))/Pu(i) + 1/k0h(i));
                    kh(i) = relax * kh_new + (1-relax) * kh(i);
                end
                kh = max(kh, 1e-3);
            end
            y0 = real(y0); theta0 = real(theta0); M = real(M);
            [Mmax, idx] = max(abs(M));
            Mmax_depth = (idx-1) * h;
        end

        % ---------- 绘图函数 ----------
        function plotGeometry(app)
            D = app.DiameterEditField.Value; L = app.LengthEditField.Value;
            e = app.FreeLengthEditField.Value; F = app.LoadValueEditField.Value;
            load_type = app.LoadTypeDropDown.Value;
            cla(app.GeometryAxes); hold(app.GeometryAxes, 'on');
            plot(app.GeometryAxes, [-D*5, D*5], [0, 0], 'k-', 'LineWidth', 2);
            x_pile = [-D/2, D/2, D/2, -D/2, -D/2];
            y_pile = [-e, -e, L, L, -e];
            fill(app.GeometryAxes, x_pile, y_pile, [0.7 0.7 0.7], 'EdgeColor', 'k', 'LineWidth', 1.5);
            if strcmp(load_type, 'Vertical')
                quiver(app.GeometryAxes, 0, -e-1.5, 0, 1.5, 'r', 'LineWidth', 2, 'MaxHeadSize', 0.8);
            else
                quiver(app.GeometryAxes, -2, -e, 2, 0, 'r', 'LineWidth', 2, 'MaxHeadSize', 0.8);
            end
            set(app.GeometryAxes, 'YDir', 'reverse'); axis(app.GeometryAxes, 'equal');
            xlim(app.GeometryAxes, [-D*5, D*5]); ylim(app.GeometryAxes, [-e-2.5, L+1]);
            xlabel(app.GeometryAxes, 'x (m)'); ylabel(app.GeometryAxes, 'Depth (m)');
            title(app.GeometryAxes, 'Pile Geometry and Loading'); 
            grid(app.GeometryAxes, 'on'); box(app.GeometryAxes, 'on');
            hold(app.GeometryAxes, 'off');
        end

        function plotFieldBounds(app, z_field, su_lower, su_upper, c_su, Gs_lower, Gs_upper, c_Gs, omega_lower, omega_upper, c_omega)
            Gs_lower = Gs_lower / 1000;
            Gs_upper = Gs_upper / 1000;
            c_Gs = c_Gs / 1000;
            axes = {app.Axes_su, app.Axes_Gs, app.Axes_omega};
            lowers = {su_lower, Gs_lower, omega_lower};
            uppers = {su_upper, Gs_upper, omega_upper};
            centers = {c_su, c_Gs, c_omega};
            labels = {'s_u (kPa)', 'G_s (MPa)', 'ω'};
            colors = {[0.7 0.85 1], [0.7 1 0.7], [1 0.85 0.7]};
            for k = 1:3
                cla(axes{k}); hold(axes{k}, 'on');
                fill(axes{k}, [lowers{k}; flipud(uppers{k})], [z_field; flipud(z_field)], colors{k}, ...
                    'EdgeColor', 'none', 'FaceAlpha', 0.5);
                plot(axes{k}, centers{k}, z_field, 'b-', 'LineWidth', 2);
                plot(axes{k}, lowers{k}, z_field, 'r--', 'LineWidth', 1);
                plot(axes{k}, uppers{k}, z_field, 'r--', 'LineWidth', 1);
                set(axes{k}, 'YDir', 'reverse');
                axes{k}.XAxisLocation = 'top';
                xlabel(axes{k}, labels{k}); ylabel(axes{k}, 'Depth (m)');
                title(axes{k}, ''); 
                grid(axes{k}, 'on'); box(axes{k}, 'on');
                hold(axes{k}, 'off');
            end
        end

        function plotRealization(app, su_profile, Gs_profile, omega_profile, z_nodes)
            Gs_profile = Gs_profile / 1000;
            axes = {app.RealizationAxes_su, app.RealizationAxes_Gs, app.RealizationAxes_omega};
            data = {su_profile, Gs_profile, omega_profile};
            labels = {'s_u (kPa)', 'G_s (MPa)', 'ω'};
            cmaps = {parula, parula, parula};
            for k = 1:3
                cla(axes{k});
                imagesc(axes{k}, 1, z_nodes, data{k}(:));
                set(axes{k}, 'YDir', 'reverse');
                colormap(axes{k}, cmaps{k});
                axes{k}.XTick = [];
                axes{k}.XLabel.String = '';
                axes{k}.YLabel.String = 'Depth (m)';
                axes{k}.Title.String = labels{k};
                axes{k}.FontSize = 11;
                axes{k}.Box = 'on';
                xlim(axes{k}, [0.5 1.5]);
                ylim(axes{k}, [0 max(z_nodes)]);
                colorbar(axes{k});
            end
        end

        function displayResponseBounds(app, all_responses, load_type)
            if strcmp(load_type, 'Vertical')
                s0_vals = all_responses.s0;
                txt = sprintf('Vertical Load Analysis\n\n   Settlement s0 bounds:\n');
                txt = [txt, sprintf('     Lower: %.4f m\n', min(s0_vals))];
                txt = [txt, sprintf('     Upper: %.4f m\n', max(s0_vals))];
            else
                y0 = all_responses.y0; theta0 = all_responses.theta0;
                Mmax = all_responses.Mmax; depth = all_responses.Mmax_depth;
                txt = sprintf('Lateral Load Analysis\n\n');
                txt = [txt, sprintf('   Pile head displacement y0:\n')];
                txt = [txt, sprintf('     Lower: %.4f m\n', min(y0))];
                txt = [txt, sprintf('     Upper: %.4f m\n', max(y0))];
                txt = [txt, sprintf('\n   Pile head rotation θ0:\n')];
                txt = [txt, sprintf('     Lower: %.6f rad\n', min(theta0))];
                txt = [txt, sprintf('     Upper: %.6f rad\n', max(theta0))];
                txt = [txt, sprintf('\n   Maximum bending moment Mmax:\n')];
                txt = [txt, sprintf('     Lower: %.2f kN·m\n', min(Mmax))];
                txt = [txt, sprintf('     Upper: %.2f kN·m\n', max(Mmax))];
                txt = [txt, sprintf('\n   Depth of Mmax:\n')];
                txt = [txt, sprintf('     Lower: %.2f m\n', min(depth))];
                txt = [txt, sprintf('     Upper: %.2f m\n', max(depth))];
            end
            app.ResponseTextArea.Value = txt;
            app.ResponseTextArea.FontSize = 14;
            app.ResponseTextArea.FontName = 'Monospaced';
            app.ResponseTextArea.Editable = 'on';
        end

        % ---------- 主分析 ----------
        function runAnalysis(app, ~)
            app.StopFlag = false;
            app.RunButton.Enable = 'off'; app.StopButton.Enable = 'on';
            app.StatusLabel.Text = 'Computing...'; 
            app.ProgressLabel.Text = 'Progress: 0%';
            drawnow;
            tStart = tic;
            try
                z_max = app.LengthEditField.Value;
                c_fun = @(z) app.SuInterceptEditField.Value + app.SuSlopeEditField.Value * z;
                COV = app.COVEditField.Value;
                r_d = app.DependencyLengthEditField.Value;
                k_bspline = app.SplineDegreeEditField.Value;

                rawData = app.MeasurementTable.Data;
                z_meas = []; h_meas = [];
                if ~isempty(rawData)
                    for idx = 1:size(rawData,1)
                        z_val = rawData(idx,1);
                        h_val = rawData(idx,2);
                        if ~isnan(z_val) && ~isnan(h_val) && z_val >= 0 && h_val > 0
                            z_meas(end+1) = z_val;
                            h_meas(end+1) = h_val;
                        end
                    end
                end

                rho_Gs = app.RhoGsEditField.Value; rho_omega = app.RhoOmegaEditField.Value;
                eta_Gs = app.GsSuRatioEditField.Value;
                L = app.LengthEditField.Value; e = app.FreeLengthEditField.Value;
                D = app.DiameterEditField.Value;
                Ep = app.ElasticModulusEditField.Value * 1e6;
                I_p = app.InertiaEditField.Value; EI = Ep * I_p;
                EA = Ep * (pi * D^2 / 4);
                F = app.LoadValueEditField.Value; load_type = app.LoadTypeDropDown.Value;
                h = app.SegFactorEditField.Value * L;
                if h <= 0, h = 0.001 * L; end
                N_s = app.NumSamplesEditField.Value;

                [z_field, su_lower, su_upper, c_su_original, B, xi_fixed_vals, is_fixed, r_su_nominal] = ...
                    BSplineIntervalField(app, z_max, c_fun, COV, r_d, k_bspline, z_meas, h_meas);

                actual_c_su = (su_lower + su_upper) / 2;
                actual_r_su = (su_upper - su_lower) / 2;
                nz = length(z_field); N_basis = size(B,2);
                free_idx = find(~is_fixed); n_free = length(free_idx); xi_fixed = xi_fixed_vals;

                actual_c_Gs = eta_Gs * actual_c_su;
                actual_r_Gs = eta_Gs * actual_r_su;
                actual_c_omega = zeros(nz,1); actual_r_omega = zeros(nz,1);
                for iz = 1:nz
                    su_center = max(actual_c_su(iz), 1e-5);
                    su_radius = actual_r_su(iz);
                    om_low = min(0.21 + 26/(su_center+su_radius), 1);
                    om_high = min(0.21 + 26/max(su_center-su_radius,1e-5), 1);
                    actual_c_omega(iz) = (om_low+om_high)/2;
                    actual_r_omega(iz) = (om_high-om_low)/2;
                end

                n0 = round(e/h); n1 = round(L/h); n_total = n0 + n1 + 1;
                z_nodes = zeros(n_total,1);
                for i = 1:n_total, z_nodes(i) = (i-n0-1)*h; end

                xi_samples = 2*rand(N_s, n_free) - 1;
                su_samples = zeros(N_s, n_total); Gs_samples = zeros(N_s, n_total); omega_samples = zeros(N_s, n_total);
                for s = 1:N_s
                    if app.StopFlag, break; end
                    xi_su_free = xi_samples(s,:)'; u_Gs_free = 2*rand(n_free,1)-1; u_omega_free = 2*rand(n_free,1)-1;
                    xi_Gs_free = rho_Gs*xi_su_free + sqrt(1-rho_Gs^2)*u_Gs_free;
                    xi_omega_free = rho_omega*xi_su_free + sqrt(1-rho_omega^2)*u_omega_free;
                    xi_su_full = zeros(N_basis,1); xi_Gs_full = zeros(N_basis,1); xi_omega_full = zeros(N_basis,1);
                    xi_su_full(is_fixed)=xi_fixed; xi_Gs_full(is_fixed)=xi_fixed; xi_omega_full(is_fixed)=xi_fixed;
                    xi_su_full(free_idx)=xi_su_free; xi_Gs_full(free_idx)=xi_Gs_free; xi_omega_full(free_idx)=xi_omega_free;
                    su_field = actual_c_su + actual_r_su.*(B*xi_su_full);
                    Gs_field = actual_c_Gs + actual_r_Gs.*(B*xi_Gs_full);
                    omega_field = actual_c_omega + actual_r_omega.*(B*xi_omega_full);
                    su_field = max(su_field,1e-5); Gs_field = max(Gs_field,1e-5); omega_field = max(min(omega_field,1),0);
                    su_samples(s,:) = interp1(z_field, su_field, z_nodes, 'linear','extrap');
                    Gs_samples(s,:) = interp1(z_field, Gs_field, z_nodes, 'linear','extrap');
                    omega_samples(s,:) = interp1(z_field, omega_field, z_nodes, 'linear','extrap');
                end
                su_samples = max(su_samples,1e-5); Gs_samples = max(Gs_samples,1e-5); omega_samples = max(min(omega_samples,1),0);

                pile_params.L = L; pile_params.e = e; pile_params.d = D; pile_params.h = h;
                all_responses = struct('s0',[],'y0',[],'theta0',[],'Mmax',[],'Mmax_depth',[]);
                
                % 进度基于响应计算循环
                totalCount = size(su_samples,1);
                for idx = 1:totalCount
                    if app.StopFlag, break; end
                    % 每2%更新一次进度
                    if mod(idx, max(1, floor(totalCount/50))) == 0 || idx == totalCount
                        percent = round(idx/totalCount*100);
                        app.ProgressLabel.Text = sprintf('Progress: %d%%', percent);
                        drawnow;
                    end
                    if strcmp(load_type, 'Vertical')
                        pile_params.EA = EA;
                        [s0, ~] = solve_pile_response_vertical(app, su_samples(idx,:), Gs_samples(idx,:), omega_samples(idx,:), F, pile_params);
                        all_responses.s0 = [all_responses.s0, real(s0)];
                    else
                        pile_params.EI = EI;
                        [y0, theta0, Mmax, Mmax_depth] = solve_pile_response_full(app, su_samples(idx,:), Gs_samples(idx,:), omega_samples(idx,:), F, pile_params);
                        all_responses.y0 = [all_responses.y0, real(y0)];
                        all_responses.theta0 = [all_responses.theta0, abs(real(theta0))];
                        all_responses.Mmax = [all_responses.Mmax, real(Mmax)];
                        all_responses.Mmax_depth = [all_responses.Mmax_depth, real(Mmax_depth)];
                    end
                end

                if ~app.StopFlag
                    plotGeometry(app);
                    Gs_lower = eta_Gs*su_lower; Gs_upper = eta_Gs*su_upper; c_Gs_disp = eta_Gs * actual_c_su;
                    omega_lower = max(min(0.21+26./max(su_upper,1e-5),1),0);
                    omega_upper = min(0.21+26./max(su_lower,1e-5),1);
                    c_omega_disp = min(0.21+26./max(actual_c_su,1e-5),1);
                    plotFieldBounds(app, z_field, su_lower, su_upper, actual_c_su, Gs_lower, Gs_upper, c_Gs_disp, omega_lower, omega_upper, c_omega_disp);
                    if size(su_samples,1) > 0
                        plotRealization(app, su_samples(1,:), Gs_samples(1,:), omega_samples(1,:), z_nodes);
                    end
                    displayResponseBounds(app, all_responses, load_type);
                    elapsed = toc(tStart);
                    app.ComputationTimeLabel.Text = sprintf('Computation time: %.2f s', elapsed);
                    app.StatusLabel.Text = 'Completed';
                    app.ProgressLabel.Text = 'Progress: 100%';
                else
                    elapsed = toc(tStart);
                    app.ComputationTimeLabel.Text = sprintf('Time elapsed: %.2f s', elapsed);
                    app.StatusLabel.Text = 'Analysis stopped by user.';
                    app.ProgressLabel.Text = 'Progress: stopped';
                end
            catch ME
                app.StatusLabel.Text = 'Error occurred.';
                app.ProgressLabel.Text = 'Progress: error';
                uialert(app.UIFigure, ME.message, 'Error');
            end
            app.StopFlag = false; app.RunButton.Enable = 'on'; app.StopButton.Enable = 'off';
        end

        function stopAnalysis(app, ~)
            app.StopFlag = true;
            app.StatusLabel.Text = 'Stopping...';
        end

        % ---------- 重置输出 ----------
        function resetOutputs(app, ~)
            % 如果正在计算，先设置停止标志
            app.StopFlag = true;
            drawnow;                     % 允许回调退出
            pause(0.05);                 % 短暂等待循环中断
            % 清除所有图形
            cla(app.GeometryAxes);
            cla(app.Axes_su); cla(app.Axes_Gs); cla(app.Axes_omega);
            cla(app.RealizationAxes_su); cla(app.RealizationAxes_Gs); cla(app.RealizationAxes_omega);
            % 清除文字
            app.ResponseTextArea.Value = '';
            % 重置状态标签
            app.StatusLabel.Text = 'Ready';
            app.ComputationTimeLabel.Text = '';
            app.ProgressLabel.Text = 'Progress: 0%';
            % 恢复按钮状态
            app.RunButton.Enable = 'on';
            app.StopButton.Enable = 'off';
            app.StopFlag = false;
        end
    end

    methods (Access = private)
        function createComponents(app)
            app.UIFigure = uifigure('Name', 'BS-PileUQ', ...
                'Position', [50, 50, 1200, 850]);
            app.MainGrid = uigridlayout(app.UIFigure, [3, 1]);
            app.MainGrid.RowHeight = {40, 340, '1x'};

            % ---------- 页面顶部大标题 ----------
            app.TitleLabel = uilabel(app.MainGrid);
            app.TitleLabel.Text = 'Sparse data-driven pile uncertainty analysis tool incorporating the B-spline interval field — Wu''s Lab';
            app.TitleLabel.FontName = 'Arial Black';
            app.TitleLabel.FontSize = 20;
            app.TitleLabel.FontWeight = 'bold';
            app.TitleLabel.HorizontalAlignment = 'center';
            app.TitleLabel.VerticalAlignment = 'center';
            app.TitleLabel.Layout.Row = 1;
            app.TitleLabel.Layout.Column = 1;

            % ---------- 输入面板 ----------
            app.InputPanel = uipanel(app.MainGrid, 'Title', 'Input Parameters');
            app.InputPanel.Layout.Row = 2;
            app.InputGrid = uigridlayout(app.InputPanel, [9, 14]);
            app.InputGrid.RowHeight = repmat({22}, 1, 9);
            app.InputGrid.ColumnWidth = {'2x', 20, '2x', 20, '1x', '1x', 20, '1.5x', 20, '1.5x', 20, '1.3x', '1.3x', 60};

            tmp = [];

            % 分区标签
            tmp = uilabel(app.InputGrid, 'Text', 'Pile & Load', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 1;
            tmp = uilabel(app.InputGrid, 'Text', 'Soil (primary parameter)', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 3;
            tmp = uilabel(app.InputGrid, 'Text', 'Local Deterministic Measurements', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = [5, 6];
            tmp = uilabel(app.InputGrid, 'Text', 'Soil (secondary parameter)', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 8;
            tmp = uilabel(app.InputGrid, 'Text', 'Sampling', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 10;

            % Pile & Load
            tmp = uilabel(app.InputGrid, 'Text', ' Pile diameter D (m)');
            tmp.Layout.Row=2; tmp.Layout.Column=1;
            app.DiameterEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.DiameterEditField.Layout.Row=2; app.DiameterEditField.Layout.Column=1;

            tmp = uilabel(app.InputGrid, 'Text', ' Embedded length L (m)');
            tmp.Layout.Row=3; tmp.Layout.Column=1;
            app.LengthEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.LengthEditField.Layout.Row=3; app.LengthEditField.Layout.Column=1;

            tmp = uilabel(app.InputGrid, 'Text', ' Free length e (m)');
            tmp.Layout.Row=4; tmp.Layout.Column=1;
            app.FreeLengthEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.FreeLengthEditField.Layout.Row=4; app.FreeLengthEditField.Layout.Column=1;

            tmp = uilabel(app.InputGrid, 'Text', ' Elastic modulus Ep (GPa)');
            tmp.Layout.Row=5; tmp.Layout.Column=1;
            app.ElasticModulusEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.ElasticModulusEditField.Layout.Row=5; app.ElasticModulusEditField.Layout.Column=1;

            tmp = uilabel(app.InputGrid, 'Text', ' Moment of inertia Ip (m^4)');
            tmp.Layout.Row=6; tmp.Layout.Column=1;
            app.InertiaEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.InertiaEditField.Layout.Row=6; app.InertiaEditField.Layout.Column=1;

            tmp = uilabel(app.InputGrid, 'Text', ' Segment factor h/L');
            tmp.Layout.Row=7; tmp.Layout.Column=1;
            app.SegFactorEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.SegFactorEditField.Layout.Row=7; app.SegFactorEditField.Layout.Column=1;

            app.LoadTypeDropDown = uidropdown(app.InputGrid, 'Items', {'Vertical', 'Lateral'}, 'Value', 'Vertical');
            app.LoadTypeDropDown.Layout.Row=8; app.LoadTypeDropDown.Layout.Column=1;
            tmp = uilabel(app.InputGrid, 'Text', ' Load magnitude F (kN)');
            tmp.Layout.Row=9; tmp.Layout.Column=1;
            app.LoadValueEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.LoadValueEditField.Layout.Row=9; app.LoadValueEditField.Layout.Column=1;

            % Soil primary
            tmp = uilabel(app.InputGrid, 'Text', ' Mudline undrained strength su0 (kPa)');
            tmp.Layout.Row=2; tmp.Layout.Column=3;
            app.SuInterceptEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.SuInterceptEditField.Layout.Row=2; app.SuInterceptEditField.Layout.Column=3;

            tmp = uilabel(app.InputGrid, 'Text', ' Strength gradient (kPa/m)');
            tmp.Layout.Row=3; tmp.Layout.Column=3;
            app.SuSlopeEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.SuSlopeEditField.Layout.Row=3; app.SuSlopeEditField.Layout.Column=3;

            tmp = uilabel(app.InputGrid, 'Text', ' Coefficient of variation COV');
            tmp.Layout.Row=4; tmp.Layout.Column=3;
            app.COVEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.COVEditField.Layout.Row=4; app.COVEditField.Layout.Column=3;

            tmp = uilabel(app.InputGrid, 'Text', ' Dependency length rd (m)');
            tmp.Layout.Row=5; tmp.Layout.Column=3;
            app.DependencyLengthEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.DependencyLengthEditField.Layout.Row=5; app.DependencyLengthEditField.Layout.Column=3;

            tmp = uilabel(app.InputGrid, 'Text', ' Spline degree k (typically 2)');
            tmp.Layout.Row=6; tmp.Layout.Column=3;
            app.SplineDegreeEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 2);
            app.SplineDegreeEditField.Layout.Row=6; app.SplineDegreeEditField.Layout.Column=3;

            % Measurement table
            app.MeasurementTable = uitable(app.InputGrid, 'Data', nan(10,2), ...
                'ColumnName', {'Depth (m)'; 'su (kPa)'}, 'ColumnEditable', true);
            app.MeasurementTable.Layout.Row = [2, 8];
            app.MeasurementTable.Layout.Column = [5, 6];

            % Soil secondary
            tmp = uilabel(app.InputGrid, 'Text', ' Gs/su ratio');
            tmp.Layout.Row=2; tmp.Layout.Column=8;
            app.GsSuRatioEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.GsSuRatioEditField.Layout.Row=2; app.GsSuRatioEditField.Layout.Column=8;

            tmp = uilabel(app.InputGrid, 'Text', ' ω = min [0.21 + 26/(su/kPa) , 1]');
            tmp.Layout.Row=3; tmp.Layout.Column=8; tmp.Tooltip = 'Adhesion factor, derived from s_u';

            tmp = uilabel(app.InputGrid, 'Text', ' Correlation ρ_Gs');
            tmp.Layout.Row=4; tmp.Layout.Column=8;
            app.RhoGsEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.RhoGsEditField.Layout.Row=4; app.RhoGsEditField.Layout.Column=8;

            tmp = uilabel(app.InputGrid, 'Text', ' Correlation ρ_ω');
            tmp.Layout.Row=5; tmp.Layout.Column=8;
            app.RhoOmegaEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 0);
            app.RhoOmegaEditField.Layout.Row=5; app.RhoOmegaEditField.Layout.Column=8;

            % Sampling
            tmp = uilabel(app.InputGrid, 'Text', ' Number of samples Ns');
            tmp.Layout.Row=2; tmp.Layout.Column=10;
            app.NumSamplesEditField = uieditfield(app.InputGrid, 'numeric', 'Value', 1000, 'Limits', [10, 1000000]);
            app.NumSamplesEditField.Layout.Row=2; app.NumSamplesEditField.Layout.Column=10;

            % 按钮与状态
            app.RunButton = uibutton(app.InputGrid, 'push', 'Text', 'Run', ...
                'ButtonPushedFcn', @(btn,event) runAnalysis(app));
            app.RunButton.Layout.Row = 3; app.RunButton.Layout.Column = 12;
            app.RunButton.BackgroundColor = [0.3, 0.7, 0.3];

            app.StopButton = uibutton(app.InputGrid, 'push', 'Text', 'Stop', ...
                'ButtonPushedFcn', @(btn,event) stopAnalysis(app));
            app.StopButton.Layout.Row = 3; app.StopButton.Layout.Column = 13;
            app.StopButton.BackgroundColor = [0.9, 0.3, 0.3];
            app.StopButton.Enable = 'off';

            app.ResetButton = uibutton(app.InputGrid, 'push', 'Text', 'Reset', ...
                'ButtonPushedFcn', @(btn,event) resetOutputs(app));
            app.ResetButton.Layout.Row = 3; app.ResetButton.Layout.Column = 14;
            app.ResetButton.BackgroundColor = [0.7, 0.7, 0.7];

            app.StatusLabel = uilabel(app.InputGrid, 'Text', 'Ready');
            app.StatusLabel.Layout.Row = 4; app.StatusLabel.Layout.Column = [12, 14];
            app.ComputationTimeLabel = uilabel(app.InputGrid, 'Text', '');
            app.ComputationTimeLabel.Layout.Row = 5; app.ComputationTimeLabel.Layout.Column = [12, 14];
            
            app.ProgressLabel = uilabel(app.InputGrid, 'Text', 'Progress: 0%');
            app.ProgressLabel.Layout.Row = 6; app.ProgressLabel.Layout.Column = [12, 14];

            % ---------- 输出面板 ----------
            app.OutputPanel = uipanel(app.MainGrid, 'Title', 'Output Results');
            app.OutputPanel.Layout.Row = 3;
            app.OutputGrid = uigridlayout(app.OutputPanel, [2, 7]);
            app.OutputGrid.RowHeight = {20, '1x'};
            app.OutputGrid.ColumnWidth = {'1x', 50, '1.8x', 50, '1.8x', 50, '1x'};
            app.OutputGrid.Padding = [10 10 10 10];
            app.OutputGrid.RowSpacing = 5;
            app.OutputGrid.ColumnSpacing = 0;

            % 输出标题
            tmp = uilabel(app.OutputGrid, 'Text', 'Pile Geometry', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 1;
            tmp = uilabel(app.OutputGrid, 'Text', 'Interval Bounds', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 3;
            tmp = uilabel(app.OutputGrid, 'Text', 'Realizations', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 5;
            tmp = uilabel(app.OutputGrid, 'Text', 'Response Bounds', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
            tmp.Layout.Row = 1; tmp.Layout.Column = 7;

            app.GeometryAxes = uiaxes(app.OutputGrid);
            app.GeometryAxes.Layout.Row = 2; app.GeometryAxes.Layout.Column = 1;

            app.FieldBoundsGrid = uigridlayout(app.OutputGrid);
            app.FieldBoundsGrid.Layout.Row = 2; app.FieldBoundsGrid.Layout.Column = 3;
            app.FieldBoundsGrid.ColumnWidth = {'1x','1x','1x'};
            app.FieldBoundsGrid.RowHeight = {'1x'};
            app.FieldBoundsGrid.Padding = [0 0 0 0];
            app.FieldBoundsGrid.RowSpacing = 0;
            app.FieldBoundsGrid.ColumnSpacing = 5;
            app.Axes_su = uiaxes(app.FieldBoundsGrid);
            app.Axes_Gs = uiaxes(app.FieldBoundsGrid);
            app.Axes_omega = uiaxes(app.FieldBoundsGrid);

            app.RealGrid = uigridlayout(app.OutputGrid);
            app.RealGrid.Layout.Row = 2; app.RealGrid.Layout.Column = 5;
            app.RealGrid.ColumnWidth = {'1x','1x','1x'};
            app.RealGrid.RowHeight = {'1x'};
            app.RealGrid.Padding = [0 0 0 0];
            app.RealGrid.RowSpacing = 0;
            app.RealGrid.ColumnSpacing = 5;
            app.RealizationAxes_su = uiaxes(app.RealGrid);
            app.RealizationAxes_Gs = uiaxes(app.RealGrid);
            app.RealizationAxes_omega = uiaxes(app.RealGrid);

            app.ResponseTextArea = uitextarea(app.OutputGrid, 'Value', '', 'Editable', 'off');
            app.ResponseTextArea.Layout.Row = 2; app.ResponseTextArea.Layout.Column = 7;
            app.ResponseTextArea.FontSize = 14;
            app.ResponseTextArea.FontName = 'Monospaced';
        end
    end

    methods (Access = public)
        function app = BS_PileUQApp
            createComponents(app);
        end
    end
end