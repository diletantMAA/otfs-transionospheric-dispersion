function est = ea_omp_parametric_gnss(r_pilot, ch, tx_info, gnss_cfg)
%EA_OMP_PARAMETRIC_GNSS Двухконтурный параметрический алгоритм оценки
% трансионосферного канала (фоновая инициализация ГНСС + трёхэтапный
% параметрический EA-OMP с QR-разложением и итерациями Гаусса-Ньютона).
%
% Входные параметры:
%   r_pilot  - принятый вектор отсчётов в пилотной зоне
%   ch       - истинная структура канала (для сопоставления и сетки частот)
%   tx_info  - структура параметров пилота (x_p, sigma_w2, guard_k, guard_l)
%   gnss_cfg - параметры внешнего контура ГНСС:
%              .delta_TEC_TECU - СКО ошибки ГНСС, TECU (по умолчанию 4.5)
%              .max_gn_iter    - число итераций Гаусса-Ньютона (по умолчанию 8)
%              .use_cubic      - флаг учёта кубического члена b_m (true/false)

if nargin < 4, gnss_cfg = struct(); end
if ~isfield(gnss_cfg, 'delta_TEC_TECU'), gnss_cfg.delta_TEC_TECU = 4.5; end
if ~isfield(gnss_cfg, 'max_gn_iter'),    gnss_cfg.max_gn_iter = 8; end
if ~isfield(gnss_cfg, 'use_cubic'),      gnss_cfg.use_cubic = true; end

N   = ch.params.N;
N_g = ch.params.N_g;
B   = ch.params.B;
fp  = ch.params.f_p;
xi  = ch.xi;
L   = length(ch.TEC_slant);
x_p = tx_info.x_p;

c_light = 2.997925e8;
K_ion   = 40.308;
TECU    = 1e16;

M_g = length(tx_info.guard_l);
R_mat = reshape(r_pilot, N_g, M_g);

% Внешний ("медленный") контур: оценка среднего наклонного ПЭС по данным ГНСС
TEC_mean_true = mean(ch.TEC_slant);
TEC_gnss = max(5.0, TEC_mean_true + gnss_cfg.delta_TEC_TECU * randn());
s_init = -2 * K_ion * (TEC_gnss * TECU) / (c_light * fp^3);
if gnss_cfg.use_cubic
    b_init = 3 * K_ion * (TEC_gnss * TECU) / (c_light * fp^4) * 2.0;
else
    b_init = 0;
end

% Матрица обратного ДПФ на защитном интервале N_g
E_dft = exp(1j * 2*pi * (0:N-1).' * (0:N_g-1) / N) / N; % [N x N_g]

% Сетка кандидатов задержки для Этапа 1
tau_grid = (0 : 0.5 : (N_g - 1)) / B;
N_tau = length(tau_grid);
Psi_init_dict = zeros(N_g, N_tau);
for it = 1:N_tau
    tau_c = tau_grid(it) - (1/12) * b_init * B^2;
    H_c = exp(-1j * (2*pi * tau_c .* xi + pi * s_init .* xi.^2 + (2*pi/3) * b_init .* xi.^3));
    Psi_init_dict(:, it) = (E_dft.') * H_c;
end

% -------------------------------------------------------------------------
% Этап 1: Поиск каркаса лучей с агрегацией энергии в окне 2P+1 и QR-шагом
% -------------------------------------------------------------------------
P_win = 2;
tau_est = zeros(1, L);
lam_idx_est = zeros(1, L);
s_est = s_init * ones(1, L);
b_est = b_init * ones(1, L);
c_est = zeros(1, L);

R_res = R_mat;
Q_orth = zeros(N_g * M_g, L);
A_supp = zeros(N_g * M_g, L);
used_mask = false(N_tau, M_g);

for m = 1:L
    best_E = -1;
    best_it = 1;
    best_il = 1;
    for il = 1:M_g
        r_slice = R_res(:, il);
        corr_vec = abs(Psi_init_dict' * r_slice).^2;
        for it = 1:N_tau
            if used_mask(it, il), continue; end
            idx_win = max(1, it - P_win) : min(N_tau, it + P_win);
            E_agg = sum(corr_vec(idx_win));
            if E_agg > best_E
                best_E = E_agg;
                best_it = it;
                best_il = il;
            end
        end
    end
    tau_est(m) = tau_grid(best_it);
    lam_idx_est(m) = best_il;
    used_mask(max(1, best_it - 2*P_win) : min(N_tau, best_it + 2*P_win), best_il) = true;
    
    % Формирование 2D-атома и один шаг модифицированного Грама-Шмидта (QR)
    atom_2d = zeros(N_g, M_g);
    atom_2d(:, best_il) = x_p * Psi_init_dict(:, best_it);
    a_vec = atom_2d(:);
    A_supp(:, m) = a_vec;
    
    q_tilde = a_vec;
    if m > 1
        q_tilde = q_tilde - Q_orth(:, 1:m-1) * (Q_orth(:, 1:m-1)' * a_vec);
    end
    q_norm = norm(q_tilde) + 1e-12;
    Q_orth(:, m) = q_tilde / q_norm;
    
    r_vec = R_res(:) - Q_orth(:, m) * (Q_orth(:, m)' * R_res(:));
    R_res = reshape(r_vec, N_g, M_g);
end

% Начальные амплитуды по МНК на поддержке
c_init_vec = A_supp \ R_mat(:);
c_est = c_init_vec(:).';

% -------------------------------------------------------------------------
% Этап 2: Нелинейное уточнение (tau_0m, s_m, b_m) методом Гаусса-Ньютона
% -------------------------------------------------------------------------
s_sigma_bound = 3 * (2 * K_ion * (gnss_cfg.delta_TEC_TECU * TECU) / (c_light * fp^3));
gn_history = zeros(gnss_cfg.max_gn_iter, L);

for m = 1:L
    il = lam_idx_est(m);
    % Выделение вклада m-го луча
    y_m = R_mat(:, il);
    for m2 = 1:L
        if m2 ~= m && lam_idx_est(m2) == il
            psi_m2 = build_atom_1d(tau_est(m2), s_est(m2), b_est(m2), xi, E_dft, B);
            y_m = y_m - x_p * c_est(m2) * psi_m2;
        end
    end
    
    tau_cur = tau_est(m);
    s_cur   = s_est(m);
    b_cur   = b_est(m);
    
    for iter = 1:gnss_cfg.max_gn_iter
        [psi_cur, dpsi_dtau, dpsi_ds, dpsi_db] = ...
            build_atom_and_derivs(tau_cur, s_cur, b_cur, xi, E_dft, B);
        
        % Обновление комплексной амплитуды луча
        c_cur = (x_p * psi_cur) \ y_m;
        err_vec = y_m - x_p * c_cur * psi_cur;
        gn_history(iter, m) = norm(err_vec)^2 / (norm(y_m)^2 + 1e-12);
        
        if gnss_cfg.use_cubic
            % Обезразмеривание столбцов Якобиана на степени полосы B (число обусловленности O(10))
            scale_vec = [1/B; 1/B^2; 1/B^3];
            G_norm = x_p * c_cur * [dpsi_dtau / B, dpsi_ds / B^2, dpsi_db / B^3];
            H_gn   = real(G_norm' * G_norm) + 1e-6 * eye(3);
            step_n = H_gn \ real(G_norm' * err_vec);
            step   = step_n .* scale_vec;
            tau_cur = tau_cur + 0.6 * step(1);
            s_cur   = min(max(s_cur + 0.6 * step(2), s_init - s_sigma_bound), s_init + s_sigma_bound);
            b_cur   = max(0, b_cur + 0.6 * step(3));
        else
            scale_vec = [1/B; 1/B^2];
            G_norm = x_p * c_cur * [dpsi_dtau / B, dpsi_ds / B^2];
            H_gn   = real(G_norm' * G_norm) + 1e-6 * eye(2);
            step_n = H_gn \ real(G_norm' * err_vec);
            step   = step_n .* scale_vec;
            tau_cur = tau_cur + 0.6 * step(1);
            s_cur   = min(max(s_cur + 0.6 * step(2), s_init - s_sigma_bound), s_init + s_sigma_bound);
            b_cur   = 0;
        end
    end
    tau_est(m) = tau_cur;
    s_est(m)   = s_cur;
    b_est(m)   = b_cur;
    c_est(m)   = c_cur;
end

% -------------------------------------------------------------------------
% Этап 3: Масштабирование словаря штрафной функцией перекрытия лучей chi_m
% -------------------------------------------------------------------------
chi_m = ones(1, L);
A_final = zeros(N_g * M_g, L);
h_delay_est = zeros(N_g, L);

for m = 1:L
    W_est_m = 1 + 0.5 * abs(s_est(m)) * B^2 + 0.25 * abs(b_est(m)) * B^3;
    for m2 = 1:L
        if m2 ~= m
            arg_s = B * (tau_est(m) - tau_est(m2)) / W_est_m;
            chi_m(m) = chi_m(m) + (sin(pi * arg_s + 1e-12) ./ (pi * arg_s + 1e-12))^2;
        end
    end
    psi_m = build_atom_1d(tau_est(m), s_est(m), b_est(m), xi, E_dft, B);
    atom_2d = zeros(N_g, M_g);
    atom_2d(:, lam_idx_est(m)) = x_p * (chi_m(m)^(-0.5)) * psi_m;
    A_final(:, m) = atom_2d(:);
    h_delay_est(:, m) = psi_m;
end

w_scaled = A_final \ R_mat(:);
c_final = (w_scaled(:).') .* (chi_m.^(-0.5));
H_dd_est = zeros(N_g, M_g);
for m = 1:L
    h_delay_est(:, m) = c_final(m) * h_delay_est(:, m);
    H_dd_est(:, lam_idx_est(m)) = H_dd_est(:, lam_idx_est(m)) + h_delay_est(:, m);
end

% Сортировка оценённых лучей по возрастанию задержки для сопоставления с истинными
[~, sort_idx] = sort(tau_est);
tau_est = tau_est(sort_idx);
s_est   = s_est(sort_idx);
b_est   = b_est(sort_idx);
c_final = c_final(sort_idx);
chi_m   = chi_m(sort_idx);
h_delay_est = h_delay_est(:, sort_idx);

TEC_est = -s_est * (c_light * fp^3) / (2 * K_ion * TECU);

est = struct();
est.TEC_gnss    = TEC_gnss;
est.TEC_est     = TEC_est;
est.tau_est     = tau_est;
est.s_est       = s_est;
est.b_est       = b_est;
est.c_est       = c_final;
est.chi_m       = chi_m;
est.h_delay_est = h_delay_est;
est.H_dd_est    = H_dd_est;
est.gn_history  = gn_history;
est.nmse        = norm(H_dd_est(:) - tx_info.H_dd_true(:))^2 / norm(tx_info.H_dd_true(:))^2;
end

function psi = build_atom_1d(tau, s, b, xi, E_dft, B)
tau_eff = tau - (1/12) * b * B^2;
H_vec = exp(-1j * (2*pi * tau_eff .* xi + pi * s .* xi.^2 + (2*pi/3) * b .* xi.^3));
psi = (E_dft.') * H_vec;
end

function [psi, dpsi_dtau, dpsi_ds, dpsi_db] = build_atom_and_derivs(tau, s, b, xi, E_dft, B)
tau_eff = tau - (1/12) * b * B^2;
H_vec = exp(-1j * (2*pi * tau_eff .* xi + pi * s .* xi.^2 + (2*pi/3) * b .* xi.^3));
psi       = (E_dft.') * H_vec;
dpsi_dtau = (E_dft.') * ((-1j * 2*pi .* xi) .* H_vec);
dpsi_ds   = (E_dft.') * ((-1j * pi .* (xi.^2)) .* H_vec);
dpsi_db   = (E_dft.') * ((-1j * (2*pi/3) .* (xi.^3 - (1/4)*B^2.*xi)) .* H_vec);
end
