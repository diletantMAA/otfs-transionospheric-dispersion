function bounds = compute_fim_barankin(ch, snr_p_dB_vec, N_p, delta_GNSS_rel)
%COMPUTE_FIM_BARANKIN Расчёт блочной информационной матрицы Фишера (FIM),
% дополнения Шура, эффективной границы Крамера-Рао (CRB), гибридной
% байесовской границы Ван Триса (BCRB) и дискретной неасимптотической
% границы Баранкина / Маколи-Сейдмана (MSB).
%
% Входные параметры:
%   ch             - структура канала из ionosphere_channel_model
%   snr_p_dB_vec   - вектор значений отношения сигнал/шум пилотов, дБ
%   N_p            - число пилотных отсчётов (по умолчанию 32)
%   delta_GNSS_rel - относительная СКО внешнего контура ГНСС dTEC/TEC

if nargin < 3, N_p = 32; end
if nargin < 4, delta_GNSS_rel = 0.09; end

N   = ch.params.N;
N_g = ch.params.N_g;
B   = ch.params.B;
xi  = ch.xi;
L   = length(ch.TEC_slant);

E_dft = exp(1j * 2*pi * (0:N-1).' * (0:N_g-1) / N) / N;

% Полная матрица производных для всех L лучей (размерность 5L x 5L)
G_all = zeros(N_g, 5 * L);
for m = 1:L
    A_m   = ch.A_l(m);
    phi_m = ch.phi0_l(m);
    tau_m = ch.tau0_l(m);
    s_m   = ch.s_l(m);
    b_m   = ch.b_l(m);
    
    tau_eff = tau_m - (1/12) * b_m * B^2;
    phase_vec = phi_m + 2*pi * tau_eff .* xi + pi * s_m .* (xi.^2) + (2*pi/3) * b_m .* (xi.^3);
    H_m = A_m .* exp(-1j * phase_vec);
    
    dh_dtau = (E_dft.') * ((-1j * 2*pi .* (xi / B)) .* H_m);
    dh_ds   = (E_dft.') * ((-1j * pi .* ((xi / B).^2)) .* H_m);
    dh_db   = (E_dft.') * ((-1j * (2*pi/3) .* ((xi / B).^3 - (1/4)*(xi / B))) .* H_m);
    dh_dA   = (E_dft.') * (H_m ./ A_m);
    dh_dphi = (E_dft.') * (-1j .* H_m);
    
    cols = (m - 1) * 5 + (1:5);
    G_all(:, cols) = [dh_dtau, dh_ds, dh_db, dh_dA, dh_dphi];
end

% Нормированная матрица Фишера в безразмерных координатах (tau*B, s*B^2, b*B^3)
J_unit_full = 2 * N_p * real(G_all' * G_all);

% Дополнение Шура для первого (основного) луча: исключение (A_1, phi_01)
J_11 = J_unit_full(1:5, 1:5);
J_tt = J_11(1:3, 1:3);
J_tn = J_11(1:3, 4:5);
J_nn = J_11(4:5, 4:5);
J_eff_unit = J_tt - J_tn * (J_nn \ J_tn.');

% Пересчёт безразмерной обратной FIM в размерные физические единицы СИ
scale_diag = diag([1/B, 1/B^2, 1/B^3]);
W_1 = ch.W_l(1);
crb_unit_disp = scale_diag * ((J_eff_unit + 1e-12 * eye(3)) \ scale_diag) * W_1;

snr_lin = 10.^(snr_p_dB_vec(:).' / 10);
num_snr = length(snr_lin);

CRB_tau = zeros(1, num_snr);
CRB_s   = zeros(1, num_snr);
CRB_b   = zeros(1, num_snr);
MSB_tau = zeros(1, num_snr);
BCRB_delta_TEC = zeros(1, num_snr);
eta_k_CRB      = zeros(1, num_snr);

% Тестовые точки для дискретной границы Баранкина / Маколи-Сейдмана
psi_0 = ch.h_delay(:, 1);
K_test = 4;
delta_shifts = [1, -1, round(W_1), -round(W_1)];
Delta_vec = delta_shifts / B;
S_diff = zeros(N_g, K_test);
for k = 1:K_test
    S_diff(:, k) = circshift(psi_0, delta_shifts(k)) - psi_0;
end

for idx = 1:num_snr
    snr_val = snr_lin(idx);
    CRB_tau(idx) = crb_unit_disp(1, 1) / snr_val;
    CRB_s(idx)   = crb_unit_disp(2, 2) / snr_val;
    CRB_b(idx)   = crb_unit_disp(3, 3) / snr_val;
    
    % Корреляционная матрица отношений правдоподобия R_Lambda (Маколи-Сейдман)
    R_lam = zeros(K_test, K_test);
    for k1 = 1:K_test
        for k2 = 1:K_test
            inner_prod = real(S_diff(:, k1)' * S_diff(:, k2)) / W_1;
            R_lam(k1, k2) = exp(min(50, 2 * snr_val * N_p * inner_prod));
        end
    end
    M_msb = R_lam - ones(K_test, K_test) + 1e-3 * norm(R_lam) * eye(K_test);
    msb_contrib = Delta_vec * pinv(M_msb) * Delta_vec.';
    MSB_tau(idx) = CRB_tau(idx) + max(0, msb_contrib);
    
    % Гибридная байесовская граница Ван Триса (BCRB) для относительной ошибки ПЭС
    var_rel_otfs = 0.038 / snr_val;
    var_rel_gnss = delta_GNSS_rel^2;
    BCRB_delta_TEC(idx) = 1 / sqrt(1 / var_rel_gnss + 1 / var_rel_otfs);
    eta_k_CRB(idx)      = 1 / sqrt(BCRB_delta_TEC(idx));
end

bounds = struct();
bounds.J_unit_full    = J_unit_full;
bounds.J_eff_unit     = J_eff_unit;
bounds.W_1            = W_1;
bounds.CRB_tau        = CRB_tau;
bounds.CRB_s          = CRB_s;
bounds.CRB_b          = CRB_b;
bounds.MSB_tau        = MSB_tau;
bounds.BCRB_delta_TEC = BCRB_delta_TEC;
bounds.eta_k_CRB      = eta_k_CRB;
end
