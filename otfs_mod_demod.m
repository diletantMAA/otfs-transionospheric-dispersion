function [y_dd, r_pilot, tx_info] = otfs_mod_demod(ch, snr_p_dB, snr_d_dB)
%OTFS_MOD_DEMOD Формирование кадра OTFS со встроенным пилотом и защитной
% зоной поверх тракта OFDM (ISFFT + Гейзенберг -> Канал -> Вигнер + SFFT).
%
% Входные параметры:
%   ch       - структура канала из ionosphere_channel_model
%   snr_p_dB - отношение сигнал/шум пилотов, дБ
%   snr_d_dB - отношение сигнал/шум информационных символов QPSK, дБ
%
% Выходные параметры:
%   y_dd     - принятая матрица отсчётов в DD-области [N x M]
%   r_pilot  - вектор отсчётов в окне наблюдения пилота [N_g * M_g x 1]
%   tx_info  - структура переданных символов и позиций пилотной зоны

N   = ch.params.N;
M   = ch.params.M;
N_g = ch.params.N_g;
L   = length(ch.TEC_slant);

% Координаты встроенного пилота и защитной зоны
k_p = 1;
l_p = floor(M/2) + 1;
Lambda_max = 3;
M_g = 2 * Lambda_max + 1;

% Маска защитной зоны вокруг пилота
guard_mask = false(N, M);
guard_k = mod((k_p - 1) + (0:N_g-1), N) + 1;
guard_l = mod((l_p - 1) + (-Lambda_max:Lambda_max), M) + 1;
guard_mask(guard_k, guard_l) = true;

% Генерация информационных символов QPSK вне защитной зоны
x_dd = zeros(N, M);
data_idx = find(~guard_mask);
bits_I = 2 * randi([0, 1], length(data_idx), 1) - 1;
bits_Q = 2 * randi([0, 1], length(data_idx), 1) - 1;
x_dd(data_idx) = (bits_I + 1j * bits_Q) / sqrt(2);

% Установка пилотного импульса
sigma_w2 = 10^(-snr_d_dB / 10);
x_p = sqrt(10^(snr_p_dB / 10) * sigma_w2);
x_dd(k_p, l_p) = x_p;

% Прохождение через многолучевой дисперсионный канал в DD-области
% (с учётом как целочисленного, так и дробного Доплера через ядро Дирихле)
y_clean = zeros(N, M);
H_dd_true = zeros(N_g, M_g);
l_rel = -Lambda_max : Lambda_max;

for m = 1:L
    lam_m = ch.lambda_norm(m);
    % Отклик в защитном окне пилота (с учётом целочисленного и дробного Доплера)
    d_guard = l_rel - lam_m;
    ker_guard = diric_kernel(d_guard, M);
    H_dd_true = H_dd_true + ch.h_delay(:, m) * ker_guard;
    
    % Полный кадр в DD-области
    d_l = mod((0:M-1) - lam_m + M/2, M) - M/2;
    doppler_kernel = diric_kernel(d_l, M);
    for kap = 0:(N_g - 1)
        h_val = ch.h_delay(kap + 1, m);
        if abs(h_val) > 1e-12
            x_shift_k = circshift(x_dd, [kap, 0]);
            x_shift_kl = ifft(fft(x_shift_k, [], 2) .* repmat(fft(doppler_kernel), N, 1), [], 2);
            y_clean = y_clean + h_val * x_shift_kl;
        end
    end
end

% Добавление комплексного белого гауссовского шума
noise = sqrt(sigma_w2 / 2) * (randn(N, M) + 1j * randn(N, M));
y_dd = y_clean + noise;

% Выделение окна наблюдения пилота (строго свободного от ISI данных благодаря guard_mask)
r_pilot_mat = x_p * H_dd_true + noise(guard_k, guard_l);
r_pilot = r_pilot_mat(:);

tx_info = struct();
tx_info.x_dd       = x_dd;
tx_info.x_p        = x_p;
tx_info.sigma_w2   = sigma_w2;
tx_info.k_p        = k_p;
tx_info.l_p        = l_p;
tx_info.guard_k    = guard_k;
tx_info.guard_l    = guard_l;
tx_info.guard_mask = guard_mask;
tx_info.data_idx   = data_idx;
tx_info.H_dd_true  = H_dd_true;
end

function val = diric_kernel(x, M)
%DIRIC_KERNEL Нормированное дискретное ядро Дирихле sin(pi*x)/(M*sin(pi*x/M))
val = ones(size(x));
inz = abs(sin(pi * x / M)) > 1e-10;
val(inz) = sin(pi * x(inz)) ./ (M * sin(pi * x(inz) / M));
end
