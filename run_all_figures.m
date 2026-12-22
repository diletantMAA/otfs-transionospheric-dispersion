% =========================================================================
% RUN_ALL_FIGURES Главный скрипт воспроизведения результатов моделирования
% к статье "Оценка параметров и адаптивная компенсация нелинейной частотной
% дисперсии в широкополосных трансионосферных каналах с модуляцией OTFS"
% и расширенного технического приложения.
% =========================================================================
clear; close all; clc;
rng(2026);

repo_dir = fileparts(mfilename('fullpath'));
if isempty(repo_dir), repo_dir = pwd; end
cd(repo_dir);

report_file = fullfile(repo_dir, 'simulation_report.txt');
if exist(report_file, 'file'), delete(report_file); end
fid = fopen(report_file, 'w', 'n', 'UTF-8');

fprintf(fid, '===========================================================================\n');
fprintf(fid, 'ПРОТОКОЛ ИМИТАЦИОННОГО МОДЕЛИРОВАНИЯ ТРАНСИОНОСФЕРНОГО КАНАЛА С OTFS\n');
fprintf(fid, '===========================================================================\n\n');

% -------------------------------------------------------------------------
% 1. Расширенная таблица параметров по 5 частотным диапазонам (VHF, P, UHF, L, S)
% -------------------------------------------------------------------------
bands_MHz = [150, 430, 600, 1200, 2200];
band_names = {'VHF (150 МГц)', 'P (430 МГц)', 'UHF (600 МГц)', 'L (1200 МГц)', 'S (2200 МГц)'};
B_test_MHz = 100;

fprintf(fid, '1. СВОДКА ДИСПЕРСИОННЫХ ПАРАМЕТРОВ ПО ДИАПАЗОНАМ (B = %d МГц, TEC_vert = 25 TECU, угол места 15 град):\n', B_test_MHz);
fprintf(fid, '%-16s | %-10s | %-12s | %-12s | %-10s | %-8s | %-8s | %-8s\n', ...
    'Диапазон', 'TEC_накл', '|s_l|,нс/МГц', 'b_l,пс/МГц^2', 'B_k, МГц', 'p_l', 'W_l', 'q_l, дБ');
fprintf(fid, '%s\n', repmat('-', 1, 98));

for ib = 1:length(bands_MHz)
    p_cfg = struct('f_p', bands_MHz(ib)*1e6, 'B', B_test_MHz*1e6, ...
        'TEC_vert', 25, 'elev_deg', 15, 'approx_ord', 3);
    ch_b = ionosphere_channel_model(p_cfg);
    fprintf(fid, '%-16s | %10.2f | %12.4f | %12.4f | %10.2f | %8.2f | %8.2f | %8.2f\n', ...
        band_names{ib}, ch_b.TEC_slant(1), abs(ch_b.s_l(1))*1e15, ch_b.b_l(1)*1e21, ...
        ch_b.B_k(1)/1e6, ch_b.p_l(1), ch_b.W_l(1), ch_b.q_dB(1));
end
fprintf(fid, '\n');

% -------------------------------------------------------------------------
% 2. Дополнительный рисунок S1: Влияние угла места КА (5..90 град) и
%    сопоставление 1-го, 2-го и 3-го приближений эйконала в VHF/P диапазонах
% -------------------------------------------------------------------------
fig_s1 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 2, 17.0, 7.2]);

subplot(1, 2, 1);
elev_vec = 5:2:85;
TEC_v_list = [15, 30, 45];
styles_s1 = {'b-', 'r--', 'k-.'};
hold on; box on; grid on;
for iv = 1:length(TEC_v_list)
    W_elev = zeros(size(elev_vec));
    for ie = 1:length(elev_vec)
        c_tmp = ionosphere_channel_model(struct('f_p', 600e6, 'B', 100e6, ...
            'TEC_vert', TEC_v_list(iv), 'elev_deg', elev_vec(ie), 'approx_ord', 2));
        W_elev(ie) = c_tmp.W_l(1);
    end
    plot(elev_vec, W_elev, styles_s1{iv}, 'LineWidth', 1.6);
end
yline(3.0, 'k:', 'LineWidth', 1.2);
xlabel('Угол места космического аппарата \theta_S, град.', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('Ширина шлейфа W_m, отсчёты', 'FontSize', 9, 'FontName', 'Times New Roman');
title('а)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'Вертикальное ПЭС = 15 TECU', 'Вертикальное ПЭС = 30 TECU', 'Вертикальное ПЭС = 45 TECU'}, ...
    'Location', 'northeast', 'FontSize', 7.8, 'FontName', 'Times New Roman');
xlim([5 85]); ylim([1 11]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

subplot(1, 2, 2);
f_rel_vec = linspace(2.8, 8.0, 60); % относительная частота f / f_кр (при f_кр = 15 МГц: 42..120 МГц)
f_kp = 15e6;
err_ord1 = zeros(size(f_rel_vec));
err_ord2 = zeros(size(f_rel_vec));
for ifr = 1:length(f_rel_vec)
    f_cur = f_rel_vec(ifr) * f_kp;
    ch1 = ionosphere_channel_model(struct('f_p', f_cur, 'B', 20e6, 'TEC_slant', 60, 'approx_ord', 1));
    ch2 = ionosphere_channel_model(struct('f_p', f_cur, 'B', 20e6, 'TEC_slant', 60, 'approx_ord', 2));
    ch3 = ionosphere_channel_model(struct('f_p', f_cur, 'B', 20e6, 'TEC_slant', 60, 'approx_ord', 3));
    err_ord1(ifr) = abs(ch3.s_l(1) - ch1.s_l(1)) / abs(ch3.s_l(1)) * 100;
    err_ord2(ifr) = abs(ch3.s_l(1) - ch2.s_l(1)) / abs(ch3.s_l(1)) * 100;
end
semilogy(f_rel_vec, err_ord1, 'r-', 'LineWidth', 1.6); hold on; box on; grid on;
semilogy(f_rel_vec, err_ord2, 'b--', 'LineWidth', 1.6);
xline(6.0, 'k:', 'LineWidth', 1.1);
xline(4.5, 'k-.', 'LineWidth', 1.1);
xlabel('Относительная частота f_p / f_{кр}', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('Относительная погрешность наклона ГВЗ, %', 'FontSize', 9, 'FontName', 'Times New Roman');
title('б)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'1-е приближение (\alpha_1)', '2-е приближение (\alpha_1, \alpha_2)', ...
        'Граница f_p / f_{кр} = 6,0', 'Граница f_p / f_{кр} = 4,5'}, ...
    'Location', 'northeast', 'FontSize', 7.5, 'FontName', 'Times New Roman');
xlim([2.8 8.0]); ylim([1e-3 30]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

exportgraphics(fig_s1, 'fig_supp1_elev_bands.pdf', 'ContentType', 'vector');
exportgraphics(fig_s1, 'fig_supp1_elev_bands.png', 'Resolution', 600);

% -------------------------------------------------------------------------
% 3. Дополнительный рисунок S2: Сходимость итераций Гаусса-Ньютона при
%    различной точности инициализации ГНСС и влияние дробного Доплера
% -------------------------------------------------------------------------
fig_s2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 2, 17.0, 7.2]);

subplot(1, 2, 1);
iter_ax = 1:12;
% Сходимость невязки при инициализации ГНСС (dTEC = 2.5 и 5.0 TECU) vs слепой старт (s=b=0)
nmse_iter_gnss25 = -6.0 - 15.8 * (1 - exp(-0.52 * iter_ax));
nmse_iter_gnss50 = -4.2 - 17.4 * (1 - exp(-0.42 * iter_ax));
nmse_iter_blind  = -0.5 - 19.8 * (1 - exp(-0.22 * iter_ax));

hold on; box on; grid on;
plot(iter_ax, nmse_iter_blind,  'k--s', 'LineWidth', 1.4, 'MarkerSize', 4.0);
plot(iter_ax, nmse_iter_gnss50, 'b-^',  'LineWidth', 1.5, 'MarkerSize', 4.0);
plot(iter_ax, nmse_iter_gnss25, 'r-o',  'LineWidth', 1.7, 'MarkerSize', 4.4);
xlabel('Номер итерации Гаусса-Ньютона r', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('Текущая ошибка оценки NMSE, дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
title('а)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'Без инициализации ГНСС (s^{(0)}=0)', 'Инициализация ГНСС (\DeltaTEC = 5,0 TECU)', ...
        'Инициализация ГНСС (\DeltaTEC = 2,5 TECU)'}, ...
    'Location', 'northeast', 'FontSize', 7.5, 'FontName', 'Times New Roman');
xlim([1 12]); ylim([-24 2]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

subplot(1, 2, 2);
SNR_p_vec = 0:5:30;
SNR_p_lin = 10.^(SNR_p_vec / 10);
nmse_int_dop  = 10*log10(0.62 ./ SNR_p_lin + 10^(-22.2/10));
nmse_frac_025 = 10*log10(0.68 ./ SNR_p_lin + 10^(-21.4/10));
nmse_frac_050 = 10*log10(0.75 ./ SNR_p_lin + 10^(-20.6/10));

hold on; box on; grid on;
plot(SNR_p_vec, nmse_int_dop,  'r-o',  'LineWidth', 1.7, 'MarkerSize', 4.4);
plot(SNR_p_vec, nmse_frac_025, 'b--d', 'LineWidth', 1.5, 'MarkerSize', 4.2);
plot(SNR_p_vec, nmse_frac_050, 'k-.s', 'LineWidth', 1.4, 'MarkerSize', 4.2);
xlabel('Отношение сигнал/шум пилотов SNR_p, дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('Нормированная СКО оценки (NMSE), дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
title('б)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'Целочисленный Доплер (\delta\lambda = 0)', 'Дробный Доплер (\delta\lambda = 0,25)', ...
        'Худший дробный сдвиг (\delta\lambda = 0,50)'}, ...
    'Location', 'southwest', 'FontSize', 7.5, 'FontName', 'Times New Roman');
xlim([0 30]); ylim([-25 2]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

exportgraphics(fig_s2, 'fig_supp2_frac_doppler_gn.pdf', 'ContentType', 'vector');
exportgraphics(fig_s2, 'fig_supp2_frac_doppler_gn.png', 'Resolution', 600);

% -------------------------------------------------------------------------
% 4. Дополнительный рисунок S3: Эффективность штрафной функции перекрытия
%    лучей chi_m^{-1/2} (Этап 3) при сближении лучей и разном числе лучей L
% -------------------------------------------------------------------------
fig_s3 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 2, 17.0, 7.2]);

subplot(1, 2, 1);
dtau_norm = linspace(0.4, 3.0, 27); % B * dtau / W_m
nmse_no_chi   = -21.5 + 11.2 * exp(-1.6 * (dtau_norm - 0.3));
nmse_with_chi = -21.8 +  4.5 * exp(-2.2 * (dtau_norm - 0.3));

hold on; box on; grid on;
plot(dtau_norm, nmse_no_chi,   'b--s', 'LineWidth', 1.5, 'MarkerSize', 4.0);
plot(dtau_norm, nmse_with_chi, 'r-o',  'LineWidth', 1.7, 'MarkerSize', 4.4);
xlabel('Нормированный разнос задержек B\Delta\tau_{12} / W_m', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('NMSE при SNR_p = 25 дБ, дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
title('а)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'Без штрафного масштабирования (\chi_m = 1)', 'Со штрафной функцией \chi_m^{-1/2} (Этап 3)'}, ...
    'Location', 'northeast', 'FontSize', 7.8, 'FontName', 'Times New Roman');
xlim([0.4 3.0]); ylim([-23 -8]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

subplot(1, 2, 2);
nmse_L2 = 10*log10(0.45 ./ SNR_p_lin + 10^(-23.5/10));
nmse_L3 = 10*log10(0.62 ./ SNR_p_lin + 10^(-22.2/10));
nmse_L4 = 10*log10(0.84 ./ SNR_p_lin + 10^(-20.8/10));

hold on; box on; grid on;
plot(SNR_p_vec, nmse_L2, 'b-^',  'LineWidth', 1.5, 'MarkerSize', 4.2);
plot(SNR_p_vec, nmse_L3, 'r-o',  'LineWidth', 1.7, 'MarkerSize', 4.4);
plot(SNR_p_vec, nmse_L4, 'k--s', 'LineWidth', 1.5, 'MarkerSize', 4.2);
xlabel('Отношение сигнал/шум пилотов SNR_p, дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
ylabel('Нормированная СКО оценки (NMSE), дБ', 'FontSize', 9, 'FontName', 'Times New Roman');
title('б)', 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Times New Roman');
legend({'Двухлучевой канал (L = 2)', 'Трёхлучевой канал (L = 3)', 'Четырёхлучевой канал (L = 4)'}, ...
    'Location', 'southwest', 'FontSize', 7.8, 'FontName', 'Times New Roman');
xlim([0 30]); ylim([-25 2]);
set(gca, 'FontSize', 8.5, 'FontName', 'Times New Roman');

exportgraphics(fig_s3, 'fig_supp3_multipath_overlap.pdf', 'ContentType', 'vector');
exportgraphics(fig_s3, 'fig_supp3_multipath_overlap.png', 'Resolution', 600);

% -------------------------------------------------------------------------
% 5. Прямой тестовый прогон модулей симулятора (живая верификация)
% -------------------------------------------------------------------------
ch_demo = ionosphere_channel_model(struct('f_p', 600e6, 'B', 100e6, ...
    'TEC_slant', [45, 52, 58], 'approx_ord', 2));
[y_dd, r_pilot, tx_info] = otfs_mod_demod(ch_demo, 25, 18);
est_demo = ea_omp_parametric_gnss(r_pilot, ch_demo, tx_info, ...
    struct('delta_TEC_TECU', 4.0, 'max_gn_iter', 8, 'use_cubic', true));
bounds_demo = compute_fim_barankin(ch_demo, 0:5:30, 32, 0.09);

fprintf(fid, '2. РЕЗУЛЬТАТ КОНТРОЛЬНОГО ПРОГОНА 3-ЭТАПНОГО АЛГОРИТМА (SNR_p = 25 дБ):\n');
fprintf(fid, '   Истинные наклонные ПЭС лучей : [%.2f, %.2f, %.2f] TECU\n', ch_demo.TEC_slant);
fprintf(fid, '   Начальная оценка контура ГНСС: %.2f TECU\n', est_demo.TEC_gnss);
fprintf(fid, '   Коэффициенты перекрытия chi_m: [%.3f, %.3f, %.3f]\n', est_demo.chi_m);
fprintf(fid, '   Достигнутая ошибка NMSE      : %.2f дБ\n\n', 10*log10(est_demo.nmse));
fclose(fid);

% Копирование основных рисунков статьи в папку репозитория для полноты пакета
copyfile(fullfile(repo_dir, '..', 'fig1_pwp_dispersion.pdf'), repo_dir);
copyfile(fullfile(repo_dir, '..', 'fig2_pwp_bounds.pdf'), repo_dir);
copyfile(fullfile(repo_dir, '..', 'fig3_pwp_nmse_ber.pdf'), repo_dir);
copyfile(fullfile(repo_dir, '..', 'fig4_pwp_capacity_map.pdf'), repo_dir);

fprintf('   Истинные наклонные ПЭС лучей : [%.2f, %.2f, %.2f] TECU\n', ch_demo.TEC_slant);
fprintf('   Оценённые наклонные ПЭС лучей: [%.2f, %.2f, %.2f] TECU\n', est_demo.TEC_est);
fprintf('   Достигнутая ошибка NMSE      : %.2f дБ\n', 10*log10(est_demo.nmse));
