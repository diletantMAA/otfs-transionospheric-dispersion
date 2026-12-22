function ch = ionosphere_channel_model(params)
%IONOSPHERE_CHANNEL_MODEL Электродинамическая модель широкополосного
% трансионосферного канала с учётом 1-го, 2-го и 3-го приближений
% показателя преломления и полиномиальной фазовой дисперсии.
%
% Входные параметры (структура params):
%   f_p        - несущая частота радиосигнала, Гц (по умолчанию 600e6)
%   B          - ширина полосы частот сигнала, Гц (по умолчанию 100e6)
%   N          - число поднесущих по оси задержки (по умолчанию 256)
%   M          - число слотов по оси Доплера (по умолчанию 16)
%   N_g        - длина защитного интервала, отсчёты (по умолчанию 64)
%   TEC_vert   - вектор вертикального ПЭС лучей, TECU, либо:
%   TEC_slant  - вектор наклонного ПЭС лучей, TECU (приоритет, если задан)
%   elev_deg   - угол места КА, градусы (по умолчанию 20)
%   tau0_sec   - вектор начальных задержек лучей, с
%   nu_Hz      - вектор доплеровских сдвигов лучей, Гц
%   amp_dB     - вектор относительных мощностей лучей, дБ
%   phi0_rad   - вектор начальных фаз лучей, рад
%   approx_ord - порядок приближения эйконала: 1, 2 или 3 (по умолчанию 2)
%
% Выходная структура ch:
%   s_l, b_l, v_l - параметры дисперсии 2-го и 3-го порядков каждого луча
%   B_k           - полоса когерентности каждого луча, Гц
%   p_l           - безразмерный коэффициент дисперсности B / B_k
%   W_l           - эффективная ширина шлейфа в DD-области, отсчёты
%   q_dB          - энергетические потери пика ИХ (PDP), дБ
%   H_freq        - матрица частотных откликов лучей [N x L]
%   h_delay       - матрица профилей задержки лучей [N_g x L]
%   H_DD_eff      - полная матрица канала в DD-области

if nargin < 1, params = struct(); end
if ~isfield(params, 'f_p'),        params.f_p = 600e6; end
if ~isfield(params, 'B'),          params.B = 100e6; end
if ~isfield(params, 'N'),          params.N = 256; end
if ~isfield(params, 'M'),          params.M = 16; end
if ~isfield(params, 'N_g'),        params.N_g = 64; end
if ~isfield(params, 'elev_deg'),   params.elev_deg = 20; end
if ~isfield(params, 'approx_ord'), params.approx_ord = 2; end

c_light = 2.997925e8;       % скорость света, м/с
K_ion   = 40.308;           % постоянная ионосферы, м^3/с^2 (k = 2*K = 80.616)
TECU    = 1e16;             % 1 TECU = 10^16 эл/м^2
gamma_k = 1.25;             % параметр критерия полосы когерентности
R_E     = 6371e3;           % средний радиус Земли, м
h_max   = 320e3;            % высота максимума слоя F2, м

% Геометрический фактор наклонности с учётом сферичности Земли
theta_rad = deg2rad(params.elev_deg);
slant_factor = 1 ./ cos(asin((R_E / (R_E + h_max)) * cos(theta_rad)));

if isfield(params, 'TEC_slant')
    TEC_l = params.TEC_slant(:).';
else
    if ~isfield(params, 'TEC_vert'), params.TEC_vert = [22, 26, 18]; end
    TEC_l = params.TEC_vert(:).' .* slant_factor;
end

L = length(TEC_l);
if ~isfield(params, 'tau0_sec')
    params.tau0_sec = [12, 16, 23] / params.B;
end
if ~isfield(params, 'nu_Hz')
    df_sub = params.B / params.N;
    T_slot = 1 / df_sub;
    params.nu_Hz = [1.0, -2.0, 3.0] / (params.M * T_slot);
end
if ~isfield(params, 'amp_dB'),   params.amp_dB = [0, -4.5, -8.0]; end
if ~isfield(params, 'phi0_rad'), params.phi0_rad = [0.2, -1.1, 0.8]; end

A_l   = 10.^(params.amp_dB(:).' / 20);
A_l   = A_l / norm(A_l);
phi0  = params.phi0_rad(:).';
tau0  = params.tau0_sec(:).';
nu_l  = params.nu_Hz(:).';

% Интегральные коэффициенты эйконала alpha_1, alpha_2, alpha_3
Nt_m2  = TEC_l * TECU;
H_eff  = 220e3; % эффективная толщина слоя Эпштейна, м
Nm_est = Nt_m2 ./ (H_eff * slant_factor);

alpha_1 = (2 * pi * K_ion / c_light) .* Nt_m2;
alpha_2 = zeros(1, L);
alpha_3 = zeros(1, L);
if params.approx_ord >= 2
    % Интеграл квадрата концентрации для профиля Эпштейна: int(Ne^2 dz) = (2/3)*Nm*Nt
    int_Ne2 = (2/3) .* Nm_est .* Nt_m2;
    alpha_2 = (pi * (2*K_ion)^2 / (4 * c_light)) .* int_Ne2;
end
if params.approx_ord >= 3
    int_Ne3 = (8/15) .* (Nm_est.^2) .* Nt_m2;
    alpha_3 = (pi * (2*K_ion)^3 / (8 * c_light)) .* int_Ne3;
end

fp = params.f_p;
s_l = -(1/pi) .* (alpha_1 ./ fp^3 + 6 * alpha_2 ./ fp^5 + 15 * alpha_3 ./ fp^7);
v_l =  (3/pi) .* (alpha_1 ./ fp^4 + 10 * alpha_2 ./ fp^6 + 35 * alpha_3 ./ fp^8);
b_l = 0.5 .* v_l;

% Полоса когерентности, коэффициент дисперсности, ширина шлейфа и потери PDP
B_k = gamma_k ./ sqrt(pi .* abs(s_l));
p_l = params.B ./ B_k;
W_l = 1 + 0.5 .* abs(s_l) .* (params.B^2) + 0.25 .* abs(b_l) .* (params.B^3);
q_dB = 10 * log10(W_l);

% Сетка частот и формирование откликов лучей
N = params.N;
M = params.M;
N_g = params.N_g;
df = params.B / N;
T_sym = 1 / df;
xi = ((0:N-1).' - N/2) * df;

H_freq  = zeros(N, L);
h_delay = zeros(N_g, L);
dft_mat = exp(1j * 2*pi * (0:N-1).' * (0:N_g-1) / N) / N;

for m = 1:L
    % Центрирование линейного сдвига ГВЗ от кубического члена
    tau_eff = tau0(m) - (1/12) * b_l(m) * params.B^2;
    phase_m = phi0(m) + 2*pi * tau_eff .* xi + pi * s_l(m) .* (xi.^2) + (2*pi/3) * b_l(m) .* (xi.^3);
    H_freq(:, m)  = A_l(m) .* exp(-1j * phase_m);
    h_delay(:, m) = (dft_mat.') * H_freq(:, m);
end

% Доплеровские индексы (включая возможный дробный Доплер)
lambda_norm = nu_l * M * T_sym;

ch = struct();
ch.params       = params;
ch.slant_factor = slant_factor;
ch.TEC_slant    = TEC_l;
ch.A_l          = A_l;
ch.phi0_l       = phi0;
ch.tau0_l       = tau0;
ch.nu_l         = nu_l;
ch.lambda_norm  = lambda_norm;
ch.s_l          = s_l;
ch.b_l          = b_l;
ch.v_l          = v_l;
ch.B_k          = B_k;
ch.p_l          = p_l;
ch.W_l          = W_l;
ch.q_dB         = q_dB;
ch.xi           = xi;
ch.H_freq       = H_freq;
ch.h_delay      = h_delay;
end
