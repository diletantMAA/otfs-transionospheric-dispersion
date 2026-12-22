# OTFS Transionospheric Dispersion Simulation Suite
# Программный комплекс моделирования широкополосного трансионосферного канала с модуляцией OTFS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25537209.svg)](https://doi.org/10.5281/zenodo.25537209)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2021a%2B%20%7C%20R2025b-blue.svg)](https://www.mathworks.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## 🇷🇺 Описание на русском языке

Настоящий репозиторий содержит открытый комплекс программ на языке MATLAB и расширенное математическое приложение для имитационного моделирования, оценки параметров и адаптивной компенсации нелинейной частотной дисперсии в широкополосных трансионосферных радиоканалах спутниковой связи (5G/6G NTN, системы НКА/СКА) и космических радиолокаторов с синтезированной апертурой (РСА диапазонов VHF, P, UHF, L, S) при использовании модуляции в ортогональном частотно-временном пространстве (**OTFS**).

Комплекс разработан в **АО «НВП „ПРОТЕК“» (г. Воронеж)** в рамках цикла исследований по переносу методов компенсации внутримодовой дисперсии из широкополосных декаметровых (ДКМВ) радиолиний в трансионосферные каналы УВЧ- и СВЧ-диапазонов.

### Ключевые возможности программного комплекса
1. **Электродинамическая модель канала (`ionosphere_channel_model.m`):**
   - Расчёт фазо-частотной и дисперсионной характеристик трансионосферного канала с учётом 1-го ($\alpha_1$), 2-го ($\alpha_2$) и 3-го ($\alpha_3$) приближений геометрической оптики по относительной частоте $\hat{f} = f_p / f_{\text{кр}}$.
   - Пересчёт вертикального полного электронного содержания (ПЭС, $\mathrm{TEC}$) в наклонное вдоль луча визирования космического аппарата при произвольных углах места $\theta_S \in [5^\circ; 90^\circ]$ с учётом сферичности Земли и высоты максимума слоя F2.
   - Вычисление наклона $s_l$ и вогнутости $v_l = 2b_l$ группового времени запаздывания (ГВЗ), полосы когерентности $B_{k,l}$, коэффициента дисперсности $p_l = B / B_{k,l}$, эффективной ширины шлейфа в области «задержка — Доплер» $W_l$ и энергетических потерь пиковой мощности импульсной характеристики $q_l$ (дБ).
2. **Тракт формирования и демодуляции OTFS поверх OFDM (`otfs_mod_demod.m`):**
   - Двухступенчатая программная реализация OTFS (прекодер ISFFT + преобразование Гейзенберга на передаче, преобразование Вигнера + декодер SFFT на приёме).
   - Формирование встроенного пилотного импульса (embedded pilot) с двумерной защитной зоной $(2N_g - 1) \times (2\Lambda_{\max} + 1)$ и моделирование прохождения через многолучевой диспергирующий канал с целочисленным и дробным эффектом Доплера (ядро Дирихле).
3. **Двухконтурный параметрический алгоритм оценки канала (`ea_omp_parametric_gnss.m`):**
   - **Внешний («медленный») контур:** инициализация начальных значений дисперсии $(s^{(0)}, b^{(0)})$ по данным двухчастотных кодово-фазовых измерений ГНСС с учётом стохастической погрешности $\Delta\mathrm{TEC}_{\text{ГНСС}}$.
   - **Внутренний («быстрый») контур:** трёхэтапный параметрический алгоритм жадного поиска с агрегацией энергии (EA-OMP):
     - *Этап 1:* обнаружение опорных задержек и доплеровских индексов лучей с инкрементальной QR-ортогонализацией Грама — Шмидта;
     - *Этап 2:* покомпонентное уточнение вектора $(\tau_{0m}, s_m, b_m)$ и наклонного ПЭС $\widehat{\mathrm{TEC}}_m$ каждого луча методом Гаусса — Ньютона с обезразмериванием матрицы Якоби на степени полосы $B$;
     - *Этап 3:* подавление взаимного захвата энергии перекрывающихся дисперсионных шлейфов весовым масштабированием словаря $\chi_m^{-1/2}$.
4. **Информационные границы точности (`compute_fim_barankin.m`):**
   - Построение блочной информационной матрицы Фишера размерности $5L \times 5L$ и исключение сопутствующих параметров $(A_m, \phi_{0m})$ через дополнение Шура.
   - Вычисление локальной границы Крамера — Рао (CRB), гибридной байесовской границы Ван Триса (BCRB) для двухконтурного комплекса и глобальной неасимптотической границы Баранкина в матричной форме Маколи — Сейдмана (MSB) для анализа порогового эффекта при низких отношениях сигнал/шум.

### Структура репозитория

| Файл | Назначение |
| :--- | :--- |
| `run_all_figures.m` | Главный скрипт: запускает расчёты, строит основные и дополнительные графики и формирует текстовый отчёт `simulation_report.txt` |
| `ionosphere_channel_model.m` | Электродинамическая модель многолучевого трансионосферного канала (1–3 приближения эйконала, расчёт $s_l, b_l, B_k, p_l, W_l, q_l$) |
| `otfs_mod_demod.m` | Модулятор/демодулятор OTFS поверх тракта OFDM со встроенным пилотом и учётом дробного Доплера |
| `ea_omp_parametric_gnss.m` | Двухконтурный трёхэтапный параметрический алгоритм оценки канала и ПЭС отдельных лучей |
| `compute_fim_barankin.m` | Расчёт блочной матрицы Фишера, дополнения Шура, границ Крамера — Рао, Ван Триса и Баранкина / Маколи — Сейдмана |
| `Supplement_Extended_Simulation.pdf` | Расширенное техническое приложение с полными математическими выводами производных и дополнительными результатами моделирования для диапазонов VHF, P, UHF, L и S |
| `simulation_report.txt` | Автоматически генерируемый численный протокол работы алгоритмов |

### Быстрый запуск
Откройте MATLAB, перейдите в папку репозитория и выполните команду:
```matlab
run('run_all_figures.m')
```

---

## 🇬🇧 English Description

This repository provides an open-source MATLAB simulation suite and an extended technical supplement for modeling, parameter estimation, and adaptive compensation of nonlinear frequency dispersion in wideband transionospheric satellite communication links (5G/6G NTN, LEO/MEO constellations) and spaceborne synthetic aperture radars (VHF, P, UHF, L, and S bands) using **Orthogonal Time Frequency Space (OTFS)** modulation.

### Key Features
1. **Electrodynamic Channel Model (`ionosphere_channel_model.m`):**
   - Computes the phase and group delay dispersion characteristics of the transionospheric channel using 1st, 2nd, and 3rd order geometric-optics approximations ($\alpha_1, \alpha_2, \alpha_3$) with respect to the normalized frequency $\hat{f} = f_p / f_{\text{cr}}$.
   - Converts vertical Total Electron Content ($\mathrm{TEC}$) to slant $\mathrm{TEC}$ for arbitrary spacecraft elevation angles $\theta_S \in [5^\circ; 90^\circ]$ accounting for Earth and ionospheric F2-layer sphericity.
   - Evaluates group delay slope $s_l$, curvature $v_l = 2b_l$, coherence bandwidth $B_{k,l}$, dispersiveness ratio $p_l = B / B_{k,l}$, effective delay-Doppler tail width $W_l$, and peak Power Delay Profile (PDP) loss $q_l$ (dB).
2. **OTFS over OFDM Transceiver (`otfs_mod_demod.m`):**
   - Software-defined two-step OTFS implementation (ISFFT + Heisenberg transform at the transmitter; Wigner transform + SFFT at the receiver).
   - Embedded pilot generation with a 2D guard zone $(2N_g - 1) \times (2\Lambda_{\max} + 1)$ and multipath dispersive propagation supporting both integer and fractional Doppler shifts via the Dirichlet kernel.
3. **Two-Loop Parametric Channel Estimator (`ea_omp_parametric_gnss.m`):**
   - **Outer ("Slow") Loop:** Initializes dispersion parameters $(s^{(0)}, b^{(0)})$ from dual-frequency GNSS code-phase measurements subject to stochastic error $\Delta\mathrm{TEC}_{\text{GNSS}}$.
   - **Inner ("Fast") Loop:** Three-stage parametric Energy-Aggregating Orthogonal Matching Pursuit (EA-OMP) algorithm:
     - *Stage 1:* Coarse delay-Doppler skeleton detection with incremental Gram--Schmidt QR orthogonalization;
     - *Stage 2:* Per-ray Gauss--Newton refinement of $(\tau_{0m}, s_m, b_m)$ and slant $\widehat{\mathrm{TEC}}_m$ using bandwidth-normalized Jacobian conditioning;
     - *Stage 3:* Dictionary block scaling via overlap penalty factor $\chi_m^{-1/2}$ to resolve closely spaced dispersive tails.
4. **Information-Theoretic Bounds (`compute_fim_barankin.m`):**
   - Exact $5L \times 5L$ block Fisher Information Matrix (FIM) and nuisance parameter elimination via the Schur complement.
   - Asymptotic Cramer--Rao Bound (CRB), hybrid Bayesian Van Trees bound (BCRB) for two-loop fusion, and discrete non-asymptotic Barankin / McAulay--Seidman bound (MSB) for threshold SNR prediction.

### Quick Start
In MATLAB, navigate to the repository root folder and run:
```matlab
run('run_all_figures.m')
```

---

## Цитирование / Citation

При использовании материалов и программного кода просим ссылаться на работы авторов:

1. *Малютин А. А., Портниченко М. Д., Зюзин А. Н.* Оценка параметров и адаптивная компенсация нелинейной частотной дисперсии в широкополосных трансионосферных каналах с модуляцией OTFS // Физика волновых процессов и радиотехнические системы. — 2026.
2. *Малютин А. А., Портниченко М. Д., Зюзин А. Н.* Оценка параметров широкополосного трансионосферного канала с OTFS модуляцией // X Всероссийская микроволновая конференция (23–27 ноября 2026 г., Москва): аннотации к докладам. — М.: ИРЭ им. В. А. Котельникова РАН, 2026. — С. 27.
3. *Malyutin A. A., Portnichenko M. D., Zyuzin A. N.* OTFS Transionospheric Dispersion Simulation Suite (MATLAB Source Code and Technical Supplement), v1.0.0. — Zenodo, 2026. — DOI: [https://doi.org/10.5281/zenodo.25537209](https://doi.org/10.5281/zenodo.25537209).
