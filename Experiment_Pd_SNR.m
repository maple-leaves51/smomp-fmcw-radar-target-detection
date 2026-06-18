function Experiment_Pd_SNR()
clc; close all;

%% ================== 1) Radar Params ==================
radar_parameters.max_range    = 25;
radar_parameters.max_velocity = 20;
radar_parameters.L            = 128;
radar_parameters.N            = 256;
radar_parameters.B            = 1500e6;
radar_parameters.f_start      = 78e9;
radar_parameters.T            = 50e-6;
radar_parameters.TRRI         = 60e-6;
radar_parameters.f_s          = 5e6;
radar_parameters.T_s          = 1/radar_parameters.f_s;
radar_parameters.S            = radar_parameters.B/radar_parameters.T;
c                             = 3e8;

radar_parameters.A            = 8;
radar_parameters.P            = 4;
radar_parameters.lambda       = c / radar_parameters.f_start;
radar_parameters.d            = radar_parameters.lambda/2;

[del_R, del_v, ~, ~] = Get_Resolutions(radar_parameters, c);

F_n = (1/sqrt(radar_parameters.N)) * dftmtx(radar_parameters.N);
F_l = (1/sqrt(radar_parameters.L)) * dftmtx(radar_parameters.L);

rng(0);

%% ================== 2) Target Scenario ==================
target_ranges     = [7, 5, 4, 5];
target_velocities = [-10, 5, 7, -6];
target_angles     = [10, 30, 55, -90] * (pi/180);
k_targets         = numel(target_ranges);

%% ================== 3) Experiment Control ==================
SNR_dB_vec  = -50:2:0;

N_mc_signal = 100;         % 先跑通；建议最终>100
PRINT_EACH_FRAME = false; % true会刷屏，很慢。建议默认false。

%% ================== 4) CFAR Setting ==================
guard_win = [2,2];
train_win = [2,2];
cfar_mode = 0;

% 选择固定虚警方式：
USE_FIXED_NFA = true;     % true: 固定每帧虚警数(用期望换算Pfa)；false: 固定 Pfa
TARGET_NFA = 1;           % 期望每帧虚警数（近似：Pfa≈NFA/Ncells）
TARGET_PFA = 1e-4;        % 固定单元虚警概率

% 训练单元数 Nt（二维矩形训练窗）
Gr = guard_win(1); Gd = guard_win(2);
Tr = train_win(1); Td = train_win(2);
N_total = (2*(Tr+Gr)+1) * (2*(Td+Gd)+1);
N_guard = (2*Gr+1) * (2*Gd+1);
Nt = N_total - N_guard;

% RD 单元数
Ncells = radar_parameters.N * radar_parameters.L;

if USE_FIXED_NFA
    Pfa_use = max(min(TARGET_NFA / Ncells, 1e-2), 1e-12);
    FA_MODE_STR = sprintf('Fixed NFA≈%g/frame (Pfa≈%.2e)', TARGET_NFA, Pfa_use);
else
    Pfa_use = TARGET_PFA;
    FA_MODE_STR = sprintf('Fixed Pfa=%.2e', Pfa_use);
end

% CA-CFAR 阈值倍率 alpha
alpha = Nt * (Pfa_use^(-1/Nt) - 1);

fprintf('=============================================================\n');
fprintf('CFAR CONFIG\n');
fprintf('  guard=[%d,%d], train=[%d,%d], Nt=%d, Ncells=%d\n', Gr, Gd, Tr, Td, Nt, Ncells);
fprintf('  %s\n', FA_MODE_STR);
fprintf('  alpha = %.6f\n', alpha);
fprintf('=============================================================\n');

%% ================== 5) CS Params ==================
subsampling_rows = 0.5;
subsampling_cols = 0.5;
mode_sub         = 1;
max_iterations   = k_targets*3;

stop_mode    = 4;
epsilon_cs   = 1650;
epsilon_diff = 0.1;
tau_cs       = 100;
normalized   = 0.05;

epsilon_omp  = 0.05;

%% ================== 6) Outputs ==================
Pd_FFT   = zeros(size(SNR_dB_vec));
Pd_OMP   = zeros(size(SNR_dB_vec));
Pd_SOMP  = zeros(size(SNR_dB_vec));
Pd_SMOMP = zeros(size(SNR_dB_vec));

AvgNFA_FFT   = zeros(size(SNR_dB_vec));
AvgNFA_OMP   = zeros(size(SNR_dB_vec));
AvgNFA_SOMP  = zeros(size(SNR_dB_vec));
AvgNFA_SMOMP = zeros(size(SNR_dB_vec));

%% ================== 7) Main Loop ==================
tStart = tic;

for s = 1:numel(SNR_dB_vec)
    SNR_dB = SNR_dB_vec(s);

    fprintf('\n====================================================================================================\n');
    fprintf(' SNR = %d dB | %s | alpha=%.4f | Frames=%d | K=%d\n', ...
        SNR_dB, FA_MODE_STR, alpha, N_mc_signal, k_targets);
    fprintf('====================================================================================================\n');

    hit_fft = 0; hit_omp = 0; hit_somp = 0; hit_smomp = 0;
    fa_fft_total = 0; fa_omp_total = 0; fa_somp_total = 0; fa_smomp_total = 0;

    total_targets = N_mc_signal * k_targets;
% 超时处理
    TMAX = 60;  % seconds, timeout threshold
    
    valid_fft   = 0;
    valid_omp   = 0;
    valid_somp  = 0;
    valid_smomp = 0;

    radar_parameters.timeout_somp_s  = TMAX;
    radar_parameters.timeout_smomp_s = TMAX;
    radar_parameters.timeout_omp_s   = TMAX;
    for m = 1:N_mc_signal
    if mod(m,1)==0
        fprintf('  Frame %3d/%3d ... ', m, N_mc_signal);
    end
        Rx    = GenerateMultiple_Target_Multi_Sensor_AdcData(radar_parameters, k_targets, target_ranges, target_velocities, target_angles);
        Noise = Generate_Noise_Change(radar_parameters, SNR_dB, Rx);
        X     = Rx + Noise;

  % FFT
    t1 = tic;
    map_fft = run_pipeline_fft(X);
    [h1,f1] = eval_hit_fa(map_fft, alpha);
    t_fft = toc(t1);

    % OMP
    t2 = tic;
    map_omp = run_pipeline_omp(X);
    [h2,f2] = eval_hit_fa(map_omp, alpha);
    t_omp = toc(t2);

    % SOMP
    t3 = tic;
    map_somp = run_pipeline_somp(X);
    [h3,f3] = eval_hit_fa(map_somp, alpha);
    t_somp = toc(t3);

    % SMOMP
    t4 = tic;
    map_smomp = run_pipeline_smomp(X);
    [h4,f4] = eval_hit_fa(map_smomp, alpha);
    t_smomp = toc(t4);

    hit_fft   = hit_fft   + h1;  fa_fft_total   = fa_fft_total   + f1;
    hit_omp   = hit_omp   + h2;  fa_omp_total   = fa_omp_total   + f2;
    hit_somp  = hit_somp  + h3;  fa_somp_total  = fa_somp_total  + f3;
    hit_smomp = hit_smomp + h4;  fa_smomp_total = fa_smomp_total + f4;


            fprintf('t[s]= FFT %.2f | OMP %.2f | SOMP %.2f | SMOMP %.2f\n', t_fft, t_omp, t_somp, t_smomp);
    drawnow;  % 强制刷新输出（有时很有用）
    end

    Pd_FFT(s)   = hit_fft   / total_targets;
    Pd_OMP(s)   = hit_omp   / total_targets;
    Pd_SOMP(s)  = hit_somp  / total_targets;
    Pd_SMOMP(s) = hit_smomp / total_targets;

    AvgNFA_FFT(s)   = fa_fft_total   / N_mc_signal;
    AvgNFA_OMP(s)   = fa_omp_total   / N_mc_signal;
    AvgNFA_SOMP(s)  = fa_somp_total  / N_mc_signal;
    AvgNFA_SMOMP(s) = fa_smomp_total / N_mc_signal;

    % -------- 表格打印（按你给的风格）--------
    fprintf('----------------------------------------------------------------------------------------------------\n');
    fprintf(' %-8s | %-10s | %-12s | %-9s | %-7s | %-12s | %-10s\n', ...
        'Method','alpha','Pfa(use)','Detected','Missed','Total FAs','Pd(%)');
    fprintf('----------------------------------------------------------------------------------------------------\n');
    fprintf(' %-8s | %-10.2f | %-12.3e | %-9d | %-7d | %-12d | %-9.2f\n', ...
        'FFT',   alpha, Pfa_use, hit_fft,   total_targets-hit_fft,   fa_fft_total,   Pd_FFT(s)*100);
    fprintf(' %-8s | %-10.2f | %-12.3e | %-9d | %-7d | %-12d | %-9.2f\n', ...
        'OMP',   alpha, Pfa_use, hit_omp,   total_targets-hit_omp,   fa_omp_total,   Pd_OMP(s)*100);
    fprintf(' %-8s | %-10.2f | %-12.3e | %-9d | %-7d | %-12d | %-9.2f\n', ...
        'SOMP',  alpha, Pfa_use, hit_somp,  total_targets-hit_somp,  fa_somp_total,  Pd_SOMP(s)*100);
    fprintf(' %-8s | %-10.2f | %-12.3e | %-9d | %-7d | %-12d | %-9.2f\n', ...
        'SMOMP', alpha, Pfa_use, hit_smomp, total_targets-hit_smomp, fa_smomp_total, Pd_SMOMP(s)*100);
    fprintf('----------------------------------------------------------------------------------------------------\n');
    fprintf(' Avg NFA/frame: FFT %.2f | OMP %.2f | SOMP %.2f | SMOMP %.2f\n', ...
        AvgNFA_FFT(s), AvgNFA_OMP(s), AvgNFA_SOMP(s), AvgNFA_SMOMP(s));
    fprintf('====================================================================================================\n');

end

fprintf('\nDone. Elapsed %.2f s\n', toc(tStart));

%% ================== 8) Plot (paper unified style, match benchmark figures) ==================

% ---- unified style: EXACT match to your benchmark standard ----
fontName  = 'Times New Roman';
fontSize  = 10;     % 与标准一致（你标准图是10）
lw        = 1.8;    % 与标准一致
ms        = 7;      % 与标准一致
axLW      = 1.1;    % 与标准一致
gridAlpha = 0.3;    % 与标准一致

% short title suffix (keep, but do not over-style)
if USE_FIXED_NFA
    modeShort = sprintf('Fixed NFA\\approx%g/frame (Pfa\\approx%.2e)', TARGET_NFA, Pfa_use);
else
    modeShort = sprintf('Fixed Pfa=%.2e', Pfa_use);
end

% =================== Figure 1: Pd vs SNR ===================
fig1 = figure('Color','w','Position',[120 120 640 520]);
ax1 = axes(fig1); hold(ax1,'on');
set(ax1,'FontName',fontName,'FontSize',fontSize,'LineWidth',axLW);

% IMPORTANT: plot order MUST match benchmark order to keep default colors consistent
% Order: FFT -> SOMP -> SMOMP -> OMP
p0 = plot(ax1, SNR_dB_vec, Pd_FFT,   '-o', 'LineWidth',lw, 'MarkerSize',ms);
p1 = plot(ax1, SNR_dB_vec, Pd_SOMP,  '-s', 'LineWidth',lw, 'MarkerSize',ms);
p2 = plot(ax1, SNR_dB_vec, Pd_SMOMP, '-^', 'LineWidth',lw, 'MarkerSize',ms);
p3 = plot(ax1, SNR_dB_vec, Pd_OMP,   '-d', 'LineWidth',lw, 'MarkerSize',ms);

xlabel(ax1, 'SNR (dB)');
ylabel(ax1, 'P_d');
legend(ax1, [p0 p1 p2 p3], {'FFT','SOMP','SMOMP','OMP'}, 'Location','northwest');

grid(ax1,'on'); ax1.GridLineStyle='--'; ax1.GridAlpha=gridAlpha; box(ax1,'on');
title(ax1, sprintf('P_d vs SNR (%s)', modeShort));
ylim(ax1, [0 1]);

set(fig1, 'Renderer', 'painters');


% =================== Figure 2: Avg false alarms per frame vs SNR ===================
fig2 = figure('Color','w','Position',[120 120 640 520]);
ax2 = axes(fig2); hold(ax2,'on');
set(ax2,'FontName',fontName,'FontSize',fontSize,'LineWidth',axLW);

% IMPORTANT: same order for consistent color mapping
q0 = plot(ax2, SNR_dB_vec, AvgNFA_FFT,   '-o', 'LineWidth',lw, 'MarkerSize',ms);
q1 = plot(ax2, SNR_dB_vec, AvgNFA_SOMP,  '-s', 'LineWidth',lw, 'MarkerSize',ms);
q2 = plot(ax2, SNR_dB_vec, AvgNFA_SMOMP, '-^', 'LineWidth',lw, 'MarkerSize',ms);
q3 = plot(ax2, SNR_dB_vec, AvgNFA_OMP,   '-d', 'LineWidth',lw, 'MarkerSize',ms);

xlabel(ax2, 'SNR (dB)');
ylabel(ax2, 'Avg N_{FA} per frame');
legend(ax2, [q0 q1 q2 q3], {'FFT','SOMP','SMOMP','OMP'}, 'Location','northwest');

grid(ax2,'on'); ax2.GridLineStyle='--'; ax2.GridAlpha=gridAlpha; box(ax2,'on');
title(ax2, sprintf('Achieved Avg N_{FA} per frame (%s)', modeShort));

if USE_FIXED_NFA
    yline(ax2, TARGET_NFA, '--', 'LineWidth',1.2);
end

set(fig2, 'Renderer', 'painters');
%% ====================== nested helpers ======================

    function integrated_map = run_pipeline_fft(X)
        X_2d   = find_2d_dft(X, radar_parameters, F_n, F_l);
        Z_swap = Get_frequency_swapping_2d(X_2d, radar_parameters);
        integrated_map = Get_Non_Coherent_Data(Z_swap);
    end

    function integrated_map = run_pipeline_omp(X)
        [X_sub, A_sub, B_sub] = Get_subsampled_ADC_Data(X, subsampling_rows, subsampling_cols, mode_sub);
        H1 = transpose(B_sub) * (F_l)';
        H2 = (A_sub * (conj(F_n)));
        Z  = OMP_FMCW_Radar(X_sub, H1, H2, epsilon_omp, max_iterations, radar_parameters);
        Z_swap = Get_frequency_swapping_2d(Z, radar_parameters);
        integrated_map = Get_Non_Coherent_Data(Z_swap);
    end

    function integrated_map = run_pipeline_somp(X)
        [X_sub, A_sub, B_sub] = Get_subsampled_ADC_Data(X, subsampling_rows, subsampling_cols, mode_sub);
        H1 = transpose(B_sub) * (F_l)';
        H2 = (A_sub * (conj(F_n)));
        Z  = SOMP_FMCW_Radar(X_sub, H1, H2, epsilon_cs, radar_parameters, ...
            stop_mode, tau_cs, normalized, max_iterations, epsilon_diff);
        Z_swap = Get_frequency_swapping_2d(Z, radar_parameters);
        integrated_map = Get_Non_Coherent_Data(Z_swap);
    end

    function integrated_map = run_pipeline_smomp(X)
        [X_sub, A_sub, B_sub] = Get_subsampled_ADC_Data(X, subsampling_rows, subsampling_cols, mode_sub);
        H1 = transpose(B_sub) * (F_l)';
        H2 = (A_sub * (conj(F_n)));
        Z  = SMOMP_FMCW_Radar4_mem( ...
            X_sub, H1, H2, epsilon_cs, radar_parameters, ...
            stop_mode, tau_cs, normalized, max_iterations, epsilon_diff, ...
            'full', 64, true, 0.5, 0.5);
        Z_swap = Get_frequency_swapping_2d(Z, radar_parameters);
        integrated_map = Get_Non_Coherent_Data(Z_swap);
    end

    function [hit_cnt, fa_cnt] = eval_hit_fa(integrated_map, thr_alpha)
        % 用 CFAR 找峰 -> 提取(range,vel) -> gating 匹配 hit；未匹配的检测峰=虚警数
        [CFAR_out, ~, ~] = ca_cfar_2d_n(integrated_map, guard_win, train_win, thr_alpha, radar_parameters, cfar_mode);
        tgt_struct = Range_Doppler_info_Extraction_n(CFAR_out, radar_parameters, del_R, del_v, thr_alpha);

        hit_cnt = 0; fa_cnt = 0;
        if ~isstruct(tgt_struct) || ~isfield(tgt_struct,'data') || isempty(tgt_struct.data)
            return;
        end

        det_ranges = tgt_struct.data(:,1);
        det_vels   = tgt_struct.data(:,2);
        n_det      = size(tgt_struct.data,1);

        tol_R = 1.5 * del_R;
        tol_V = 1.5 * del_v;

        used = false(n_det,1);
        for k = 1:k_targets
            dRk = abs(det_ranges - target_ranges(k));
            dVk = abs(det_vels   - target_velocities(k));
            cand = find((dRk <= tol_R) & (dVk <= tol_V) & (~used));
            if ~isempty(cand)
                [~,ix] = min(dRk(cand) + dVk(cand));
                used(cand(ix)) = true;
                hit_cnt = hit_cnt + 1;
            end
        end

        fa_cnt = sum(~used); % 未匹配到真实目标的检测峰
    end

end
