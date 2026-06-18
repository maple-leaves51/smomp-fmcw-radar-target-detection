clc; clear; close all;

% =========================================================================
% FMCW Radar Simulation + Detection Pipeline
%   Baseline: FFT + non-coherent integration + 2D CA-CFAR + angle estimation
%   CS Recon: OMP / SOMP / SMOMP (separable) + same post-processing chain
%
% 说明
%   1) 本脚本在你原有主流程基础上“扩展并对齐”四条支路：FFT、OMP、SOMP、SMOMP
%   2) 为便于理解，增加关键中间变量的表格打印（参数/耗时/检测统计）
%   3) 默认仅做单次仿真（便于调试）。
% =========================================================================

%% ====================== 1. 雷达系统参数配置 ======================
radar_parameters.max_range    = 25;        % 最大不模糊距离 (m)
radar_parameters.max_velocity = 20;        % 最大不模糊速度 (m/s)
radar_parameters.L            = 128;       % chirp 数
radar_parameters.N            = 256;       % 每 chirp 采样点数
radar_parameters.B            = 1500e6;    % 扫频带宽 (Hz)
radar_parameters.f_start      = 78e9;      % 载波起始频率 (Hz)
radar_parameters.T            = 50e-6;     % chirp 时长 (s)
radar_parameters.TRRI         = 60e-6;     % chirp repetition interval (s)
radar_parameters.f_s          = 5e6;       % ADC 采样率 (Hz)
radar_parameters.T_s          = 1/radar_parameters.f_s;
radar_parameters.S            = radar_parameters.B/radar_parameters.T;
c                             = 3e8;

%% ====================== 2. 目标参数配置 ======================
k_targets         = 4;
target_ranges     = [7, 5, 4, 5];               % m
target_velocities = [-10, 5, 7, -6];            % m/s
radar_parameters.A = 8;                          % Rx antennas
radar_parameters.P = 4;                          % Sensors
target_angles     = [10, 30, 55, -90] * (pi/180);

radar_parameters.lambda = c / radar_parameters.f_start;
radar_parameters.d      = radar_parameters.lambda/2;

%% ====================== 3. 生成回波 + 加噪 ======================
Rx  = GenerateMultiple_Target_Multi_Sensor_AdcData( ...
        radar_parameters, k_targets, target_ranges, target_velocities, target_angles );

SNR_dB = -10;
Noise  = Generate_Noise_Change(radar_parameters, SNR_dB, Rx);
X      = Rx + Noise;

%% ====================== 4. 降采样（压缩采样） ======================
subsampling_rows = 0.5;
subsampling_cols = 0.5;
mode             = 1;    % 0均匀 1随机 2不降采样
[X_subsampled, A_sub, B_sub] = Get_subsampled_ADC_Data(X, subsampling_rows, subsampling_cols, mode);

%% ====================== 5. DFT 与网格 ======================
F_n  = (1/sqrt(radar_parameters.N)) * dftmtx(radar_parameters.N);
F_l  = (1/sqrt(radar_parameters.L)) * dftmtx(radar_parameters.L);

[del_R, del_v, v_grid, R_grid] = Get_Resolutions(radar_parameters, c);

%% ====================== 6. 打印关键“配置变量表” ======================
disp('==================== CONFIG SUMMARY ====================');
cfgTbl = table( ...
    radar_parameters.N, radar_parameters.L, radar_parameters.A, radar_parameters.P, ...
    radar_parameters.B, radar_parameters.f_start, radar_parameters.T, radar_parameters.f_s, ...
    subsampling_rows, subsampling_cols, mode, SNR_dB, ...
    del_R, del_v, ...
    'VariableNames', {'N','L','A','P','B_Hz','f_start_Hz','T_s','fs_Hz', ...
                      'sub_rows','sub_cols','sub_mode','SNR_dB','delR_m','delv_mps'} );
disp(cfgTbl);
disp('Targets (truth):');
trueTbl = table((1:k_targets)', target_ranges(:), target_velocities(:), (target_angles(:)*180/pi), ...
    'VariableNames', {'Target','Range_m','Velocity_mps','Angle_deg'});
disp(trueTbl);
disp('========================================================');

%% ====================== 7. Baseline: FFT 支路 ======================
% 2D-DFT（range-doppler）
X_2d = find_2d_dft(X, radar_parameters, F_n, F_l);

% 仅保留正频率（N/2）
Z_fft = Get_frequency_swapping_2d(X_2d, radar_parameters);

% 非相干积累
I_fft = Get_Non_Coherent_Data(Z_fft);

% CA-CFAR
running_mode   = 0;
training_cells = [2, 2];
guard_cells    = [2, 2];
thr_fft_dB     = 11.7;
[CFAR_fft, rb_fft, db_fft] = ca_cfar_2d_n(I_fft, training_cells, guard_cells, thr_fft_dB, radar_parameters, running_mode);

% 目标提取 + 角度估计（保持你原函数调用）
% target_fft     = Range_Doppler_info_Extraction_n(CFAR_fft, radar_parameters, del_R, del_v, thr_fft_dB);
% angles_fft_est = Get_Angle_estimation_FFT_v1zp(target_fft, radar_parameters, rb_fft, db_fft, Z_fft, 'estimated_angles_fft');
target_fft = Range_Doppler_info_Extraction_n(CFAR_fft, radar_parameters, del_R, del_v, thr_fft_dB);
angles_fft_est = Get_Angle_estimation_v3(target_fft, radar_parameters, Z_fft, 'estimated_angles_fft');
target_info_Extraction_n(target_fft, angles_fft_est);

%% ====================== 8. CS: 统一重构矩阵（H1,H2） ======================
% 注意：这里沿用你原主流程的写法
H1 = transpose(B_sub) * (F_l)';        % Doppler 维
H2 = (A_sub * conj(F_n));              % Range 维

%% ====================== 9. CS: OMP / SOMP / SMOMP 参数 ======================
% 建议：后续做算法对比时，把这些参数固定为“同一策略”或单独做参数敏感性分析

% --- OMP ---
omp.max_iterations = 8;
omp.epsilon        = 1650;             % OMP 文件内部目前主要由 residual ratio + max_iterations 控制

% --- SOMP ---
somp.stop_mode     = 4;
somp.epsilon       = 1650;
somp.epsilon_diff  = 0.1;
somp.max_iterations= 8;
somp.tau           = 100;
somp.normalized    = 0.05;

% --- SMOMP (mem-optimized separable) ---
smomp.stop_mode      = somp.stop_mode;
smomp.epsilon        = somp.epsilon;
smomp.epsilon_diff   = somp.epsilon_diff;
smomp.max_iterations = somp.max_iterations;
smomp.tau            = somp.tau;
smomp.normalized     = somp.normalized;
smomp.output_mode    = 'full';
smomp.block_size     = 64;
smomp.use_single     = true;
smomp.alpha          = 0.5;
smomp.beta_fuse      = 0.5;

disp('==================== CS PARAMS ====================');
paramTbl = table( ...
    omp.max_iterations, omp.epsilon, ...
    somp.stop_mode, somp.max_iterations, somp.epsilon, somp.epsilon_diff, somp.tau, somp.normalized, ...
    smomp.block_size, smomp.use_single, smomp.alpha, smomp.beta_fuse, ...
    'VariableNames', {'OMP_maxit','OMP_eps', ...
                      'SOMP_stop','SOMP_maxit','SOMP_eps','SOMP_epsdiff','SOMP_tau','SOMP_norm', ...
                      'SMOMP_block','SMOMP_single','SMOMP_alpha','SMOMP_beta'} );
disp(paramTbl);
disp('====================================================');

%% ====================== 10. CS: OMP 支路 ======================
t = tic;
Z_omp = OMP_FMCW_Radar(X_subsampled, H1, H2, omp.epsilon, omp.max_iterations, radar_parameters);
t_omp = toc(t);

Z_omp = Get_frequency_swapping_2d(Z_omp, radar_parameters);
I_omp = Get_Non_Coherent_Data(Z_omp);

thr_cs_dB = 11.7;  % 你原主流程对重构支路使用的阈值
[CFAR_omp, rb_omp, db_omp] = ca_cfar_2d_n(I_omp, training_cells, guard_cells, thr_cs_dB, radar_parameters, running_mode);

target_omp     = Range_Doppler_info_Extraction_n(CFAR_omp, radar_parameters, del_R, del_v, thr_cs_dB);
angles_omp_est = Get_Angle_estimation_v3(target_omp, radar_parameters, Z_omp, 'estimated_angles_omp');
target_info_Extraction_n(target_omp, angles_omp_est);

%% ====================== 11. CS: SOMP 支路 ======================
t = tic;
Z_somp = SOMP_FMCW_Radar(X_subsampled, H1, H2, somp.epsilon, radar_parameters, ...
                         somp.stop_mode, somp.tau, somp.normalized, somp.max_iterations, somp.epsilon_diff);
t_somp = toc(t);

Z_somp = Get_frequency_swapping_2d(Z_somp, radar_parameters);
I_somp = Get_Non_Coherent_Data(Z_somp);

[CFAR_somp, rb_somp, db_somp] = ca_cfar_2d_n(I_somp, training_cells, guard_cells, thr_cs_dB, radar_parameters, running_mode);

target_somp     = Range_Doppler_info_Extraction_n(CFAR_somp, radar_parameters, del_R, del_v, thr_cs_dB);
angles_somp_est = Get_Angle_estimation_v3(target_somp, radar_parameters, Z_somp, 'estimated_angles_somp');
target_info_Extraction_n(target_somp, angles_somp_est);

%% ====================== 12. CS: SMOMP 支路 ======================
t = tic;
Z_smomp = SMOMP_FMCW_Radar4_mem( ...
    X_subsampled, H1, H2, smomp.epsilon, radar_parameters, ...
    smomp.stop_mode, smomp.tau, smomp.normalized, smomp.max_iterations, smomp.epsilon_diff, ...
    smomp.output_mode, smomp.block_size, smomp.use_single, smomp.alpha, smomp.beta_fuse);
t_smomp = toc(t);

Z_smomp = Get_frequency_swapping_2d(Z_smomp, radar_parameters);
I_smomp = Get_Non_Coherent_Data(Z_smomp);

[CFAR_smomp, rb_smomp, db_smomp] = ca_cfar_2d_n(I_smomp, training_cells, guard_cells, thr_cs_dB, radar_parameters, running_mode);

target_smomp     = Range_Doppler_info_Extraction_n2(CFAR_smomp, radar_parameters, del_R, del_v, thr_cs_dB);
angles_smomp_est = Get_Angle_estimation_v3(target_smomp, radar_parameters, Z_smomp, 'estimated_angles_smomp');
target_info_Extraction_n(target_smomp, angles_smomp_est);

%% ====================== 13. 打印“结果统计表”（便于对比/理解） ======================
% 这里用“CFAR检测点数量”等简单指标做 sanity check（后续 Pd/ROC 会更规范）
stats = struct();

stats.FFT   = summarize_branch(I_fft,   CFAR_fft,   0.0);
stats.OMP   = summarize_branch(I_omp,   CFAR_omp,   t_omp);
stats.SOMP  = summarize_branch(I_somp,  CFAR_somp,  t_somp);
stats.SMOMP = summarize_branch(I_smomp, CFAR_smomp, t_smomp);

method = fieldnames(stats);
% 兼容性更好：先用数组收集，再一次性生成 table（避免 table('Size',...) 版本差异）
times   = zeros(numel(method),1);
rd_max  = zeros(numel(method),1);
rd_med  = zeros(numel(method),1);
rd_p95  = zeros(numel(method),1);
cf_nnz  = zeros(numel(method),1);
cf_max  = zeros(numel(method),1);
cf_med  = zeros(numel(method),1);

for i = 1:numel(method)
    m = method{i};
    times(i)  = stats.(m).time_s;
    rd_max(i) = stats.(m).rd_max;
    rd_med(i) = stats.(m).rd_median;
    rd_p95(i) = stats.(m).rd_p95;

    cf_nnz(i) = stats.(m).cfar_nnz;
    cf_max(i) = stats.(m).cfar_max;
    cf_med(i) = stats.(m).cfar_median;
end

T = table(string(method), times, rd_max, rd_med, rd_p95, cf_nnz, cf_max, cf_med, ...
    'VariableNames', {'Method','Time_s','RD_max','RD_median','RD_p95','CFAR_detections','CFAR_max','CFAR_median'});

disp('==================== BRANCH STATS ====================');
disp(T);
disp('======================================================');

%% ====================== 14. 4 张图：每张图两幅子图 (a)(b) ======================
methods = {'FFT','OMP','SOMP','SMOMP'};
I_list  = {I_fft,   I_omp,   I_somp,   I_smomp};
C_list  = {CFAR_fft,CFAR_omp,CFAR_somp,CFAR_smomp};

for k = 1:4
    if k == 1
        thr_str = sprintf('thr=%g dB', thr_fft_dB);
    else
        thr_str = sprintf('thr=%g dB', thr_cs_dB);
    end

    figW = 1200;   % 宽度（像素）——你想"拉长”就增大这里
    figH = 400;    % 高度（像素）
    left = 200;    % 左下角位置（像素）
    bottom = 200;

figure('Name',sprintf('%s RD & CFAR',methods{k}), 'Color','w', ...
       'Units','pixels', 'Position',[left bottom figW figH]);

    % (a) Integrated RD
    ax1 = subplot(1,2,1);
    plot_2dft_ax(ax1, I_list{k}, v_grid, R_grid);
    title(ax1, sprintf('(a) %s：非相干积累后', methods{k}), 'FontSize', 12, 'Interpreter','none');

    % (b) CFAR output
    ax2 = subplot(1,2,2);
    plot_2dft_ax(ax2, C_list{k}, v_grid, R_grid);
    title(ax2, sprintf('(b) %s：CA-CFAR 输出（%s）', methods{k}, thr_str), 'FontSize', 12, 'Interpreter','none');

    % 总图标题（相当于图注主标题）
    sgtitle(sprintf('%s 距离–速度谱对比（(a) 积累后，(b) CFAR 输出）', methods{k}), ...
            'FontSize', 13, 'Interpreter','none');
end

%% ====================== 15. 可选：保留你原来的 3D/2D 对比函数 ======================
% 如果你想继续用你已有的子图函数，可以把它们改成支持 4 条支路；
% 目前先用上面的统一 2x4 图做对比最直观。

%% ====================== Local functions ======================
function s = summarize_branch(I, CFAR, time_s)
    Iabs = abs(I);
    Cabs = abs(CFAR);

    s.time_s     = time_s;
    s.rd_max     = max(Iabs(:));
    s.rd_median  = median(Iabs(:));
    s.rd_p95     = percentile_approx(Iabs(:), 95);

    s.cfar_nnz    = nnz(Cabs > 0);
    s.cfar_max    = max(Cabs(:));
    s.cfar_median = median(Cabs(:));
end

function plot_2dft_ax(ax, Data, v_grid, R_grid)
    % 兼容 v_grid/R_grid 为向量或 meshgrid 矩阵
    [v_vec, R_vec] = grid_to_vec(v_grid, R_grid);
    [V, R] = meshgrid(v_vec, R_vec);

    Z = abs(Data);

    % 尺寸兜底：若 Data 的维度与网格不一致，尝试转置对齐
    if size(Z,1) ~= numel(R_vec) || size(Z,2) ~= numel(v_vec)
        Z = Z.';
    end

    surf(ax, V, R, Z, 'EdgeColor', 'none');
    colormap(ax, jet);
    colorbar(ax);
    grid(ax, 'on');
    axis(ax, 'tight');

    xlabel(ax, '速度 v（m/s）', 'FontSize', 11);
    ylabel(ax, '距离 R（m）',   'FontSize', 11);
    zlabel(ax, '幅值',          'FontSize', 11);

    view(ax, 3);   % 默认 3D；需要俯视可改为 view(ax,2)
end

function [v_vec, R_vec] = grid_to_vec(v_grid, R_grid)
    if isvector(v_grid)
        v_vec = v_grid(:).';
    else
        v_vec = v_grid(1, :);
    end

    if isvector(R_grid)
        R_vec = R_grid(:);
    else
        R_vec = R_grid(:, 1);
    end
end


function p = percentile_approx(x, q)
    % percentile_approx: toolbox-free percentile
    x = sort(x(:));
    n = numel(x);
    if n == 0
        p = NaN; return;
    end
    q = max(0, min(100, q));
    idx = 1 + (n-1) * (q/100);
    lo = floor(idx);
    hi = ceil(idx);
    if lo == hi
        p = x(lo);
    else
        p = x(lo) + (idx-lo) * (x(hi)-x(lo));
    end
end
