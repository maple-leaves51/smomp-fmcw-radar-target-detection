function Z_out = SMOMP_FMCW_Radar4_mem(X_subsampled, H1, H2, epsilon, radar_parameters, stop_mode, tau, normalized, max_iterations, epsilon_diff, output_mode, block_size, use_single, alpha, beta_fuse)
%SMOMP_FMCW_Radar4_mem  Memory-optimized SMOMP (separable, joint across channels)
%
% 目标
%   保持你原始 SMOMP_FMCW_Radar4 的“检测行为”（支持集选择 + hybrid smoothing + Gram/Beta 增量）
%   同时去掉通道数(A*P)变大后导致的内存/时间“突然拐上去”的主要源头：每迭代分配巨型 Update_Block。
%
% 相比原始 SMOMP_FMCW_Radar4 的关键变化
%   1) 残差更新按通道 BLOCK 更新 -> 避免 Update_Block = (N1*L1)×(A*P) 的反复分配
%   2) 可选 single 精度降低内存压力
%   3) output_mode 可在复杂度实验中避免输出 N×L×A×P 大张量（主流程不要用 'none'）
%
% 输入（前10个参数保持与原 SMOMP_FMCW_Radar4 一致）
%   X_subsampled, H1, H2, epsilon, radar_parameters, stop_mode, tau, normalized, max_iterations, epsilon_diff
%
% 可选参数（位置参数，保持最小侵入）
%   output_mode : 'full'(默认) | 'cols' | 'none'
%   block_size  : 残差更新通道块大小（默认64）
%   use_single  : true/false（默认false）
%   alpha       : 邻域平滑强度（默认0.5，与原版一致）
%   beta_fuse   : 融合比例（默认0.5，与原版一致）
%
% 输出
%   output_mode='full' -> N×L×A×P（主流程可直接 Get_frequency_swapping_2d）
%   output_mode='cols' -> (N*L)×(A*P)
%   output_mode='none' -> []（仅复杂度/内存测试）

    if nargin < 11 || isempty(output_mode), output_mode = 'full'; end
    if nargin < 12 || isempty(block_size),  block_size  = 64;     end
    if nargin < 13 || isempty(use_single),  use_single  = false;  end
    if nargin < 14 || isempty(alpha),       alpha       = 0.5;    end
    if nargin < 15 || isempty(beta_fuse),   beta_fuse   = 0.5;    end

    % ===================== ADDED: timeout fuse =====================
    TIMEOUT_S = 60;
    try
        if isstruct(radar_parameters) && isfield(radar_parameters,'timeout_smomp_s') && ~isempty(radar_parameters.timeout_smomp_s)
            TIMEOUT_S = double(radar_parameters.timeout_smomp_s);
        end
    catch
        TIMEOUT_S = 60;
    end
    if ~isfinite(TIMEOUT_S) || TIMEOUT_S <= 0
        TIMEOUT_S = 60;
    end
    t_start = tic;  % function-level timer
    % ===============================================================

    % ================= 0) Stop-threshold preprocessing（保留兼容性） =================
    current_epsilon = epsilon;
    if exist('stop_mode','var') && stop_mode == 4
        if exist('normalized','var') && ~isempty(normalized)
            current_epsilon = normalized; %#ok<NASGU>
        end
    end

    % ================= 1) 维度与数据准备 =================
    N = radar_parameters.N;
    L = radar_parameters.L;
    A = radar_parameters.A;
    P = radar_parameters.P;
    num_channels = A * P;

    % measurement-domain dims
    N1 = size(H2, 1);
    L1 = size(H1, 1);

    % Y: (N1*L1) × (A*P)
    Y = zeros(N1*L1, num_channels, 'like', X_subsampled);
    for Sensor_idx = 1:P
        for ant = 1:A
            X_slice = X_subsampled(:, :, ant, Sensor_idx);
            col_idx = (Sensor_idx - 1) * A + ant;
            Y(:, col_idx) = X_slice(:);
        end
    end

    % optional single
    if use_single
        Y  = single(Y);
        H1 = single(H1);
        H2 = single(H2);
    end

    % ================= 2) 核心变量 =================
    residual = Y;
    Y_norm = norm(Y(:), 2) + eps;

    Selected_H1 = [];   % L1 × s
    Selected_H2 = [];   % N1 × s
    G = [];             % s × s
    Beta = [];          % s × num_channels
    support_set = [];   % linear indices in N×L
    x_estimated = [];   % s × num_channels

    % hybrid smoothing kernel（与你原版一致的“块先验”风格）
    kernel = [alpha/2, alpha,   alpha/2;
              alpha,   1.0,     alpha;
              alpha/2, alpha,   alpha/2];
    kernel = kernel / sum(kernel(:));

    % ================= 3) 主迭代 =================
    for iter = 1:max_iterations %#ok<NASGU>

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_out = [];  % tell caller to skip this frame
            return;
        end
        % ===============================================================

        % --- Step A: 计算 2D 相关性（与你原版一致） ---
        R4 = reshape(residual, N1, L1, A, P);
        total_correlation = zeros(N, L, 'like', real(Y));
        for Sensor_idx = 1:P
            for ant = 1:A
                R_ap = R4(:,:,ant,Sensor_idx);
                C_ap = (H2)' * R_ap * conj(H1);   % H2' * R * conj(H1)
                total_correlation = total_correlation + abs(C_ap);
            end
        end

        % --- hybrid smoothing（与你原版一致） ---
        smoothed_correlation = conv2(total_correlation, kernel, 'same');
        hybrid_correlation = beta_fuse * total_correlation + (1 - beta_fuse) * smoothed_correlation;

        % --- Step B: 选原子 + 去重 ---
        [~, jl] = max(hybrid_correlation(:));
        while ismember(jl, support_set)
            hybrid_correlation(jl) = -inf;
            [~, jl] = max(hybrid_correlation(:));
            if isinf(hybrid_correlation(jl))
                break;
            end
        end
        if isinf(hybrid_correlation(jl))
            break;
        end

        % tau 早停（与你原版一致：用原始相关性判断）
        max_val = total_correlation(jl);
        if exist('tau','var') && ~isempty(tau) && (max_val < tau)
            break;
        end

        [r_idx, d_idx] = ind2sub([N, L], jl);
        support_set = [support_set, jl]; %#ok<AGROW>

        % --- Step C: 获取 2D 原子分量 ---
        h_r = H2(:, r_idx); % N1×1
        h_d = H1(:, d_idx); % L1×1

        % --- Step D: 增量更新 Gram 矩阵 G ---
        if isempty(G)
            norm_val = (h_r' * h_r) * (h_d' * h_d);
            G = norm_val;
        else
            cross_corr_r = Selected_H2' * h_r;
            cross_corr_d = Selected_H1' * h_d;
            g_col = cross_corr_r .* cross_corr_d;
            norm_val = (h_r' * h_r) * (h_d' * h_d);
            G = [G, g_col; g_col', norm_val]; %#ok<AGROW>
        end
        Selected_H1 = [Selected_H1, h_d]; %#ok<AGROW>
        Selected_H2 = [Selected_H2, h_r]; %#ok<AGROW>

        % --- Step E: 增量更新 Beta（保留你修正后的 conj 逻辑） ---
        Y_reshaped_2D = reshape(Y, N1, L1 * num_channels);
        temp_proj_range = h_r' * Y_reshaped_2D;      % 1 × (L1*AP)
        temp_proj_matrix = reshape(temp_proj_range, L1, num_channels);
        b_new_row = (conj(h_d).') * temp_proj_matrix; % 1 × AP
        Beta = [Beta; b_new_row]; %#ok<AGROW>

        % --- Step F: 求解系数 ---
        x_estimated = G \ Beta;  % s × AP

        % --- Step G: 残差更新（BLOCKED，避免巨型 Update_Block） ---
        s = size(Selected_H2, 2);
        for c0 = 1:block_size:num_channels

            % ===================== ADDED: timeout check =====================
            if toc(t_start) > TIMEOUT_S
                Z_out = [];
                return;
            end
            % ===============================================================

            c1 = min(num_channels, c0 + block_size - 1);
            for ch = c0:c1
                coeffs = x_estimated(:, ch);          % s×1
                H2_scaled = Selected_H2 .* (coeffs.');% N1×s
                rec_image = H2_scaled * (Selected_H1.'); % N1×L1  (transpose, NOT hermitian)
                residual(:, ch) = Y(:, ch) - rec_image(:);
            end
        end

        % --- Step H: 其他 stop 规则（原版默认注释，这里同样保持禁用） ---
        % current_res_norm = norm(residual(:), 2);
        % res_ratio = current_res_norm / Y_norm;
        % if stop_mode == 4
        %     if res_ratio < current_epsilon, break; end
        % else
        %     if current_res_norm < current_epsilon, break; end
        % end
        % if exist('epsilon_diff','var') && ~isempty(epsilon_diff)
        %     ...
        % end
    end

    % ================= 4) 输出重构 =================
    Zcols = zeros(N * L, num_channels, 'like', Y);

    if ~isempty(support_set) && ~isempty(x_estimated)
        num_atoms = numel(support_set);
        Zcols(support_set, :) = x_estimated(1:num_atoms, :);
    end

    switch lower(output_mode)
        case 'none'
            Z_out = [];
        case 'cols'
            Z_out = Zcols;
        otherwise % 'full'
            Z_out = reshape(Zcols, N, L, A, P);
    end
end