clc; clear; close all;

% =================== User Config ===================
gridList = [64 64;
            128 128;
            192 192;
            256 256;
            320 320;
            384 384;
            448 448;
            512 512;
            576 576;
            640 640
                ];

A = 8; P = 4;                % AP = 32
max_iterations = 12;

% CS stop params
stop_mode    = 4;
epsilon_cs   = 1650;
tau          = 100;
normalized   = 0.05;
epsilon_diff = 0.1;

% OMP params
epsilon_omp  = 0.05;

% subsampling ratio used for CS methods
subsampling_ratio = 1;

% repetitions for stable statistics
nRepeat   = 2;      % 可后续改成 5 或 10
doWarmup  = true;   % warm-up once per grid to reduce JIT/cache noise

% RNG control
baseSeed = 0;

% =================== Measurement Mode ===================
useProfilerMem = canUseProfilerMemory();
useMemDelta    = canUseWindowsMemory();

fprintf('Memory benchmark mode: %s\n', ternary(useProfilerMem,'PROFILER(total allocated)','NO-PROFILER'));
fprintf('Memory delta mode     : %s\n', ternary(useMemDelta,'WINDOWS memory() delta','N/A'));

% =================== Results ===================
nG = size(gridList,1);

% raw (per repeat)
memFFT_raw   = nan(nG, nRepeat);
memSOMP_raw  = nan(nG, nRepeat);
memSMOMP_raw = nan(nG, nRepeat);
memOMP_raw   = nan(nG, nRepeat);

tFFT_raw   = nan(nG, nRepeat);
tSOMP_raw  = nan(nG, nRepeat);
tSMOMP_raw = nan(nG, nRepeat);
tOMP_raw   = nan(nG, nRepeat);

oomFFT   = false(nG,1);
oomSOMP  = false(nG,1);
oomSMOMP = false(nG,1);
oomOMP   = false(nG,1);

tic
% =================== Main Loop ===================
for i = 1:nG
    N = gridList(i,1);
    L = gridList(i,2);

    radar_parameters = struct();
    radar_parameters.N = N;
    radar_parameters.L = L;
    radar_parameters.A = A;
    radar_parameters.P = P;

    fprintf('\n=== Grid %dx%d (A*P=%d) ===\n', N, L, A*P);

    % ----- build synthetic input (fixed across methods & repeats) -----
    rng(baseSeed + i);
    X_full = complex(randn(N,L,A,P), randn(N,L,A,P));

    % CS uses (possibly) subsampled data
    N1 = max(1, round(subsampling_ratio * N));
    L1 = max(1, round(subsampling_ratio * L));

    idxN = round(linspace(1,N,N1));
    idxL = round(linspace(1,L,L1));
    X_sub = X_full(idxN, idxL, :, :);

    % ----- build CS dictionaries OUTSIDE timing -----
    F_n = (1/sqrt(N)) * dftmtx(N);
    F_l = (1/sqrt(L)) * dftmtx(L);

    [A_sub, B_sub] = buildSubsamplingMatrices(N, L, N1, L1);
    H1 = B_sub * (F_l)';          % L1 x L
    H2 = A_sub * conj(F_n);       % N1 x N

    % ----- warm-up (not recorded) -----
    if doWarmup
        try
            runFFT2D_unitary(X_full);
        catch
        end
        try
            SOMP_FMCW_Radar(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, 1, epsilon_diff);
        catch
        end
        try
            SMOMP_FMCW_Radar4_mem(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, 1, epsilon_diff, 'none', 64, true, 0.5, 0.5);
        catch
        end
        try
            OMP_FMCW_Radar(X_sub, H1, H2, epsilon_omp, 1, radar_parameters);
        catch
        end
    end

    % ----- Repeat measurements -----
    for r = 1:nRepeat
        drawnow;
        if useMemDelta, packIfPossible(); end

        % FFT baseline
        [memFFT_raw(i,r), tFFT_raw(i,r)] = runAndMeasure( ...
            @() runFFT2D_unitary(X_full), ...
            useProfilerMem, useMemDelta);

        % SOMP
        [memSOMP_raw(i,r), tSOMP_raw(i,r)] = runAndMeasure( ...
            @() SOMP_FMCW_Radar(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, max_iterations, epsilon_diff), ...
            useProfilerMem, useMemDelta);

        % SMOMP
        [memSMOMP_raw(i,r), tSMOMP_raw(i,r)] = runAndMeasure( ...
            @() SMOMP_FMCW_Radar4_mem(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, max_iterations, epsilon_diff, 'none', 64, true, 0.5, 0.5), ...
            useProfilerMem, useMemDelta);

        % OMP
        [memOMP_raw(i,r), tOMP_raw(i,r)] = runAndMeasure( ...
            @() OMP_FMCW_Radar(X_sub, H1, H2, epsilon_omp, max_iterations, radar_parameters), ...
            useProfilerMem, useMemDelta);

        fprintf(['  rep %d/%d | FFT mem=%.3fMB t=%.6fs | SOMP mem=%.3fMB t=%.6fs | ' ...
                 'SMOMP mem=%.3fMB t=%.6fs | OMP mem=%.3fMB t=%.6fs\n'], ...
            r, nRepeat, ...
            memFFT_raw(i,r), tFFT_raw(i,r), ...
            memSOMP_raw(i,r), tSOMP_raw(i,r), ...
            memSMOMP_raw(i,r), tSMOMP_raw(i,r), ...
            memOMP_raw(i,r), tOMP_raw(i,r));
    end

    % OOM flag if all repeats NaN
    oomFFT(i)   = all(isnan(memFFT_raw(i,:)))   && all(isnan(tFFT_raw(i,:)));
    oomSOMP(i)  = all(isnan(memSOMP_raw(i,:)))  && all(isnan(tSOMP_raw(i,:)));
    oomSMOMP(i) = all(isnan(memSMOMP_raw(i,:))) && all(isnan(tSMOMP_raw(i,:)));
    oomOMP(i)   = all(isnan(memOMP_raw(i,:)))   && all(isnan(tOMP_raw(i,:)));
end
toc

% =================== Aggregate statistics ===================
memFFT   = mean(memFFT_raw,   2, 'omitnan');
memSOMP  = mean(memSOMP_raw,  2, 'omitnan');
memSMOMP = mean(memSMOMP_raw, 2, 'omitnan');
memOMP   = mean(memOMP_raw,   2, 'omitnan');

tFFT   = mean(tFFT_raw,   2, 'omitnan');
tSOMP  = mean(tSOMP_raw,  2, 'omitnan');
tSMOMP = mean(tSMOMP_raw, 2, 'omitnan');
tOMP   = mean(tOMP_raw,   2, 'omitnan');

% ===== memory scaling for plotting =====
memScale = 1024;   % MB -> GB
memFFT_plot   = memFFT   / memScale;
memOMP_plot   = memOMP   / memScale;
memSOMP_plot  = memSOMP  / memScale;
memSMOMP_plot = memSMOMP / memScale;

% =================== Plot: Memory & Runtime ===================

% -------- unified style --------
fontName   = 'Times New Roman';   % 全局字体：用于坐标轴、图例等文本，统一论文绘图风格
labelSize  = 22;                  % 坐标轴标签字号（xlabel / ylabel）
tickSize   = 20;                  % 坐标轴刻度字号
legendSize = 16;                  % 图例字号

lw         = 2.1;                 % 曲线线宽（line width）
ms         = 5;                   % 数据点标记大小（marker size）
axLW       = 2;                 % 坐标轴边框线宽（axes line width）
gridAlpha  = 0.25;                % 网格线透明度（数值越小越淡）

% -------- custom x positions: equally spaced manual positions --------
xTickLabel = gridList(:,1).';     % 显示标签：64,128,...,640
xPlot      = 1:numel(xTickLabel); % 手动等间隔横坐标
xLeft      = xPlot(1)  - 0.35;
xRight     = xPlot(end) + 0.35;
showIdx = [2 4 6 8  10];%控制显示数量
% =================== Figure 1: Memory vs Grid ===================
figMem = figure('Color','w','Position',[120 120 560 560]);
ax1 = axes(figMem);
hold(ax1,'on');
set(ax1,'FontName',fontName,'FontSize',tickSize,'LineWidth',axLW);
ax1.Layer = 'top';

% FFT: -o | OMP: -d | SOMP: -s | SMOMP: -^
p0 = plot(ax1, xPlot, memFFT_plot,   '-o', 'LineWidth',lw, 'MarkerSize',ms);
p1 = plot(ax1, xPlot, memOMP_plot,   '-d', 'LineWidth',lw, 'MarkerSize',ms);
p2 = plot(ax1, xPlot, memSOMP_plot,  '-s', 'LineWidth',lw, 'MarkerSize',ms);
p3 = plot(ax1, xPlot, memSMOMP_plot, '-^', 'LineWidth',lw, 'MarkerSize',ms);

xlabel(ax1, 'Grid Size ($N = L$)', ...
    'FontName',fontName, 'FontSize',labelSize, 'Interpreter','latex');
ylabel(ax1, 'Allocated Memory (GB)', ...
    'FontName',fontName, 'FontSize',labelSize, 'Interpreter','tex');

lgd1 = legend(ax1, [p0 p1 p2 p3], {'FFT','OMP','SOMP','SMOMP'}, ...
    'Location','northwest');
set(lgd1, 'FontName',fontName, 'FontSize',legendSize, 'Box','off');

grid(ax1,'off');
ax1.GridLineStyle = '--';
ax1.GridAlpha = gridAlpha;
box(ax1,'on');

set(ax1, 'XScale', 'linear');
xlim(ax1, [xLeft, xRight]);
xticks(ax1, xPlot(showIdx));
xticklabels(ax1, string(xTickLabel(showIdx)));

yMax1 = max([memFFT_plot; memOMP_plot; memSOMP_plot; memSMOMP_plot], [], 'omitnan');
ylim(ax1, [0, 42]);

set(figMem, 'Renderer', 'painters');

drawnow;
markOOM_onAxes(ax1, xPlot, oomFFT,   'FFT');
markOOM_onAxes(ax1, xPlot, oomOMP,   'OMP');
markOOM_onAxes(ax1, xPlot, oomSOMP,  'SOMP');
markOOM_onAxes(ax1, xPlot, oomSMOMP, 'SMOMP');



% =================== Figure 2: Runtime vs Grid ===================
figTime = figure('Color','w','Position',[760 120 560 560]);
ax2 = axes(figTime);
hold(ax2,'on');
set(ax2,'FontName',fontName,'FontSize',tickSize,'LineWidth',axLW);
ax2.Layer = 'top';

q0 = plot(ax2, xPlot, tFFT,   '-o', 'LineWidth',lw, 'MarkerSize',ms);
q1 = plot(ax2, xPlot, tOMP,   '-d', 'LineWidth',lw, 'MarkerSize',ms);
q2 = plot(ax2, xPlot, tSOMP,  '-s', 'LineWidth',lw, 'MarkerSize',ms);
q3 = plot(ax2, xPlot, tSMOMP, '-^', 'LineWidth',lw, 'MarkerSize',ms);

xlabel(ax2, 'Grid Size ($N = L$)', ...
    'FontName',fontName, 'FontSize',labelSize, 'Interpreter','latex');
ylabel(ax2, 'Runtime (s)', ...
    'FontName',fontName, 'FontSize',labelSize, 'Interpreter','tex');

lgd2 = legend(ax2, [q0 q1 q2 q3], {'FFT','OMP','SOMP','SMOMP'}, ...
    'Location','northwest');
set(lgd2, 'FontName',fontName, 'FontSize',legendSize, 'Box','off');

grid(ax2,'off');
ax2.GridLineStyle = '--';
ax2.GridAlpha = gridAlpha;
box(ax2,'on');

set(ax2, 'XScale', 'linear');
xlim(ax2, [xLeft, xRight]);
xticks(ax2, xPlot(showIdx));
xticklabels(ax2, string(xTickLabel(showIdx)));

yMax2 = max([tFFT; tOMP; tSOMP; tSMOMP], [], 'omitnan');
ylim(ax2, [0, 32]);

set(figTime, 'Renderer', 'painters');

% =================== tighten for PDF export ===================
tightFigureForPDF(figMem);
tightFigureForPDF(figTime);
drawnow;

% =================== export PDF ===================
mem_pdf_name  = 'benchmark_grid_memory_scaling.pdf';
time_pdf_name = 'benchmark_grid_runtime_scaling.pdf';

exportgraphics(figMem, mem_pdf_name, ...
    'ContentType','vector', ...
    'BackgroundColor','none');

exportgraphics(figTime, time_pdf_name, ...
    'ContentType','vector', ...
    'BackgroundColor','none');

fprintf('Exported PDF: %s\n', mem_pdf_name);
fprintf('Exported PDF: %s\n', time_pdf_name);

% ====================== helpers ======================
function Z = runFFT2D_unitary(X_full)
    % X_full: N x L x A x P
    N = size(X_full,1);
    L = size(X_full,2);
    Z = fft(X_full, [], 1);
    Z = fft(Z,      [], 2);
    Z = Z / sqrt(N*L);
end

function [A_sub, B_sub] = buildSubsamplingMatrices(N, L, N1, L1)
    if N1 == N
        A_sub = eye(N);
    else
        idxN = round(linspace(1,N,N1));
        A_sub = eye(N);
        A_sub = A_sub(idxN,:);
    end

    if L1 == L
        B_sub = eye(L);
    else
        idxL = round(linspace(1,L,L1));
        B_sub = eye(L);
        B_sub = B_sub(idxL,:);
    end
end

function [memMB, timeS] = runAndMeasure(fh, useProfilerMem, useMemDelta)
    memMB = NaN;
    timeS = NaN;

    try
        if useProfilerMem
            profile clear;
            profile('on','-memory');
            t0 = tic;
            fh();
            timeS = toc(t0);
            p = profile('info');
            profile off;
            memMB = extractProfilerMemMB(p);

        elseif useMemDelta
            m0 = getMemUsedMB();
            t0 = tic;
            fh();
            timeS = toc(t0);
            m1 = getMemUsedMB();
            memMB = max(0, m1 - m0);

        else
            t0 = tic;
            fh();
            timeS = toc(t0);
            memMB = NaN;
        end

    catch ME
        fprintf('  [WARN] %s\n', ME.message);
        memMB = NaN;
        timeS = NaN;
        try profile off; catch, end
    end
end

function ok = canUseProfilerMemory()
    ok = false;
    try
        profile('on','-memory');
        profile off;
        ok = true;
    catch
        ok = false;
    end
end

function ok = canUseWindowsMemory()
    ok = false;
    try
        s = memory; %#ok<NASGU>
        ok = true;
    catch
        ok = false;
    end
end

function memMB = extractProfilerMemMB(p)
    memMB = NaN;
    try
        ft = p.FunctionTable;
        if isfield(ft,'TotalMemAllocated')
            memBytes = sum([ft.TotalMemAllocated]);
            memMB = memBytes / (1024^2);
        elseif isfield(ft,'TotalMem')
            memBytes = sum([ft.TotalMem]);
            memMB = memBytes / (1024^2);
        else
            memMB = NaN;
        end
    catch
        memMB = NaN;
    end
end

function mb = getMemUsedMB()
    s = memory;
    mb = s.MemUsedMATLAB / (1024^2);
end

function s = ternary(cond, a, b)
    if cond
        s = a;
    else
        s = b;
    end
end

function packIfPossible()
    try
        pack;
    catch
    end
end

function markOOM_onAxes(ax, x, oomFlag, nameStr)
    idx = find(oomFlag);
    for k = 1:numel(idx)
        text(ax, x(idx(k)), 0, sprintf('%s OOM', nameStr), ...
            'VerticalAlignment','bottom', ...
            'HorizontalAlignment','center', ...
            'FontSize',9, ...
            'FontName','Times New Roman');
    end
end

function tightFigureForPDF(fig)
    axs = findall(fig, 'Type', 'axes');
    for k = 1:numel(axs)
        ax = axs(k);
        try
            ax.Units = 'normalized';
            ti = ax.TightInset;
            ax.LooseInset = ti + [0.00 0.00 0.01 0.01];
        catch
        end
    end
end