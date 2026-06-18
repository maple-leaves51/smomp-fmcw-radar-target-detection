clc; clear; close all;
% NOTE (memory-optimized run): do not store algorithm outputs; call SMOMP_FMCW_Radar_Block2 which returns []

% =================== User Config (Channel Scaling) ===================
% 固定网格大小，专注测试天线规模扩展性
N = 128;
L = 128;
% 测试的虚拟天线通道数 (AP)，模拟从微型雷达到大规模级联雷达
channelList = [1;4; 8; 16; 
    32; 64; 128; 256
    512;1024
    ]; 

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
subsampling_ratio = 0.5;  % 使用50%采样体现压缩感知特性

% repetitions for stable statistics
nRepeat   = 3;     % 取中位数，消除系统调度带来的时间抖动
doWarmup  = true;  % 预热，消除 JIT 编译延迟

% RNG control
baseSeed = 42;

% =================== Measurement Mode ===================
useProfilerMem = canUseProfilerMemory();
useMemDelta    = canUseWindowsMemory();  
fprintf('Memory benchmark mode: %s\n', ternary(useProfilerMem,'PROFILER(total allocated)','NO-PROFILER'));
fprintf('Memory delta mode     : %s\n', ternary(useMemDelta,'WINDOWS memory() delta','N/A'));

% =================== Results Matrices ===================
nC = size(channelList,1);

% raw (per repeat)
memFFT_raw   = nan(nC, nRepeat); memSOMP_raw  = nan(nC, nRepeat);
memSMOMP_raw = nan(nC, nRepeat); memOMP_raw   = nan(nC, nRepeat);

tFFT_raw     = nan(nC, nRepeat); tSOMP_raw    = nan(nC, nRepeat);
tSMOMP_raw   = nan(nC, nRepeat); tOMP_raw     = nan(nC, nRepeat);

oomFFT   = false(nC,1); oomSOMP  = false(nC,1);
oomSMOMP = false(nC,1); oomOMP   = false(nC,1);
tic
% =================== Main Loop ===================
for i = 1:nC
    A = channelList(i);
    P = 1;  % 保持 P=1，让 A 代表全部虚拟通道数
    
    radar_parameters = struct();
    radar_parameters.N = N;
    radar_parameters.L = L;
    radar_parameters.A = A;
    radar_parameters.P = P;
    
    fprintf('\n=== Grid %dx%d | Channels (A*P) = %d ===\n', N, L, A*P);
    
    % ----- 1. 生成仿真输入 (X_full 维度: N x L x A x P) -----
    rng(baseSeed + i);
    X_full = complex(randn(N,L,A,P), randn(N,L,A,P));
    
    % ----- 2. 构建降采样索引与数据 -----
    N1 = max(1, round(subsampling_ratio * N));
    L1 = max(1, round(subsampling_ratio * L));
    
    idxN = round(linspace(1, N, N1));
    idxL = round(linspace(1, L, L1));
    X_sub = X_full(idxN, idxL, :, :);
    
    % ----- 3. 构建严格维度的字典矩阵 -----
    F_n = (1/sqrt(N)) * dftmtx(N);
    F_l = (1/sqrt(L)) * dftmtx(L);
    
    % A_sub: 严格生成 N1 x N
    A_sub = eye(N); 
    A_sub = A_sub(idxN, :);
    
    % B_sub: 严格生成 L1 x L
    B_sub = eye(L); 
    B_sub = B_sub(idxL, :);
    
    % 核心修复: 矩阵乘法维度严密匹配
    % H1 需要是 L1 x L
    H1 = B_sub * (F_l)';          
    % H2 需要是 N1 x N
    H2 = A_sub * conj(F_n);      
    
    % ----- 4. 预热 (Warm-up) 避免第一次运行时间偏高 -----
    if doWarmup
        try runFFT2D_unitary(X_full); catch; end
        try SOMP_FMCW_Radar(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, 1, epsilon_diff); catch; end
        try SMOMP_FMCW_Radar4_mem(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, 1, epsilon_diff,'none', 64, true, 0.5, 0.5); catch; end
        try OMP_FMCW_Radar(X_sub, H1, H2, epsilon_omp, 1, radar_parameters); catch; end
    end
    
    % ----- 5. 重复测量性能 -----
    for r = 1:nRepeat
        drawnow; 
        if useMemDelta, packIfPossible(); end
        
        % FFT baseline
        [memFFT_raw(i,r), tFFT_raw(i,r)] = runAndMeasure( ...
            @() runFFT2D_unitary(X_full), useProfilerMem, useMemDelta);
            
        % SOMP
        [memSOMP_raw(i,r), tSOMP_raw(i,r)] = runAndMeasure( ...
            @() SOMP_FMCW_Radar(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, max_iterations, epsilon_diff), ...
            useProfilerMem, useMemDelta);
            
        % SMOMP (Block 版)
        [memSMOMP_raw(i,r), tSMOMP_raw(i,r)] = runAndMeasure( ...
            @() SMOMP_FMCW_Radar4_mem(X_sub, H1, H2, epsilon_cs, radar_parameters, stop_mode, tau, normalized, 12, epsilon_diff,'none', 64, true, 0.5, 0.5), ...
            useProfilerMem, useMemDelta);
            
        % OMP
        [memOMP_raw(i,r), tOMP_raw(i,r)] = runAndMeasure( ...
            @() OMP_FMCW_Radar(X_sub, H1, H2, epsilon_omp, max_iterations, radar_parameters), ...
            useProfilerMem, useMemDelta);
            
        fprintf(['  rep %d/%d | FFT mem=%.1fMB t=%.3fs | SOMP mem=%.1fMB t=%.3fs | ' ...
                 'SMOMP mem=%.1fMB t=%.3fs | OMP mem=%.1fMB t=%.3fs\n'], ...
            r, nRepeat, ...
            memFFT_raw(i,r), tFFT_raw(i,r), ...
            memSOMP_raw(i,r), tSOMP_raw(i,r), ...
            memSMOMP_raw(i,r), tSMOMP_raw(i,r), ...
            memOMP_raw(i,r), tOMP_raw(i,r));
    end
    
    % OOM 检测
    oomFFT(i)   = all(isnan(memFFT_raw(i,:)))   && all(isnan(tFFT_raw(i,:)));
    oomSOMP(i)  = all(isnan(memSOMP_raw(i,:)))  && all(isnan(tSOMP_raw(i,:)));
    oomSMOMP(i) = all(isnan(memSMOMP_raw(i,:))) && all(isnan(tSMOMP_raw(i,:)));
    oomOMP(i)   = all(isnan(memOMP_raw(i,:)))   && all(isnan(tOMP_raw(i,:)));
end
toc
% =================== Robust aggregate statistics ===================
memFFT   = median(memFFT_raw,   2, 'omitnan');
memSOMP  = median(memSOMP_raw,  2, 'omitnan');
memSMOMP = median(memSMOMP_raw, 2, 'omitnan');
memOMP   = median(memOMP_raw,   2, 'omitnan');

% ===== convert memory from MB to GB for plotting =====
memScale = 1024;
memFFT_plot   = memFFT   / memScale;
memOMP_plot   = memOMP   / memScale;
memSOMP_plot  = memSOMP  / memScale;
memSMOMP_plot = memSMOMP / memScale;


tFFT   = median(tFFT_raw,   2, 'omitnan');
tSOMP  = median(tSOMP_raw,  2, 'omitnan');
tSMOMP = median(tSMOMP_raw, 2, 'omitnan');
tOMP   = median(tOMP_raw,   2, 'omitnan');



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

% -------- custom x positions (recommended) --------
xTickLabel = channelList(:).';   % labels shown on axis
xPlot      = [1.0, 2.4, 3.8, 5.5, 7.7, 10.5, 14.0, 18.5, 24.0, 30.5];

% safety check
if numel(xPlot) ~= numel(channelList)
    error('Length of xPlot must match channelList.');
end

xLeft  = xPlot(1)  - 0.8;
xRight = xPlot(end) + 0.8;

% -------- Figure 1: Memory vs Channels --------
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

xlabel(ax1, 'Number of Virtual Channels ($A \times P$)', ...
    'FontName',fontName, 'FontSize',labelSize, 'Interpreter','latex');

% 你这里实际已经除以1024了，更接近 GB；建议改成更准确的写法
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
showIdx = [1 3 5 7 8 9 10];%控制显示数量

xticks(ax1, xPlot(showIdx));
xticklabels(ax1, string(xTickLabel(showIdx)));

yMax1 = max([memFFT_plot; memOMP_plot; memSOMP_plot; memSMOMP_plot], [], 'omitnan');
ylim(ax1, [0, 1.08*yMax1]);

set(figMem, 'Renderer', 'painters');

drawnow;
markOOM_onAxes(ax1, xPlot, oomFFT,   'FFT');
markOOM_onAxes(ax1, xPlot, oomOMP,   'OMP');
markOOM_onAxes(ax1, xPlot, oomSOMP,  'SOMP');
markOOM_onAxes(ax1, xPlot, oomSMOMP, 'SMOMP');

% -------- Figure 2: Runtime vs Channels --------
figTime = figure('Color','w','Position',[760 120 560 560]);
ax2 = axes(figTime);
hold(ax2,'on');
set(ax2,'FontName',fontName,'FontSize',tickSize,'LineWidth',axLW);
ax2.Layer = 'top';

q0 = plot(ax2, xPlot, tFFT,   '-o', 'LineWidth',lw, 'MarkerSize',ms);
q1 = plot(ax2, xPlot, tOMP,   '-d', 'LineWidth',lw, 'MarkerSize',ms);
q2 = plot(ax2, xPlot, tSOMP,  '-s', 'LineWidth',lw, 'MarkerSize',ms);
q3 = plot(ax2, xPlot, tSMOMP, '-^', 'LineWidth',lw, 'MarkerSize',ms);

xlabel(ax2, 'Number of Virtual Channels ($A \times P$)', ...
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
ylim(ax2, [0, 1.08*yMax2]);

set(figTime, 'Renderer', 'painters');

% =================== tighten for PDF export ===================
tightFigureForPDF(figMem);
tightFigureForPDF(figTime);
drawnow;

% =================== export PDF ===================
mem_pdf_name  = 'benchmark_channels_memory_scaling.pdf';
time_pdf_name = 'benchmark_channels_runtime_scaling.pdf';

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
    N = size(X_full,1); L = size(X_full,2);
    Z = fft(X_full, [], 1);
    Z = fft(Z,      [], 2);
    Z = Z / sqrt(N*L);
end

function [memMB, timeS] = runAndMeasure(fh, useProfilerMem, useMemDelta)
    memMB = NaN; timeS = NaN;
    try
        if useProfilerMem
            profile clear; profile('on','-memory');
            t0 = tic; fh(); timeS = toc(t0);
            p = profile('info'); profile off;
            memMB = extractProfilerMemMB(p);
        elseif useMemDelta
            m0 = getMemUsedMB();
            t0 = tic; fh(); timeS = toc(t0);
            m1 = getMemUsedMB();
            memMB = max(0, m1 - m0);
        else
            t0 = tic; fh(); timeS = toc(t0);
        end
    catch ME
        fprintf('  [WARN] %s\n', ME.message);
        try profile off; catch, end
    end
end

function ok = canUseProfilerMemory()
    try profile('on','-memory'); profile off; ok = true; catch, ok = false; end
end

function ok = canUseWindowsMemory()
    try s = memory; ok = true; catch, ok = false; end
end

function memMB = extractProfilerMemMB(p)
    try
        ft = p.FunctionTable;
        if isfield(ft,'TotalMemAllocated')
            memMB = sum([ft.TotalMemAllocated]) / (1024^2);
        elseif isfield(ft,'TotalMem')
            memMB = sum([ft.TotalMem]) / (1024^2);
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

function ylab = memYLabel(useProfilerMem, useMemDelta)
    if useProfilerMem
        ylab = 'Memory (MB, total allocated by profiler)';
    elseif useMemDelta
        ylab = 'Memory Delta (MB, memory() used diff)';
    else
        ylab = 'Memory (N/A)';
    end
end

function ylab = memYLabelCN(useProfilerMem, useMemDelta)
    if useProfilerMem
        ylab = '内存开销 \fontname{Times New Roman}(MB, Profiler total allocated)';
    elseif useMemDelta
        ylab = '内存增量 \fontname{Times New Roman}(MB, memory() delta)';
    else
        ylab = '内存开销';
    end
end

function s = ternary(cond, a, b)
    if cond, s = a; else, s = b; end
end

function packIfPossible()
    try pack; catch, end
end

function set_panel_label_bottom_anno(ax, txt)
    fig = ancestor(ax, 'figure');
    oldUnits = ax.Units; ax.Units = 'normalized';
    pos = ax.Position; ax.Units = oldUnits;
    x = pos(1); w = pos(3);
    y = max(pos(2) - 0.12, 0.01);
    h = 0.05;
    annotation(fig, 'textbox', [x, y, w, h], 'String', txt, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'LineStyle', 'none', 'FitBoxToText', 'off', 'FontSize', 11);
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
    % 尽量消除导出时四周白边
    axs = findall(fig, 'Type', 'axes');
    for k = 1:numel(axs)
        ax = axs(k);
        try
            ax.Units = 'normalized';
            ti = ax.TightInset;
            ax.LooseInset = ti+[0,0,0,0.01];
        catch
        end
    end
end