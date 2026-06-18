function plot_2dft_3D_subplot( ...
    integratedData_fft, CFAR_output_fft, ...
    integratedData_somp, CFAR_output_somp, ...
    v_grid, R_grid)

    % =========================================================
    % 功能：将原来的4张3D散图合并到同一个窗口(2×2)
    % 要求：不擅自统一/修改坐标轴、视角、色图、caxis、ZLim等参数
    % 标注：(a)(b)(c)(d) 放在每个子图下方（不覆盖原有xlabel）
    % =========================================================

    % ---------- 构造网格（兼容向量 or meshgrid矩阵） ----------
    if isvector(R_grid) && isvector(v_grid)
        [V, R] = meshgrid(v_grid, R_grid);     % size: [Nr x Nv]
    else
        R = R_grid;
        V = v_grid;
    end

    % ---------- 检查网格尺寸一致性 ----------
    if ~isequal(size(R), size(V))
        error('plot_2dft_3D_subplot: R_grid and v_grid must have the same size (if they are matrices).');
    end

    % ---------- 检查数据尺寸与网格匹配（允许转置） ----------
    [Nr, Nv] = size(R);

    D1 = match_size(integratedData_fft,  Nr, Nv, 'integratedData_fft');
    D2 = match_size(CFAR_output_fft,     Nr, Nv, 'CFAR_output_fft');
    D3 = match_size(integratedData_somp, Nr, Nv, 'integratedData_somp');
    D4 = match_size(CFAR_output_somp,    Nr, Nv, 'CFAR_output_somp');

    % ---------- 一个窗口 + 2×2 子图 ----------
    figure('Name','3D Subplots (a)-(d)');

    ax1 = subplot(2,2,1);
    plot_one(ax1, V, R, D1);

    ax2 = subplot(2,2,2);
    plot_one(ax2, V, R, D2);

    ax3 = subplot(2,2,3);
    plot_one(ax3, V, R, D3);

    ax4 = subplot(2,2,4);
    plot_one(ax4, V, R, D4);

    % ---------- (a)(b)(c)(d) 放在每个子图下面 ----------
    set_panel_label_bottom(ax1, '(a) 传统 FFT：非相干积累后的距离–速度谱');
    set_panel_label_bottom(ax2, '(b) 传统 FFT：CA-CFAR 检测结果');
    set_panel_label_bottom(ax3, '(c) SOMP 稀疏重构：非相干积累后的距离–速度谱');
    set_panel_label_bottom(ax4, '(d) SOMP 稀疏重构：CA-CFAR 检测结果');

end


% =========================================================
% 子函数：画单张3D图（仅补充坐标轴名称，不改任何尺度/参数）
% =========================================================
function plot_one(ax, V, R, D)
    axes(ax);

    h = surf(V, R, D);
    set(h, 'EdgeColor', 'none');

    % -------- 只加“轴名称”，不碰任何轴参数 --------
    xlabel(ax, 'Velocity (m/s)');
    ylabel(ax, 'Range (m)');
    zlabel(ax, 'Magnitude');

    hold(ax, 'off');
end


% =========================================================
% 子函数：匹配尺寸（允许转置；不reshape）
% =========================================================
function D = match_size(D, Nr, Nv, name)
    s = size(D);
    if isequal(s, [Nr, Nv])
        return;
    elseif isequal(s, [Nv, Nr])
        D = D.';    % 仅做转置匹配
    else
        error('%s size is [%d %d], but grid is [%d %d] (or transpose [%d %d]).', ...
              name, s(1), s(2), Nr, Nv, Nv, Nr);
    end
end


% =========================================================
% 子函数：在子图下方加 (a)(b)(c)(d)
% =========================================================
function set_panel_label_bottom(ax, txt)

    hold(ax, 'on');

    oldUnits = ax.Units;
    ax.Units = 'normalized';

    t = text(ax, 0.5, -0.18, txt, ...
        'Units','normalized', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontWeight','bold');

    ax.Clipping = 'off';
    set(t, 'Clipping', 'off');

    ax.Units = oldUnits;
    hold(ax, 'off');
end
