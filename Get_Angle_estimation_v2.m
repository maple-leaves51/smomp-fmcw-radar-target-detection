function estimated_angles = Get_Angle_estimation_v2(target, radar_parameters, Z_reconstructed, dataType)

    A = radar_parameters.A;
    P = radar_parameters.P;
    lambda = radar_parameters.lambda;
    d = radar_parameters.d;

    estimated_angles = zeros(target.numDetectedTargets,1);

    if target.numDetectedTargets == 0
        return;
    end

    w_axis = -A/2 : (A/2 - 1);
    del_w  = (2*pi)/A;

algo = parse_algo_from_datatype(dataType);   % 返回 char

figTag = ['Beamspace_' algo];                % char 拼接

hFig = findobj(0, 'Type','figure', 'Tag', figTag);
if isempty(hFig)
    hFig = figure('Color','w', ...
                  'Name', sprintf('%s Beamspace Spectrum', algo), ...
                  'Tag',  figTag);
else
    figure(hFig); clf(hFig);
end
% --- Figure 外观（不改逻辑）---
set(hFig,'Color','w');
set(hFig,'Units','pixels','Position',[120 120 800 520]);   % 横向拉长
set(hFig,'Renderer','painters');                            % 期刊导出友好

ax = gca; cla(ax);
hold(ax,'on'); box(ax,'on');

% 坐标轴字体/线宽（期刊常用）
set(ax,'FontName','Times New Roman','FontSize',12,...
       'LineWidth',1.0,'TickDir','out','TickLength',[0.012 0.012]);

grid(ax,'on'); %grid(ax,'minor');

% 颜色：区分不同 Target
co = lines(max(target.numDetectedTargets,1));

for t = 1:target.numDetectedTargets
    r = target.binIdx(t,1);
    dBin = target.binIdx(t,2);

    slice = squeeze(Z_reconstructed(r, dBin, :, :));
    X = fftshift(fft(slice, A, 1), 1) / sqrt(A);
    beam_power = sum(abs(X).^2, 2);

    [~, max_index] = max(beam_power);
    peak_index = w_axis(max_index);
    omega = peak_index * del_w;

    arg = (omega * lambda) / (2*pi*d);
    arg = max(min(arg, 1), -1);

    theta = asin(arg);
    theta_deg = theta * 180/pi;
    estimated_angles(t) = theta_deg;

    % 仅美化线型/粗细/颜色（数据不变）
    plot(ax, w_axis, beam_power, '-o', ...
        'LineWidth', 1.6, 'MarkerSize', 4.5, ...
        'Color', co(t,:), ...
        'DisplayName', sprintf('Target %d (%.1f^\\circ)', t, theta_deg));

    disp(['Target ', num2str(t), ': AoA = ', num2str(theta_deg), ' deg, peak k=', num2str(peak_index)]);
end

xlabel(ax, 'DFT bin k', 'FontName','Times New Roman','FontSize',13);
ylabel(ax, 'Beam power (sum over sensors)', 'FontName','Times New Roman','FontSize',13);
xlim(ax, [-4 6]);   % 例：把横坐标限制在 k∈[-4,3]
% 标题写清楚算法名（不改接口）
title(ax, sprintf('%s：Beamspace spectrum (%s)', algo, dataType), ...
      'FontName','Times New Roman','FontSize',14,'FontWeight','bold', ...
      'Interpreter','none');

legend(ax,'Location','northeast','FontSize',10);
set(legend(ax),'Box','off');

hold(ax,'off');

end

function algo = parse_algo_from_datatype(dataType)
    s = lower(char(dataType));  % 强制 char

    if contains(s, 'fft')
        algo = 'FFT';
    elseif contains(s, 'smomp')
        algo = 'SMOMP';
    elseif contains(s, 'somp')
        algo = 'SOMP';
    elseif contains(s, 'omp')
        algo = 'OMP';
    else
        algo = 'UNKNOWN';
    end
end
