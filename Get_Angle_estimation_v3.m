function estimated_angles = Get_Angle_estimation_v3(target, radar_parameters, Z_reconstructed, dataType)
% Get_Angle_estimation_v3
% Beamspace spectrum with zero-padding spatial FFT, plotted on angle axis (deg).
%
% Keep interface: (target, radar_parameters, Z_reconstructed, dataType)
% - Uses target.binIdx: [range_bin, doppler_bin]
% - Windowing across antennas + zero-padding FFT + fuse across sensors
% - Mainlobe mask by peak-drop(dB), plot only mainlobe segment
% - Peak marker shown
% - Legend proxy line+circle shown (one per target, shows exact theta_peak)
% - Colors:
%    * Peaks close to theta_ref (<= tol_deg): fixed refColor (consistent across methods)
%    * Others: unique colors from lines() (no gray, no [spur] tag)
% - Legend includes an entry describing the vertical dashed reference lines

    A      = radar_parameters.A;
    P      = radar_parameters.P;
    lambda = radar_parameters.lambda;
    d      = radar_parameters.d;

    estimated_angles = zeros(target.numDetectedTargets, 1);
    if target.numDetectedTargets == 0
        return;
    end

    % ===================== v3 control: zero-padding length =====================
    Nfft = 128;                 % 64/128/256: larger -> smoother (not higher physical resolution)
    if Nfft < A, Nfft = A; end
    if mod(Nfft,2) ~= 0, Nfft = Nfft + 1; end

    % Spatial frequency bins (centered)
    k_axis = -Nfft/2 : (Nfft/2 - 1);
    del_w  = (2*pi)/Nfft;
    omega_axis = k_axis * del_w;

    % Convert omega axis -> angle axis (deg)
    arg_axis = (omega_axis * lambda) / (2*pi*d);
    arg_axis = max(min(arg_axis, 1), -1);
    theta_axis = asind(arg_axis);

    % ===================== reference AoA + fixed colors =====================
    theta_ref = [-90, 10, 30, 55];   % reference/ground-truth angles (deg)
    tol_deg   = 8;                   % within tol_deg -> treated as the same reference class

    % Fixed colors for reference angle classes (consistent across methods)
    refColor = [ ...
        0.00 0.45 0.74;   % class -90
        0.85 0.33 0.10;   % class 10
        0.47 0.67 0.19;   % class 30
        0.49 0.18 0.56];  % class 55

    % Non-reference curves use distinct colors
    otherColorMap = lines(max(target.numDetectedTargets, 1));

    % ===================== figure routing =====================
    algo   = parse_algo_from_datatype(dataType);
    figTag = ['BeamspaceTheta_' algo '_v3'];
    hFig = findobj(0, 'Type','figure', 'Tag', figTag);

    if isempty(hFig)
        hFig = figure('Color','w', ...
                      'Name', sprintf('%s Beamspace Spectrum (Angle Axis, v3)', algo), ...
                      'Tag',  figTag);
    else
        figure(hFig); clf(hFig);
    end

    % --- journal-like appearance ---
    set(hFig,'Color','w');
    set(hFig,'Units','pixels','Position',[120 120 640 520]);
    set(hFig,'Renderer','painters');

    ax = gca; cla(ax);
    hold(ax,'on'); box(ax,'on');
    set(ax,'FontName','Times New Roman','FontSize',22, ...
           'LineWidth',2,'TickDir','out','TickLength',[0.012 0.012]);
    grid(ax,'off');

    localYMax = 0;

    % ===================== main loop =====================
    for t = 1:target.numDetectedTargets
        r    = target.binIdx(t,1);
        dBin = target.binIdx(t,2);

        slice = squeeze(Z_reconstructed(r, dBin, :, :));   % A×P

        % ---- 1) array windowing across antennas ----
        w = hamming(A);
        w = w / norm(w) * sqrt(A);
        slice_w = slice .* repmat(w, 1, P);

        % ---- 2) beamspace FFT ----
        X = fftshift(fft(slice_w, Nfft, 1), 1) / sqrt(A);
        beam_power = sum(abs(X).^2, 2);
        localYMax = max(localYMax, max(beam_power));

        % ---- 3) AoA peak ----
        [~, max_index] = max(beam_power);
        theta_peak = theta_axis(max_index);
        estimated_angles(t) = theta_peak;

        % ---- 4) mainlobe mask (peak - drop dB, keep only connected segment) ----
        bp_db = 10*log10(beam_power + eps);
        [~, peak_idx] = max(bp_db);
        peak_db = bp_db(peak_idx);

        mainlobe_drop = 25;  % 25~35 dB depending on visual preference
        thr = peak_db - mainlobe_drop;
        mask0 = bp_db >= thr;

        left = peak_idx;
        while left > 1 && mask0(left-1), left = left-1; end

        right = peak_idx;
        while right < numel(mask0) && mask0(right+1), right = right+1; end

        mask = false(size(mask0));
        mask(left:right) = true;

        bp_plot = beam_power;
        bp_plot(~mask) = NaN;

        % ---- 5) choose color ----
        [clsIdx, inClass] = map_to_ref(theta_peak, theta_ref, tol_deg);
        if inClass
            c = refColor(clsIdx,:);
        else
            c = otherColorMap(t,:);
        end

        % Main curve
        plot(ax, theta_axis, bp_plot, '-', ...
            'LineWidth', 2.4, 'Color', c, ...
            'HandleVisibility','off');

        % Peak marker
        plot(ax, theta_peak, beam_power(max_index), 'o', ...
            'MarkerSize', 4.5, 'LineWidth', 1.2, ...
            'Color', c, 'HandleVisibility','off');

        % Legend proxy
        plot(ax, NaN, NaN, '-o', ...
            'LineWidth', 1.8, 'MarkerSize', 5, ...
            'Color', c, ...
            'DisplayName', sprintf('Target %d ', t));
    end

    % ===================== axis labels =====================
    xlabel(ax, 'Angle \theta (deg)', ...
        'FontName','Times New Roman','FontSize',23,'Interpreter','tex');

    ylabel(ax, 'Beam Power', ...
        'FontName','Times New Roman','FontSize',23,'Interpreter','tex');

    % ===================== axis limits =====================
    xlim(ax, [theta_axis(1) theta_axis(end)]);
    xticks(ax, -90:30:90);

    % ===== unify y-limits across all v3 figures (FFT/OMP/SOMP/SMOMP) =====
    key = 'BeamspaceTheta_v3_GlobalYMax';
    globalYMax = getappdata(0, key);
    if isempty(globalYMax), globalYMax = 0; end
    globalYMax = max(globalYMax, localYMax);
    setappdata(0, key, globalYMax);

    yTop = globalYMax * 0.8;
    if yTop <= 0, yTop = 1; end
    ylim(ax, [0 yTop]);

    % Synchronize all opened v3 beamspace figures
    figs = findobj(0, 'Type','figure');
    for i = 1:numel(figs)
        tg = get(figs(i), 'Tag');
        if ischar(tg) && contains(tg, 'BeamspaceTheta_') && contains(tg, '_v3')
            axAll = findobj(figs(i), 'Type','axes');
            for a = 1:numel(axAll)
                ylim(axAll(a), [0 yTop]);
            end
        end
    end

    % ===== Reference AoA vertical markers =====
    dashColor = [0.70 0.70 0.70];
    dashLW    = 1.4;
    yl = ylim(ax);
    xl = xlim(ax);

    for th = theta_ref
        if th < xl(1) || th > xl(2), continue; end
        h = line(ax, [th th], yl, ...
            'LineStyle', '--', 'LineWidth', dashLW, 'Color', dashColor, ...
            'HandleVisibility', 'off');
        try, uistack(h, 'bottom'); end
    end

    % ===== Legend entry for reference lines =====
    plot(ax, NaN, NaN, '--', ...
        'LineWidth', dashLW, 'Color', dashColor, ...
        'DisplayName', 'Refer AOA');

    lgd = legend(ax,'Location','eastoutside','FontSize',10, 'FontName', 'Times New Roman');
    set(lgd,'Box','off');

    hold(ax,'off');

    % ===================== export =====================
    set(hFig, 'Renderer', 'painters');

    safe_type = regexprep(char(dataType), '[() ,/\\:*?"<>|]', '_');
    pdf_name = sprintf('Beamspace_%s_%s.pdf', algo, safe_type);

    exportgraphics(hFig, pdf_name, 'ContentType', 'vector', 'BackgroundColor', 'none');

    fprintf('>>> Successfully exported PDF: %s\n', pdf_name);
end

function [clsIdx, inClass] = map_to_ref(theta_peak, theta_ref, tol_deg)
    [dmin, idx] = min(abs(theta_peak - theta_ref(:)));
    inClass = (dmin <= tol_deg);
    clsIdx = idx;
end

function algo = parse_algo_from_datatype(dataType)
    s = lower(char(dataType));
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