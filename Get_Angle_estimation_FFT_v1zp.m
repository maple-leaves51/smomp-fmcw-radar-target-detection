function estimated_angles = Get_Angle_estimation_FFT_v1zp(target, radar_parameters, range_bin, doppler_bin, Z_reconstructed, dataType)
% Get_Angle_estimation_FFT_v1zp
% Legacy v1 AoA estimation definition (per-sensor, overwrite per target)
% + add zero-padding spatial FFT (Nfft>=A) for smoother spectrum.
%
% Interface intentionally matches v1:
%   (target, radar_parameters, range_bin, doppler_bin, Z_reconstructed, dataType)
%
% Algorithmic definition kept:
%   - Use each sensor spectrum independently
%   - estimated_angles(target_idx) is overwritten by each sensor (final = last sensor)
%
% Change vs v1:
%   - Replace DFT-matrix based A-point DFT by zero-padded FFT of length Nfft (>=A)
%   - No windowing (to avoid changing sidelobe characteristics)
%   - Plot style: curve has NO markers; only peak point has marker (v3-like)

    A = radar_parameters.A;
    P = radar_parameters.P;

    estimated_angles = zeros(target.numDetectedTargets, 1);
    if target.numDetectedTargets == 0
        return;
    end

    % -------------------- zero-padding control --------------------
    Nfft = 128;                 % suggest: 64/128/256; must be >= A
    if Nfft < A, Nfft = A; end
    if mod(Nfft, 2) ~= 0, Nfft = Nfft + 1; end

    % Spatial frequency bins (centered)
    w_axis = -Nfft/2 : (Nfft/2 - 1);
    del_w  = (2*pi) / Nfft;

    % -------------------- collect antenna snapshots (unchanged) --------------------
    peak_index_values = zeros(A, target.numDetectedTargets, P);

    for target_idx = 1:target.numDetectedTargets
        rBin = range_bin(target_idx);
        dBin = doppler_bin(target_idx);

        data_slice = Z_reconstructed(rBin, dBin, :, :);               % 1x1xAxP
        peak_index_values(:, target_idx, :) = squeeze(data_slice);    % AxTxP
    end

    % -------------------- zero-padded spatial FFT (local only) --------------------
    % Note: no windowing; normalization uses sqrt(A) to stay comparable in scale
    X_1d = fftshift(fft(peak_index_values, Nfft, 1), 1) / sqrt(A);    % Nfft x T x P

    % -------------------- plotting style --------------------
    algo   = 'FFT';  % forced FFT naming as requested
    figTag = ['Beamspace_' algo '_v1zp'];

    hFig = findobj(0, 'Type','figure', 'Tag', figTag);
    if isempty(hFig)
        hFig = figure('Color','w', ...
                      'Name', sprintf('%s Beamspace Spectrum (v1+ZP)', algo), ...
                      'Tag',  figTag);
    else
        figure(hFig); clf(hFig);
    end

    set(hFig,'Color','w');
    set(hFig,'Units','pixels','Position',[120 120 800 520]);
    set(hFig,'Renderer','painters');

    ax = gca; cla(ax);
    hold(ax,'on'); box(ax,'on');
    set(ax,'FontName','Times New Roman','FontSize',12, ...
           'LineWidth',1.0,'TickDir','out','TickLength',[0.012 0.012]);
    grid(ax,'on');

    co = lines(max(target.numDetectedTargets,1));
    lineStyles = {'-','--',':','-.'};   % up to 4 sensors; repeats if P>4

    % -------------------- legacy per-target / per-sensor definition --------------------
    for target_idx = 1:target.numDetectedTargets
        for Sensor_idx = 1:P
            target_magnitude = abs(squeeze(X_1d(:, target_idx, Sensor_idx)));

            % Peak search (unchanged)
            [~, max_index] = max(target_magnitude);
            peak_k = w_axis(max_index);

            omega = peak_k * del_w;
            theta = asin((omega * radar_parameters.lambda) / (2*pi*radar_parameters.d));
            theta_degrees = theta * (180/pi);

            % keep legacy definition: overwrite per sensor (final value = last sensor)
            estimated_angles(target_idx) = theta_degrees;

            % style selection
            ls = lineStyles{1 + mod(Sensor_idx-1, numel(lineStyles))};
            c  = co(target_idx,:);

            % (1) main curve: NO markers, and keep it out of legend
            plot(ax, w_axis, target_magnitude, ls, ...
                'LineWidth', 1.6, ...
                'Color', c, ...
                'HandleVisibility','off');

            % (2) peak marker ONLY: draw one circle at peak, not in legend
            plot(ax, peak_k, target_magnitude(max_index), 'o', ...
                'MarkerSize', 5, 'LineWidth', 1.2, ...
                'Color', c, ...
                'HandleVisibility','off');

            % (3) legend proxy: line + circle (NaN) so legend shows style without cluttering plot
            plot(ax, NaN, NaN, [ls 'o'], ...
                'LineWidth', 1.6, 'MarkerSize', 5, ...
                'Color', c, ...
                'DisplayName', sprintf('T%d-S%d (%.1f^\\circ)', target_idx, Sensor_idx, theta_degrees));

            fprintf('FFT(v1+ZP) Target %d, Sensor %d: AoA = %.2f deg | (r,d)=(%d,%d)\n', ...
                target_idx, Sensor_idx, theta_degrees, range_bin(target_idx), doppler_bin(target_idx));
        end
    end

    xlabel(ax, sprintf('DFT bin k (Nfft=%d)', Nfft), 'FontName','Times New Roman','FontSize',13);
    ylabel(ax, 'Magnitude', 'FontName','Times New Roman','FontSize',13);

    % Keep your dataType-based text (cosmetic only)
    if strcmp(char(dataType),'estimated_angles')
        mainTitle = 'Magnitude of DFT Across Antennas for All Targets';
    elseif strcmp(char(dataType),'estimated_angles_reconstructed')
        mainTitle = 'Magnitude of DFT Across Antennas for All Targets (Z_Reconstructed)';
    else
        mainTitle = 'Magnitude of DFT Across Antennas';
    end

    title(ax, sprintf('%s：%s', algo, mainTitle), ...
          'FontName','Times New Roman','FontSize',14,'FontWeight','bold', ...
          'Interpreter','none');

    leg = legend(ax,'Location','northeastoutside','FontSize',10);
    set(leg,'Box','off');

    hold(ax,'off');
end