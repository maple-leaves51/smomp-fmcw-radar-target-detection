function estimated_angles = Get_Angle_estimation(target, radar_parameters, range_bin, doppler_bin, Z_reconstructed, dataType)

%% DFT across Antennas (logic unchanged)
peak_index_values = zeros(radar_parameters.A, target.numDetectedTargets, radar_parameters.P);
estimated_angles  = zeros(target.numDetectedTargets,1);

for target_idx = 1:target.numDetectedTargets
    current_range_bin   = range_bin(target_idx);
    current_doppler_bin = doppler_bin(target_idx);

    data_slice = Z_reconstructed(current_range_bin, current_doppler_bin, :, :);
    peak_index_values(:, target_idx, :) = squeeze(data_slice);
end

% Compute the DFT using the DFT matrix (unchanged)
X_1d = find_1d_dft(peak_index_values, radar_parameters);
X_1d = Get_frequency_swapping_1d(X_1d, radar_parameters);

% Define the frequency axis (unchanged)
w_axis = -radar_parameters.A/2 : ((radar_parameters.A/2) - 1);
del_w  = (2*pi) / radar_parameters.A;

%% ===== Plot styling aligned to v2 (no algorithmic change) =====
algo  = parse_algo_from_datatype(dataType);          % char
figTag = ['Beamspace_' algo '_legacy'];              % distinguish from v2 window

hFig = findobj(0, 'Type','figure', 'Tag', figTag);
if isempty(hFig)
    hFig = figure('Color','w', ...
                  'Name', sprintf('%s Beamspace Spectrum (legacy)', algo), ...
                  'Tag',  figTag);
else
    figure(hFig); clf(hFig);
end

% same look-and-feel as v2
set(hFig,'Color','w');
set(hFig,'Units','pixels','Position',[120 120 800 520]);   % wide enough
set(hFig,'Renderer','painters');                            % journal export friendly

ax = gca; cla(ax);
hold(ax,'on'); box(ax,'on');

set(ax,'FontName','Times New Roman','FontSize',12, ...
       'LineWidth',1.0,'TickDir','out','TickLength',[0.012 0.012]);

grid(ax,'on'); % keep consistent with your v2 (minor grid off)

% color scheme: distinguish targets; line styles distinguish sensors
co = lines(max(target.numDetectedTargets,1));
lineStyles = {'-','--',':','-.'};   % up to 4 sensors; repeats if P>4

%% ===== Original loops (logic unchanged) =====
for target_idx = 1:target.numDetectedTargets
    for Sensor_idx = 1:radar_parameters.P

        target_magnitude = abs(squeeze(X_1d(:, target_idx, Sensor_idx)));

        % NOTE: only cosmetic changes: linewidth/markersize/color/legend name
        ls = lineStyles{1 + mod(Sensor_idx-1, numel(lineStyles))};
        plot(ax, w_axis, target_magnitude, [ls 'o'], ...
            'LineWidth', 1.6, 'MarkerSize', 4.5, ...
            'Color', co(target_idx,:), ...
            'DisplayName', sprintf('T%d-S%d', target_idx, Sensor_idx));

        [~, max_index] = max(target_magnitude);
        peak_index = w_axis(max_index);

        omega = peak_index * del_w;
        theta = asin((omega * radar_parameters.lambda) / (2*pi*radar_parameters.d));
        theta_degrees = theta * (180/pi);

        estimated_angles(target_idx) = theta_degrees;  % unchanged (still overwritten per sensor)

        disp(['Target ', num2str(target_idx), ', Sensor ', num2str(Sensor_idx), ...
              ': Angle of Arrival = ', num2str(theta_degrees), ' degrees']);
    end
end

%% ===== Labels / Title aligned to v2 =====
xlabel(ax, 'DFT bin k', 'FontName','Times New Roman','FontSize',13);
ylabel(ax, 'Magnitude', 'FontName','Times New Roman','FontSize',13);

if strcmp(dataType,'estimated_angles')
    mainTitle = 'Magnitude of DFT Across Antennas for All Targets';
elseif strcmp(dataType,'estimated_angles_reconstructed')
    mainTitle = 'Magnitude of DFT Across Antennas for All Targets (Z\_Reconstructed)';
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

function algo = parse_algo_from_datatype(dataType)
    s = lower(char(dataType));

    % if your MATLAB is old and "contains" is unsupported, replace with strfind()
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