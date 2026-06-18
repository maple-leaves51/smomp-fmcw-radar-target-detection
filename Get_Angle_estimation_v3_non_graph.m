function estimated_angles = Get_Angle_estimation_v3_non_graph(target, radar_parameters, Z_reconstructed, dataType) %#ok<INUSD>
% Get_Angle_estimation_v3_non_graph
% Beamspace spectrum with zero-padding spatial FFT, NO PLOTTING.
%
% Keep interface: (target, radar_parameters, Z_reconstructed, dataType)
% - Uses target.binIdx: [range_bin, doppler_bin]
% - Windowing across antennas + zero-padding FFT + fuse across sensors
% - Output: estimated_angles (deg), length = target.numDetectedTargets
%
% NOTE: This version does NOT create figures and does NOT plot anything.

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

    % ===================== main loop (NO PLOTTING) =====================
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

        % ---- 3) AoA peak ----
        [~, max_index] = max(beam_power);
        theta_peak = theta_axis(max_index);
        estimated_angles(t) = theta_peak;
    end
end