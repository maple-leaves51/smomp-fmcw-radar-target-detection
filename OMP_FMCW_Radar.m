function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, max_iterations, radar_parameters)
%disp("ENTERED FUNCTION:OMP ");
%disp(mfilename);

    % ===================== ADDED: minimal timeout fuse =====================
    TIMEOUT_S = 60;
    try
        if isstruct(radar_parameters) && isfield(radar_parameters,'timeout_omp_s') ...
                && ~isempty(radar_parameters.timeout_omp_s)
            TIMEOUT_S = double(radar_parameters.timeout_omp_s);
        end
    catch
        TIMEOUT_S = 60;
    end
    if ~isfinite(TIMEOUT_S) || TIMEOUT_S <= 0
        TIMEOUT_S = 60;
    end
    t_start = tic;
    % =====================================================================

    N = radar_parameters.N;  % Number of rows in reconstructed matrix
    L = radar_parameters.L;  % Number of columns in reconstructed matrix
    A = radar_parameters.A;  % Number of channels (or antennas)
    P = radar_parameters.P;  % Number of Sensors 

    % Initialize the reconstructed output for all channels
    Z_reconstructed = zeros(N, L, A, P);  

    % Iterate over each sensor
    for Sensor_idx = 1:P

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_reconstructed = [];
            return;
        end
        % ===============================================================

        % Iterate over each channel
        for ant = 1:A

            % ===================== ADDED: timeout check =====================
            if toc(t_start) > TIMEOUT_S
                Z_reconstructed = [];
                return;
            end
            % ===============================================================

            X = X_subsampled(:, :, ant, Sensor_idx);  % Extract the current channel's data
            y = X(:);  % Vectorized form of the IF signal for the current channel
            [N1, L1] = size(X);  % Size of the IF signal matrix for the current channel

            Z_reconstructed_cols = zeros(N,L);
            Z_reconstructed_cols = reshape(Z_reconstructed_cols,[N,L]);

            % 在开始 while 循环前，计算当前通道的总能量
            norm_y = norm(y, 2); 

            % 如果信号本身几乎没能量，直接跳过，防止除以 0
            if norm_y < 1e-12
                continue; 
            end

            residual    = y;  
            support_set = [];  
            H_s         = [];  
            l           = 0;  

            % Main OMP loop
            while ((norm(residual, 2) / norm_y > 0.05) && (l < max_iterations))

                % ===================== ADDED: timeout check =====================
                if toc(t_start) > TIMEOUT_S
                    Z_reconstructed = [];
                    return;
                end
                % ===============================================================

                l = l + 1;

                % Compute correlation with the measurement matrix (FL ⊗ FN)
                Rl = reshape(residual, [N1, L1]);  
                result = (H2)' * Rl * (conj(H1));  
                beta = result(:);  

                % Find the index of the column with maximum correlation
                [~, jl] = max(abs(beta));  

                % Update the support set
                support_set = [support_set, jl];  

                % Construct the new column of H_s corresponding to the new index
                [p, q] = compute_indices(jl, N);  
                new_column = kron((H1(:, p)), (H2(:, q)));  

                % Incrementally update H_s with the new column
                H_s = [H_s, new_column];  

                % Least-squares solution for the selected support set
                x_estimated = inv((H_s)' * H_s) * (H_s)' * y;

                % ===================== ADDED: timeout check =====================
                if toc(t_start) > TIMEOUT_S
                    Z_reconstructed = [];
                    return;
                end
                % ===============================================================

                % Update the residual
                residual = y - H_s * x_estimated;  
            end

            % Assign the estimated values back to the corresponding positions in Z for this channel
            if ~isempty(support_set)
                Z_reconstructed_cols(support_set) = x_estimated;  
                Z_reconstructed_cols = reshape(Z_reconstructed_cols, N, L);  
                Z_reconstructed(:, :, ant, Sensor_idx) = Z_reconstructed_cols;
            end

        end
    end

    %disp("OMP Finished");
end