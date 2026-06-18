


%% Stopping criteria model-1

%% Function for SOMP in FMCW Radar
%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, max_iterations, radar_parameters)
function Z_reconstructed = SOMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters,stop_mode,tau,normalized,max_iterations,epsilon_diff)
% disp("ENTERED FUNCTION:SOMP ");
% disp(mfilename);

    % ===================== ADDED: timeout fuse =====================
    % Default 60s; can be overridden by radar_parameters.timeout_somp_s
    TIMEOUT_S = 60;
    try
        if isstruct(radar_parameters) && isfield(radar_parameters,'timeout_somp_s') && ~isempty(radar_parameters.timeout_somp_s)
            TIMEOUT_S = double(radar_parameters.timeout_somp_s);
        end
    catch
        TIMEOUT_S = 60;
    end
    if ~isfinite(TIMEOUT_S) || TIMEOUT_S <= 0
        TIMEOUT_S = 60;
    end
    t_start = tic;  % function-level timer
    % ===============================================================

   if (stop_mode == 1)
    N = radar_parameters.N;  % Number of rows in reconstructed matrix
    L = radar_parameters.L;  % Number of columns in reconstructed matrix
    A = radar_parameters.A;  % Number of antennas (channels)
    P = radar_parameters.P;  % Number of sensors

    disp("current epsilon inside");
    disp(epsilon);

    % Initialize the reconstructed output
    Z_reconstructed = zeros(N, L, A, P);  % 4D matrix for reconstructed signals
    [N1,L1,~,~] = size(X_subsampled);
    %disp(size(X_subsampled));

    % Convert all measurements into a multiple measurement vector (Y)
    Y = zeros(N1 * L1, A * P);  % Stack measurements from all antennas and sensors 
    for Sensor_idx = 1:P
        for ant = 1:A
            X = X_subsampled(:, :, ant, Sensor_idx);  % Extract data for the current antenna and sensor
            Y(:, (Sensor_idx - 1) * A + ant) = X(:);  % Vectorize and stack in Y
        end
    end
    
    %for i = 1:max_iterations
    % Initialize residual with the multiple measurement vector
    residual = Y;  % Residual is initially set to Y
    support_set = [];  % Common support set
    H_s = [];  % Measurement matrix for selected support set

    % Main SOMP loop
    l = 0;  % Iteration count
    %while ((norm(residual(:), 2) > epsilon) && (l < max_iterations))
     %while ((norm(residual(:), 2) > epsilon))
     for i = 1:max_iterations

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_reconstructed = [];  % tell caller to skip this frame
            return;
        end
        % ===============================================================

        l = l + 1;
%        disp("current residual computed");
%        disp(norm(residual(:), 2));
        % Reshape residuals to compute correlation
        Rl = reshape(residual, N1, L1, A, P);  % Reshape residual to multi-dimensional format
        total_correlation = zeros(N * L, 1);  % Initialize correlation vector

        % Compute correlation for all antennas and sensors
        for Sensor_idx = 1:P
            for ant = 1:A
                R_ant_sensor = Rl(:, :, ant, Sensor_idx);  % Residual for specific antenna and sensor
                result = (H2)' * R_ant_sensor * (conj(H1));  % Compute correlation using DFT matrices
                total_correlation = total_correlation + abs(result(:));  % Aggregate correlation
            end
        end

        % Find the index of the column with maximum cumulative correlation
        [~, jl] = max(total_correlation);  % Index of the column with maximum correlation

        % Update the shared support set

            support_set = [support_set, jl];  % Add the new index to the support set

            % Construct the new column of H_s corresponding to the new index
            [p, q] = compute_indices(jl, N);  % Compute indices for Kronecker product
            new_column = kron((H1(:, p)), (H2(:, q)));  % New column for H_s
            H_s = [H_s, new_column];  % Append new column to the existing matrix


        % Solve least-squares problem across all measurements
        %x_estimated = pinv(H_s) * Y;  % Least-squares solution for all measurements

        x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;
        % disp(size(x_estimated));
        % disp(size(support_set));


        % Update residual
        residual = Y - H_s * x_estimated;  % Update residual for all measurements
        if ((norm(residual(:), 2) < epsilon))
            break;
        end

    end


     % disp(size(Z_reconstructed_cols));
     %disp(size(x_estimated));
     %disp(size(support_set));
     %disp(support_set);
     %disp(x_estimated);

    % Assign the estimated values back to the reconstructed matrix
    Z_reconstructed_cols = zeros(N * L, A * P);  % Sparse coefficient matrix
    if ~isempty(support_set)
    Z_reconstructed_cols(support_set, :) = x_estimated;  % Assign reconstructed coefficients
    end
    % Distribute reconstructed data back to all antennas and sensors
    for Sensor_idx = 1:P
        for ant = 1:A
            Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
        end
    end




elseif (stop_mode == 2)

%% Stopping criteria model 2

%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters)
    N = radar_parameters.N;  % Number of rows in reconstructed matrix
    L = radar_parameters.L;  % Number of columns in reconstructed matrix
    A = radar_parameters.A;  % Number of antennas (channels)
    P = radar_parameters.P;  % Number of sensors

    disp("current epsilon_diff inside");
    disp(epsilon_diff);

    Z_reconstructed = zeros(N, L, A, P);
    [N1, L1, ~, ~] = size(X_subsampled);

    Y = zeros(N1 * L1, A * P);
    for Sensor_idx = 1:P
        for ant = 1:A
            X = X_subsampled(:, :, ant, Sensor_idx);
            Y(:, (Sensor_idx - 1) * A + ant) = X(:);
        end
    end

    residual = Y;
    residual_previous = Y;  % Just initialize to Y, no need for Inf
    support_set = [];
    H_s = [];

    l = 0;
    residual_diff_norm = Inf;  % Start with a high value to enter the loop
    %residual_diff_norm = 0;
    %while residual_diff_norm >= epsilon
        for i = 1:max_iterations

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_reconstructed = [];
            return;
        end
        % ===============================================================

        l = l + 1;

        Rl = reshape(residual, N1, L1, A, P);
        total_correlation = zeros(N * L, 1);

        for Sensor_idx = 1:P
            for ant = 1:A
                R_ant_sensor = Rl(:, :, ant, Sensor_idx);
                result = (H2)' * R_ant_sensor * (conj(H1));
                total_correlation = total_correlation + abs(result(:));
            end
        end

        [~, jl] = max(total_correlation);

        
        support_set = [support_set, jl];
        [p, q] = compute_indices(jl, N);
        new_column = kron((H1(:, p)), (H2(:, q)));
        H_s = [H_s, new_column];

        x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;

        % Store current residual before updating
        residual_previous = residual;

        % Update residual
        residual = Y - H_s * x_estimated;

        % Compute norm difference
        residual_diff_norm = (norm(residual(:) - residual_previous(:), 2))/(norm(Y(:),2));
        disp("current residual_diff_norm");
        disp(residual_diff_norm);
         %while (((norm(residual(:), 2))/(norm(Y(:),2))) > epsilon)
         if (residual_diff_norm < epsilon_diff)
             break;
         end

        
    end

    Z_reconstructed_cols = zeros(N * L, A * P);
    if ~isempty(support_set)
        Z_reconstructed_cols(support_set, :) = x_estimated;
    end

    for Sensor_idx = 1:P
        for ant = 1:A
            Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
        end
    end




elseif (stop_mode == 3)

%% Stopping Criteria Model 3

%% Function for SOMP in FMCW Radar
%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, max_iterations, radar_parameters)
%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters,tau)
    N = radar_parameters.N;  % Number of rows in reconstructed matrix
    L = radar_parameters.L;  % Number of columns in reconstructed matrix
    A = radar_parameters.A;  % Number of antennas (channels)
    P = radar_parameters.P;  % Number of sensors

    disp("current tau value inside");
    disp(tau);
    %tau =1000;
    % Initialize the reconstructed output
    Z_reconstructed = zeros(N, L, A, P);  % 4D matrix for reconstructed signals
    [N1,L1,~,~] = size(X_subsampled);
    %disp(size(X_subsampled));

    % Convert all measurements into a multiple measurement vector (Y)
    Y = zeros(N1 * L1, A * P);  % Stack measurements from all antennas and sensors 
    for Sensor_idx = 1:P
        for ant = 1:A
            X = X_subsampled(:, :, ant, Sensor_idx);  % Extract data for the current antenna and sensor
            Y(:, (Sensor_idx - 1) * A + ant) = X(:);  % Vectorize and stack in Y
        end
    end

    % Initialize residual with the multiple measurement vector
    residual = Y;  % Residual is initially set to Y
    support_set = [];  % Common support set
    H_s = [];  % Measurement matrix for selected support set
    
    % Main SOMP loop
    %l = 0;  % Iteration count
    %while ((norm(residual(:), 2) > epsilon) && (l < max_iterations))
     %while ((norm(residual(:), 2) > epsilon))
     for i = 1:max_iterations

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_reconstructed = [];
            return;
        end
        % ===============================================================

        %l = l + 1;
       % disp("current residual");
       % disp(norm(residual(:), 2));
        % Reshape residuals to compute correlation
        Rl = reshape(residual, N1, L1, A, P);  % Reshape residual to multi-dimensional format
        total_correlation = zeros(N * L, 1);  % Initialize correlation vector

        % Compute correlation for all antennas and sensors
        for Sensor_idx = 1:P
            for ant = 1:A
                R_ant_sensor = Rl(:, :, ant, Sensor_idx);  % Residual for specific antenna and sensor
                result = (H2)' * R_ant_sensor * (conj(H1));  % Compute correlation using DFT matrices
                total_correlation = total_correlation + abs(result(:));  % Aggregate correlation
            end
        end
        

        % Find the index of the column with maximum cumulative correlation
        [max_corr, jl] = max(total_correlation);  % Index of the column with maximum correlation
        disp("interested tau correlation");
        disp(max_corr);
         % Check if correlation is below threshold
            if max_corr < tau  
                disp('Stopping OMP: Maximum correlation below threshold.');
                break; % Stop iteration
            end


        % Update the shared support set

            support_set = [support_set, jl];  % Add the new index to the support set

            % Construct the new column of H_s corresponding to the new index
            [p, q] = compute_indices(jl, N);  % Compute indices for Kronecker product
            new_column = kron((H1(:, p)), (H2(:, q)));  % New column for H_s
            H_s = [H_s, new_column];  % Append new column to the existing matrix


        % Solve least-squares problem across all measurements
        %x_estimated = pinv(H_s) * Y;  % Least-squares solution for all measurements

        x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;
        % disp(size(x_estimated));
        % disp(size(support_set));


        % Update residual
        residual = Y - H_s * x_estimated;  % Update residual for all measurements
       if ((norm(residual(:), 2) < epsilon))
           break;
       end

    end


     % disp(size(Z_reconstructed_cols));
     %disp(size(x_estimated));
     %disp(size(support_set));
     %disp(support_set);
     %disp(x_estimated);

    % Assign the estimated values back to the reconstructed matrix
    Z_reconstructed_cols = zeros(N * L, A * P);  % Sparse coefficient matrix
    if ~isempty(support_set)
    Z_reconstructed_cols(support_set, :) = x_estimated;  % Assign reconstructed coefficients
    end
    % Distribute reconstructed data back to all antennas and sensors
    for Sensor_idx = 1:P
        for ant = 1:A
            Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
        end
    end


   elseif(stop_mode == 4)
       %% Stopping criteria model-4

%% Function for SOMP in FMCW Radar
%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, max_iterations, radar_parameters)
%function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters,stop_mode,tau)
    N = radar_parameters.N;  % Number of rows in reconstructed matrix
    L = radar_parameters.L;  % Number of columns in reconstructed matrix
    A = radar_parameters.A;  % Number of antennas (channels)
    P = radar_parameters.P;  % Number of sensors
     epsilon = normalized;
%     disp("current epsilon inside");
%     disp(epsilon);

    % Initialize the reconstructed output
    Z_reconstructed = zeros(N, L, A, P);  % 4D matrix for reconstructed signals
    [N1,L1,~,~] = size(X_subsampled);
    %disp(size(X_subsampled));

    % Convert all measurements into a multiple measurement vector (Y)
    Y = zeros(N1 * L1, A * P);  % Stack measurements from all antennas and sensors 
    for Sensor_idx = 1:P
        for ant = 1:A
            X = X_subsampled(:, :, ant, Sensor_idx);  % Extract data for the current antenna and sensor
            Y(:, (Sensor_idx - 1) * A + ant) = X(:);  % Vectorize and stack in Y
        end
    end

    % Initialize residual with the multiple measurement vector
    residual = Y;  % Residual is initially set to Y
    support_set = [];  % Common support set
    H_s = [];  % Measurement matrix for selected support set
    %max_iterations = 25;
    %max_iterations = 10;
    % Main SOMP loop
    %l = 0;  % Iteration count
    %while ((norm(residual(:), 2) > epsilon) && (l < max_iterations))
    
     %while (((norm(residual(:), 2))/(norm(Y(:),2))) > epsilon)
     for i = 1:max_iterations
          %while ((norm(residual, 2) > epsilon) && (l < max_iterations))

        % ===================== ADDED: timeout check =====================
        if toc(t_start) > TIMEOUT_S
            Z_reconstructed = [];
            return;
        end
        % ===============================================================

        %l = l + 1;
        % 
        
       % disp("Interested_value")
        Interested_value = (norm(residual(:), 2))/(norm(Y(:),2));
       % disp(Interested_value);
        % 
       %disp("current residual computed");
       %disp(norm(residual(:), 2));
        % Reshape residuals to compute correlation
        Rl = reshape(residual, N1, L1, A, P);  % Reshape residual to multi-dimensional format
        total_correlation = zeros(N * L, 1);  % Initialize correlation vector

        % Compute correlation for all antennas and sensors
        for Sensor_idx = 1:P
            for ant = 1:A
                R_ant_sensor = Rl(:, :, ant, Sensor_idx);  % Residual for specific antenna and sensor
                result = (H2)' * R_ant_sensor * (conj(H1));  % Compute correlation using DFT matrices
                total_correlation = total_correlation + abs(result(:));  % Aggregate correlation
            end
        end

        % Find the index of the column with maximum cumulative correlation
        [~, jl] = max(total_correlation);  % Index of the column with maximum correlation

        % Update the shared support set

            support_set = [support_set, jl];  % Add the new index to the support set

            % Construct the new column of H_s corresponding to the new index
            [p, q] = compute_indices(jl, N);  % Compute indices for Kronecker product
            new_column = kron((H1(:, p)), (H2(:, q)));  % New column for H_s
            H_s = [H_s, new_column];  % Append new column to the existing matrix


        % Solve least-squares problem across all measurements
        %x_estimated = pinv(H_s) * Y;  % Least-squares solution for all measurements

        x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;
        % disp(size(x_estimated));
        % disp(size(support_set));


        % Update residual
        residual = Y - H_s * x_estimated;  % Update residual for all measurements
        
        if (((norm(residual(:), 2))/(norm(Y(:),2))) < epsilon) %Normalized residual value
             break;
        end

    end


     % disp(size(Z_reconstructed_cols));
     %disp(size(x_estimated));
     %disp(size(support_set));
     %disp(support_set);
     %disp(x_estimated);

    % Assign the estimated values back to the reconstructed matrix
    Z_reconstructed_cols = zeros(N * L, A * P);  % Sparse coefficient matrix
    if ~isempty(support_set)
    Z_reconstructed_cols(support_set, :) = x_estimated;  % Assign reconstructed coefficients
    end
    % Distribute reconstructed data back to all antennas and sensors
    for Sensor_idx = 1:P
        for ant = 1:A
            Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
        end
    end
   end

   %disp("SOMP Finished")
end






%% Stopping criteria model 2
% 
% function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters)
%     N = radar_parameters.N;  % Number of rows in reconstructed matrix
%     L = radar_parameters.L;  % Number of columns in reconstructed matrix
%     A = radar_parameters.A;  % Number of antennas (channels)
%     P = radar_parameters.P;  % Number of sensors
% 
%     disp("current epsilon inside");
%     disp(epsilon);
% 
%     Z_reconstructed = zeros(N, L, A, P);
%     [N1, L1, ~, ~] = size(X_subsampled);
% 
%     Y = zeros(N1 * L1, A * P);
%     for Sensor_idx = 1:P
%         for ant = 1:A
%             X = X_subsampled(:, :, ant, Sensor_idx);
%             Y(:, (Sensor_idx - 1) * A + ant) = X(:);
%         end
%     end
% 
%     residual = Y;
%     residual_previous = Y;  % Just initialize to Y, no need for Inf
%     support_set = [];
%     H_s = [];
% 
%     l = 0;
%     residual_diff_norm = Inf;  % Start with a high value to enter the loop
% 
%     while residual_diff_norm >= epsilon
%         l = l + 1;
% 
%         Rl = reshape(residual, N1, L1, A, P);
%         total_correlation = zeros(N * L, 1);
% 
%         for Sensor_idx = 1:P
%             for ant = 1:A
%                 R_ant_sensor = Rl(:, :, ant, Sensor_idx);
%                 result = (H2)' * R_ant_sensor * (conj(H1));
%                 total_correlation = total_correlation + abs(result(:));
%             end
%         end
% 
%         [~, jl] = max(total_correlation);
%         support_set = [support_set, jl];
%         [p, q] = compute_indices(jl, N);
%         new_column = kron((H1(:, p)), (H2(:, q)));
%         H_s = [H_s, new_column];
% 
%         x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;
% 
%         % Store current residual before updating
%         residual_previous = residual;
% 
%         % Update residual
%         residual = Y - H_s * x_estimated;
% 
%         % Compute norm difference
%         residual_diff_norm = norm(residual(:) - residual_previous(:), 2);
% 
%         disp("current residual_diff_norm");
%         disp(residual_diff_norm);
%     end
% 
%     Z_reconstructed_cols = zeros(N * L, A * P);
%     if ~isempty(support_set)
%         Z_reconstructed_cols(support_set, :) = x_estimated;
%     end
% 
%     for Sensor_idx = 1:P
%         for ant = 1:A
%             Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
%         end
%     end
% end








%% Stopping critera model 3

%% Function for SOMP in FMCW Radar
% function Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters)
%     N = radar_parameters.N;  % Number of rows in reconstructed matrix
%     L = radar_parameters.L;  % Number of columns in reconstructed matrix
%     A = radar_parameters.A;  % Number of antennas (channels)
%     P = radar_parameters.P;  % Number of sensors
% 
%     disp("current epsilon inside");
%     disp(epsilon);
% 
%     % Initialize the reconstructed output
%     Z_reconstructed = zeros(N, L, A, P);  % 4D matrix for reconstructed signals
%     [N1,L1,~,~] = size(X_subsampled);
% 
%     % Convert all measurements into a multiple measurement vector (Y)
%     Y = zeros(N1 * L1, A * P);  % Stack measurements from all antennas and sensors 
%     for Sensor_idx = 1:P
%         for ant = 1:A
%             X = X_subsampled(:, :, ant, Sensor_idx);  % Extract data for the current antenna and sensor
%             Y(:, (Sensor_idx - 1) * A + ant) = X(:);  % Vectorize and stack in Y
%         end
%     end
% 
%     % Initialize residual with the multiple measurement vector
%     residual = Y;  % Residual is initially set to Y
%     support_set = [];  % Common support set
%     H_s = [];  % Measurement matrix for selected support set
% 
%     % Initialize previous residual
%     residual_previous = residual;  % Store the initial residual for comparison
% 
%     % Main SOMP loop
%     l = 0;  % Iteration count
%     while true
%         l = l + 1;
% 
%         % Reshape residuals to compute correlation
%         Rl = reshape(residual, N1, L1, A, P);  % Reshape residual to multi-dimensional format
%         total_correlation = zeros(N * L, 1);  % Initialize correlation vector
% 
%         % Compute correlation for all antennas and sensors
%         for Sensor_idx = 1:P
%             for ant = 1:A
%                 R_ant_sensor = Rl(:, :, ant, Sensor_idx);  % Residual for specific antenna and sensor
%                 result = (H2)' * R_ant_sensor * (conj(H1));  % Compute correlation using DFT matrices
%                 total_correlation = total_correlation + abs(result(:));  % Aggregate correlation
%             end
%         end
% 
%         % Find the index of the column with maximum cumulative correlation
%         [~, jl] = max(total_correlation);  % Index of the column with maximum correlation
% 
%         % Update the shared support set
%         support_set = [support_set, jl];  % Add the new index to the support set
% 
%         % Construct the new column of H_s corresponding to the new index
%         [p, q] = compute_indices(jl, N);  % Compute indices for Kronecker product
%         new_column = kron((H1(:, p)), (H2(:, q)));  % New column for H_s
%         H_s = [H_s, new_column];  % Append new column to the existing matrix
% 
%         % Solve least-squares problem across all measurements
%         x_estimated = inv((H_s)' * H_s) * (H_s)' * Y;
% 
%         % Update residual
%         residual = Y - H_s * x_estimated;  % Update residual for all measurements
% 
%         % Compute the L2 norm of the difference between current and previous residuals
%         residual_diff_norm = norm(residual(:) - residual_previous(:), 2);
% 
%          disp("current residual_diff_norm residual");
%          disp(residual_diff_norm);
% 
%         % Check stopping condition
%         if residual_diff_norm < epsilon
%             break;  % Stop if the difference in residuals is below the threshold
%         end
% 
%         % Update previous residual for the next iteration
%         residual_previous = residual;
%     end
% 
%     % Assign the estimated values back to the reconstructed matrix
%     Z_reconstructed_cols = zeros(N * L, A * P);  % Sparse coefficient matrix
%     if ~isempty(support_set)
%         Z_reconstructed_cols(support_set, :) = x_estimated;  % Assign reconstructed coefficients
%     end
%     % Distribute reconstructed data back to all antennas and sensors
%     for Sensor_idx = 1:P
%         for ant = 1:A
%             Z_reconstructed(:, :, ant, Sensor_idx) = reshape(Z_reconstructed_cols(:, (Sensor_idx - 1) * A + ant), N, L);
%         end
%     end
% end