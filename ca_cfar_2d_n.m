
function [CFAR_output,range_bin, doppler_bin] = ca_cfar_2d_n(integratedData, training_cells, guard_cells,threshold, radar_parameters,running_mode)
    
    % Get the dimensions
    N = radar_parameters.N;  % Number of range cells
    L = radar_parameters.L;  % Number of doppler cells
    % Initialize peak_i and peak_j to NaN to indicate no peak detected
    range_bin = [];
    doppler_bin = [];
    % Detection matrix
    CFAR_output = zeros(N/2, L);

    % Determine the start and end points for the main CFAR loop

    range_start   = training_cells(1) + guard_cells(1) + 1; %7 
    range_end     = (N/2) - (training_cells(1) + guard_cells(1)); %122
    doppler_start = training_cells(2) + guard_cells(2) + 1; %7
    doppler_end   = L - (training_cells(2) + guard_cells(2));%122
    % disp('Detected target Localized_SNR_dB');
   
  if(running_mode == 0)
    %% Main CFAR Loop
    % Loop over the range dimension
    for i = range_start:range_end %7 to 122
        % Loop over the doppler dimension
        for j = doppler_start:doppler_end %7 to 122

            % Initialize noise level and noise cells count
            Noise_level = 0;
            Noise_cells_count = 0;

            % Define the window length for training and guard cells
            range_window = (i - training_cells(1) - guard_cells(1)):(i + training_cells(1) + guard_cells(1));  %1 to 13
            doppler_window = (j - training_cells(2) - guard_cells(2)):(j + training_cells(2) + guard_cells(2)); %1 to 13

           %% Inner Loops for Noise Level Calculation
            % Calculate noise level from training cells
            for p = range_window
                for q = doppler_window
                        if (abs(i- p) > guard_cells(1) || abs(j - q) > guard_cells(2))
                           Noise_level = Noise_level + abs(integratedData(p, q))^2;
                          
                          Noise_cells_count = Noise_cells_count + 1;
                        end        
                end
            end

           %% Noise Level Averaging and SNR Calculation
            % Calculate average noise level
            Average_noise_level = Noise_level / Noise_cells_count;
            
            % Calculate Signal power of Cell Under Test
             CUT_signal_power = abs(integratedData(i, j))^2;  
              

            % Compute Localized SNR
            Localized_SNR = CUT_signal_power / (Average_noise_level+1);
   
            % Convert SNR from linear scale to dB
            %Localized_SNR_dB = pow2db(Localized_SNR);
              Localized_SNR_dB = 10*(log10(Localized_SNR));
%                   fprintf('(%3d,%3d) | CUT=%.4e | Noise=%.4e | SNR=%.2f | SNR_dB=%.2f\n', ...
%         i, j, CUT_signal_power, Average_noise_level, Localized_SNR, Localized_SNR_dB);
             %% Threshold Comparison and Detection
            if (Localized_SNR_dB > threshold)
                CFAR_output(i, j) = Localized_SNR_dB;
                % disp('Detected target Localized_SNR_dB and Location');
                % disp(Localized_SNR_dB);
                %disp(['i: ', num2str(i), ', j: ', num2str(j)]);
                % disp(['(i,j)= ', num2str(i),',', num2str(j)]);
                    %target.data(target.numDetectedTargets, :) = [range_value, velocity_value,SNR];
                 range_bin = [range_bin; i];
                doppler_bin = [doppler_bin; j];
            end

        end
   end
  

  elseif (running_mode == 1) % Target with Maximun SNR

   %% Main CFAR Loop
    % Loop over the range dimension
    for i = range_start:range_end %7 to 122
        % Loop over the doppler dimension
        for j = doppler_start:doppler_end %7 to 122

            % Initialize noise level and noise cells count
            Noise_level = 0;
            Noise_cells_count = 0;

            % Define the window length for training and guard cells
            range_window = (i - training_cells(1) - guard_cells(1)):(i + training_cells(1) + guard_cells(1));  %1 to 13
            doppler_window = (j - training_cells(2) - guard_cells(2)):(j + training_cells(2) + guard_cells(2)); %1 to 13

           %% Inner Loops for Noise Level Calculation
            % Calculate noise level from training cells
            for p = range_window
                for q = doppler_window
                        if (abs(i- p) > guard_cells(1) || abs(j - q) > guard_cells(2))
                           Noise_level = Noise_level + abs(integratedData(p, q))^2;
                          
                          Noise_cells_count = Noise_cells_count + 1;
                        end        
                end
            end

           %% Noise Level Averaging and SNR Calculation
            % Calculate average noise level
            Average_noise_level = Noise_level / Noise_cells_count;
            
            % Calculate Signal power of Cell Under Test
             CUT_signal_power = abs(integratedData(i, j))^2;  
              

            % Compute Localized SNR
            Localized_SNR = (CUT_signal_power) / (Average_noise_level+1);

            % Convert SNR from linear scale to dB
            %Localized_SNR_dB = pow2db(Localized_SNR);
             Localized_SNR_dB = 10*(log10(Localized_SNR));
           
             %% Threshold Comparison and Detection  
            if (Localized_SNR_dB > threshold)
                CFAR_output(i, j) = Localized_SNR_dB;
                % disp('Detected target Localized_SNR_dB and Location');
                % disp(Localized_SNR_dB);
                %disp(['i: ', num2str(i), ', j: ', num2str(j)]);
                % disp(['(i,j)= ', num2str(i),',', num2str(j)]);
                    %target.data(target.numDetectedTargets, :) = [range_value, velocity_value,SNR];
                 range_bin = [range_bin; i];
                doppler_bin = [doppler_bin; j];
            end

         end
    end
     %Keep only the target with the highest SNR
    
    % Get the SNR values for all detected targets
    detected_snrs = CFAR_output(sub2ind(size(CFAR_output), range_bin, doppler_bin));

     detected_snrs = detected_snrs(isfinite(detected_snrs));
     
    % Find the index of the highest SNR target
    [~, max_idx] = max(detected_snrs);
    
    % Update range_bin and doppler_bin to contain only the highest SNR target
    range_bin = range_bin(max_idx);
    doppler_bin = doppler_bin(max_idx);
    
    %Reset CFAR_output and keep only the highest SNR target
    CFAR_output = zeros(N/2, L);  % Reset CFAR output
    CFAR_output(range_bin, doppler_bin) = detected_snrs(max_idx);  % Assign highest SNR target to CFAR_output
  end
end



