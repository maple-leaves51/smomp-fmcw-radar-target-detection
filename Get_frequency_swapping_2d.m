%Access_Swap_frequency Get_frequency_swapping

function Z_reconstructed =  Get_frequency_swapping_2d(X_2d ,radar_parameters)
% Accessing only N/2 DFT coefficients

   Z_reconstructed = X_2d(1:radar_parameters.N/2, :, :,:);

% Define the limits for column swapping
first_half = 1:radar_parameters.L/2;
second_half = (radar_parameters.L/2) + 1:radar_parameters.L;

% Swap columns with defined limits
    for p = 1:radar_parameters.P
         for ant = 1:radar_parameters.A
            Z_reconstructed(:, [first_half, second_half],ant,p) = Z_reconstructed(:, [second_half, first_half],ant,p);
        end
    end

end