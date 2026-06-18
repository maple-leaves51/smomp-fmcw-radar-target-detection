function X_1d = Get_frequency_swapping_1d(X_1d,radar_parameters)

% Define the limits for column swapping
first_half_a = 1:radar_parameters.A/2;
second_half_a = (radar_parameters.A/2) + 1:radar_parameters.A;

% Swap the columns to adjust the frequency spectrum
X_1d([first_half_a, second_half_a], :) = X_1d([second_half_a, first_half_a], :);

end