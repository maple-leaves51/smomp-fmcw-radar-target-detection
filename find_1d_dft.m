function X_1d = find_1d_dft(peak_index_values,radar_parameters)

% Compute the DFT using the DFT matrix
F_a = (1/sqrt(radar_parameters.A)) * dftmtx(radar_parameters.A); % DFT matrix
% size(F_a)
X_1d =  pagemtimes(F_a , peak_index_values); % The expression for finding the 2D DFT
end
