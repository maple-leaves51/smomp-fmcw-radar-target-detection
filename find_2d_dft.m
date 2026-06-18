function X_2d = find_2d_dft(X,radar_parameters,F_n,F_l)
 
% Initialize array to hold 2D DFT results for each antenna
X_2d = zeros(radar_parameters.N, radar_parameters.L, radar_parameters.A, radar_parameters.P);

    for p = 1 : radar_parameters.P
        for ant = 1:radar_parameters.A
            X_2d(:,:,ant,p) = pagemtimes( pagemtimes(F_n , X(:,:,ant,p)) ,( transpose(F_l) )); % The expression for finding the 2D DFT
        end
    end
end

