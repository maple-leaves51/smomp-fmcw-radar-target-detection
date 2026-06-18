% Function adcDataGenerate that simulates the data from the given structue
% radarparamets
function Rx_target = adcDataGenerate_for_Multi_Sensor(radar_parameters, target_range, target_velocity, angle)
    c = 3e8; % Speed of light in m/s
    N = radar_parameters.N;
    L = radar_parameters.L;
    P = radar_parameters.P ;
    T_s = radar_parameters.T_s; % Sampling Period
    f_start = radar_parameters.f_start;
    TRRI = radar_parameters.TRRI;
    S = radar_parameters.S;
    d = radar_parameters.d ; % Antenna spacing in meters
    num_antennas = radar_parameters.A;
    lambda = radar_parameters.lambda;
   

        R = target_range;
        v = target_velocity;
        theta = angle;

     Rx_target = zeros(N, L, num_antennas,P);
    
    % Calculate data for the first antenna
    for Chi_idx = 1:L
        for Sam_idx = 1:N
            t = (Sam_idx - 1) * T_s;
            tau = 2 * (R + v * t + v * TRRI * (Chi_idx - 1)) / c;
            phase_Tx = 2 * pi * f_start * t + pi * S * t^2;
            phase_Rx = 2 * pi * f_start * (t - tau) + pi * S * (t - tau)^2;
            phase_IF = phase_Tx - phase_Rx;
            Rx_target(Sam_idx, Chi_idx, 1,1) = complex(cos(phase_IF), sin(phase_IF));
        end
    end
    
    % Generate data for other antennas by applying phase shifts relative to the first antenna
    for Sensor_idx = 1:radar_parameters.P        
         for ant = 1 :radar_parameters.A
                % Calculate the phase shift for each antenna in each sensor subset
                global_ant_index = (Sensor_idx - 1) * num_antennas + ant; % Global index for antenna (1-32)
                phase_shift = 2 * pi * (global_ant_index - 1) * d * sin(theta) / lambda;
               
                Rx_target(:, :,ant, Sensor_idx) =  Rx_target(:, :, 1,1) * complex(cos(phase_shift),sin(phase_shift)); %complex 
         end
    end

end

