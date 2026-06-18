% Function to generate multi-target ADC data
function Rx = GenerateMultiple_Target_Multi_Sensor_AdcData(radar_parameters, k_targets, target_ranges, target_velocities,target_angles )
    
    N = radar_parameters.N;
    L = radar_parameters.L;
    num_antennas = radar_parameters.A;
    P = radar_parameters.P; 
     % Initialize the received signal
    Rx = zeros(N, L,num_antennas,P);

    for target_idx = 1:k_targets
            R      = target_ranges(target_idx);
            v      = target_velocities(target_idx);
        angle      = target_angles(target_idx); 
        % Generate ADC data for the current target
        Rx_target  = adcDataGenerate_for_Multi_Sensor(radar_parameters, R, v,angle);          
        % Generate random complex weight
        mag         = 0.3 + (1 - 0.3) * rand(); % Magnitude in range (0.3, 1)
        phase     = 2 * pi * rand(); % Phase in range (0, 2*pi)
        complex_weight = mag * exp(1i * phase);
        
        % Multiply the ADC data by the complex weight and sum
        Rx = Rx + complex_weight * Rx_target;
    end        
  end
     
