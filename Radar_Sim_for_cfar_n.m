clc;
clear ;
close all;
%It is for FMCW Radars
% Define Radar parameters
radar_parameters.max_range    = 25; % Maximum Unambiguous Range in meters
radar_parameters.max_velocity = 20; % Maximum Velocity in m/s
radar_parameters.L            = 128; % Number of Chirps
radar_parameters.N            = 256; % Number of Samples per Chirp
radar_parameters.B            = 1500e6; % Sweep Bandwidth in Hz
radar_parameters.f_start      = 78e9; % Carrier Frequency in Hz
radar_parameters.T            = 50e-6; % Chirp Duration in seconds
radar_parameters.TRRI         = 60e-6;% Ramp Repetion Interval
radar_parameters.f_s          = 5e6; % ADC Sampling Rate in Hz
radar_parameters.T_s          =1/radar_parameters.f_s;
radar_parameters.S            = radar_parameters.B/radar_parameters.T; % Ramp Slope in Hz/s
                c             = 3e8; % Speed of light in m/s

% Define target parameters
k_targets                     = 4; % Number of targets
% target_ranges                 = [7]; % Ranges for k targets in meters
% target_velocities             = [-10]; % Velocities for k targets in m/s

% target_ranges                 = [7,5]; % Ranges for k targets in meters
% target_velocities             = [-10,5]; % Velocities for k targets in m/s

% target_ranges                 = [7,5,4]; % Ranges for k targets in meters
% target_velocities             = [-10,5,7]; % Velocities for k targets in m/s

target_ranges                 = [7,5,4,5]; % Ranges for k targets in meters
target_velocities             = [-10,5,7,-6]; % Velocities for k targets in m/s

%target_ranges                 = [7,5,4,5,8]; % Ranges for k targets in meters
%target_velocities             = [-10,5,7,-6,-4]; % Velocities for k targets in m/s

radar_parameters.A            = 8; % Number of antennas
radar_parameters.P            = 4 ; %Number of Sensors
target_angles                 = [10,30,55,-90]*(pi/180); % Angle in radians

radar_parameters.lambda       = c / radar_parameters.f_start;
radar_parameters.d            = radar_parameters.lambda/2 ; % Antenna spacing in terms of wavelength


% Call the function GenerateMultiADCdata
% Rx    = GenerateMultiple_Target_AdcData_for_cfar_n(radar_parameters, k_targets, target_ranges, target_velocities,target_angles );
Rx    = GenerateMultiple_Target_Multi_Sensor_AdcData(radar_parameters, k_targets, target_ranges, target_velocities,target_angles );
% disp(Rx);

% Noise Generation

Noise = Generate_Noise(radar_parameters);

% Add noise to the received signals
X = Rx + Noise;

       % disp(X);
% Calling Get_subsampled_ADC_Data function
subsampling_rows     = 0.5 ;
subsampling_cols     = 0.5 ;
         mode     = 1 ; %For unifrom = 0 ,Random = 1 ,No subsampling = 2
[X_subsampled,A,B]   =  Get_subsampled_ADC_Data(X,subsampling_rows, subsampling_cols,mode);
%disp(size(X_subsampled));
% disp(X_subsampled);
% DFT Signal Processing
F_n   = (1/sqrt(radar_parameters.N)) * dftmtx(radar_parameters.N); % DFT matrix with N*N
F_l   = (1/sqrt(radar_parameters.L)) * dftmtx(radar_parameters.L); % DFT matrix with L*L

X_2d  = find_2d_dft(X,radar_parameters,F_n ,F_l); % Calling function
% disp(X_2d);
% Range and Velocity,Grids
[del_R,del_v,v_grid,R_grid] = Get_Resolutions(radar_parameters,c);% Calling function


% Accessing only N/2 DFT coefficients
Z_reconstructed =  Get_frequency_swapping_2d(X_2d ,radar_parameters); % Calling function
% disp(Z_reconstructed);

% Non-Coherent Integration  
% Initialize integratedData with zeros
integratedData =Get_Non_Coherent_Data(Z_reconstructed); % Calling function
% 
% size(integratedData)

% Plot magnitude of integrated 2D DFT
plot_2dft(integratedData, 'integratedData', v_grid, R_grid); % Calling function

% Apply 2D CA-CFAR
running_mode = 0; % 0 for Normal CFAR detection, 1 is  for CFAR for max peak

training_cells = [2,2 ]; % Number of training cells in [range, velocity] dimensions
guard_cells = [2, 2]; % Number of guard cells in [range, velocity] dimensions
threshold = 11;
[CFAR_output,range_bin, doppler_bin] = ca_cfar_2d_n(integratedData, training_cells, guard_cells,threshold,radar_parameters,running_mode );


% Target info Extraction

target = Range_Doppler_info_Extraction_n(CFAR_output,radar_parameters,del_R,del_v,threshold);

% disp(size(CFAR_output));
% Plot magnitude of 2D DFT after CA-CFAR
plot_2dft(CFAR_output, 'CFAR_output', v_grid, R_grid);

% Angle Estimation
estimated_angles =  Get_Angle_estimation(target,radar_parameters,range_bin, doppler_bin,Z_reconstructed,'estimated_angles');

% Target info Extraction

target_info_Extraction_n(target,estimated_angles);
% disp("True Range ,Velocity and angle of the targets:");
% True_targetTable = table((1:length(target_ranges ))',(target_ranges)' ,(target_velocities)',(target_angles*(180/pi))','VariableNames',{'Target','Range','Velocity','Angle'});
% disp(True_targetTable);


% Run OMP to reconstruct the sparse signal(Othonal Match Pursuit)
stop_mode = 4;
  % Tolerance
%epsilon = 0.9981; 
%epsilon = 0.9511; % for residual only
epsilon =1650;
epsilon_diff = 0.1;%Norm of difference of residuals
max_iterations = 200; 
tau = 100; % for correlation based
normalized = 0.94; % for normalized criteria

H1 = transpose(B)*(F_l)' ;
H2 = (A*(conj(F_n))) ;
%Z_reconstructed = OMP_FMCW_Radar(X_subsampled, H1, H2,epsilon, radar_parameters,stop_mode);
Z_reconstructed = SOMP_FMCW_Radar(X_subsampled, H1, H2, epsilon, radar_parameters,stop_mode,tau,normalized,max_iterations,epsilon_diff);

%Z_reconstructed = OMP_FMCW_Radar(X_subsampled,H1,H2,epsilon,max_iterations,radar_parameters);

% Pass the reconstructed matrix to the plot function

%plotRangeVelocity(Z_reconstructed,del_R ,del_v ,mode)

%disp(size(Z_reconstructed));

% Processing 2D DFT reconstruction for each channel to determine the Angle of Arrival
% ************************************************************************************
% Accessing only N/2 DFT coefficients
Z_reconstructed =  Get_frequency_swapping_2d(Z_reconstructed,radar_parameters);

% Non-Coherent Integration  
% Initialize integratedData with zeros
integratedData = Get_Non_Coherent_Data(Z_reconstructed);


% Plot magnitude of integrated 2D DFT
plot_2dft(integratedData, 'integratedData_reconstructed', v_grid, R_grid);


% Apply 2D CA-CFAR
running_mode = 0; % 0 for all targets,1 for max target
training_cells = [2,2 ]; % Number of training cells in [range, velocity] dimensions
guard_cells = [2, 2]; % Number of guard cells in [range, velocity] dimensions
threshold = 50;
[CFAR_output,range_bin, doppler_bin] = ca_cfar_2d_n(integratedData, training_cells, guard_cells,threshold,radar_parameters,running_mode);

% Target info Extraction

target = Range_Doppler_info_Extraction_n(CFAR_output,radar_parameters,del_R,del_v,threshold);

% Plot magnitude of 2D DFT after CA-CFAR
plot_2dft(CFAR_output, 'CFAR_output_reconstructed', v_grid, R_grid);

% Angle Estimation
estimated_angles =  Get_Angle_estimation(target,radar_parameters,range_bin, doppler_bin,Z_reconstructed,'estimated_angles_reconstructed');


% Target info Extraction

target_info_Extraction_n(target,estimated_angles); 
 
% disp("True Range ,Velocity and angle of the targets:");
% True_targetTable = table((1:length(target_ranges ))',(target_ranges)' ,(target_velocities)',(target_angles*(180/pi))','VariableNames',{'Target','Range','Velocity','Angle'});
% disp(True_targetTable);

