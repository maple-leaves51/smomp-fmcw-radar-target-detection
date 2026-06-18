clc;                 % 清空命令行窗口
clear ;              % 清除工作区所有变量
close all;           % 关闭所有图形窗口

% ====================== 雷达系统参数配置 ======================
% 该代码用于调频连续波(FMCW)雷达的目标检测与参数估计
% 包含信号生成、采样、2D-CFAR检测、角度估计和稀疏重构等功能

% 定义雷达核心参数结构体
radar_parameters.max_range    = 25;        % 最大不模糊距离 (米)
radar_parameters.max_velocity = 20;        % 最大不模糊速度 (米/秒)
radar_parameters.L            = 128;       % chirp(线性调频脉冲)数量
radar_parameters.N            = 256;       % 每个chirp的采样点数
radar_parameters.B            = 1500e6;    % 扫频带宽 (Hz)
radar_parameters.f_start      = 78e9;      % 载波起始频率 (Hz)，78GHz毫米波雷达
radar_parameters.T            = 50e-6;     % 单个chirp持续时间 (秒)
radar_parameters.TRRI         = 60e-6;     % 线性调频脉冲重复间隔 (秒)
radar_parameters.f_s          = 5e6;       % ADC采样率 (Hz)
radar_parameters.T_s          = 1/radar_parameters.f_s;  % 采样周期 (秒)
radar_parameters.S            = radar_parameters.B/radar_parameters.T;  % 调频斜率 (Hz/s)
c                             = 3e8;       % 光速 (米/秒)

% ====================== 目标参数配置 ======================
k_targets                     = 4;         % 目标数量
% 目标距离 (米) - 可注释/取消注释不同数量的目标配置
% target_ranges                 = [7];                    % 单目标
% target_ranges                 = [7,5];                 % 双目标
% target_ranges                 = [7,5,4];               % 三目标
target_ranges                 = [7,5,4,5];               % 四目标
% target_ranges                 = [7,5,4,5,8];            % 五目标

% 目标速度 (米/秒) - 正负号表示运动方向(远离/靠近雷达)
% target_velocities             = [-10];                 % 单目标
% target_velocities             = [-10,5];               % 双目标
% target_velocities             = [-10,5,7];             % 三目标
target_velocities             = [-10,5,7,-6];           % 四目标
% target_velocities             = [-10,5,7,-6,-4];       % 五目标

% 天线阵列参数
radar_parameters.A            = 8;         % 接收天线数量
radar_parameters.P            = 4 ;        % 传感器数量
target_angles                 = [10,30,55,-90]*(pi/180); % 目标方位角 (弧度)，转换自角度值

% 雷达波长和天线间距计算
radar_parameters.lambda       = c / radar_parameters.f_start;  % 载波波长 (米)
radar_parameters.d            = radar_parameters.lambda/2 ;    % 天线间距 (米)，取半波长以避免栅瓣

% ====================== 回波信号生成 ======================
% 生成多目标、多传感器的ADC采样数据
% Rx    = GenerateMultiple_Target_AdcData_for_cfar_n(radar_parameters, k_targets, target_ranges, target_velocities,target_angles );
Rx    = GenerateMultiple_Target_Multi_Sensor_AdcData(radar_parameters, k_targets, target_ranges, target_velocities,target_angles );
% disp(Rx);  % 可选：显示原始回波数据
SNR_dB=-20;
% ====================== 噪声生成与添加 ======================
Noise = Generate_Noise_Change(radar_parameters,SNR_dB,Rx);  % 生成符合雷达参数的噪声
X = Rx + Noise;                            % 将噪声添加到接收信号中
% disp(X);   % 可选：显示加噪后的信号

% ====================== 信号降采样 ======================
subsampling_rows     = 0.5 ;    % 行方向降采样率 (保留50%)
subsampling_cols     = 0.5 ;    % 列方向降采样率 (保留50%)
mode                 = 1 ;      % 降采样模式：0-均匀降采样 1-随机降采样 2-不降采样
[X_subsampled,A,B]   =  Get_subsampled_ADC_Data(X,subsampling_rows, subsampling_cols,mode);
% disp(size(X_subsampled));  % 可选：显示降采样后数据尺寸

% ====================== 2D-DFT变换 (距离-多普勒处理) ======================
F_n   = (1/sqrt(radar_parameters.N)) * dftmtx(radar_parameters.N);  % 距离维DFT矩阵 (N×N)
F_l   = (1/sqrt(radar_parameters.L)) * dftmtx(radar_parameters.L);  % 多普勒维DFT矩阵 (L×L)
X_2d  = find_2d_dft(X,radar_parameters,F_n ,F_l);                  % 计算2D-DFT得到距离-多普勒谱
% disp(X_2d);  % 可选：显示2D-DFT结果

% ====================== 距离/速度分辨率与网格生成 ======================
[del_R,del_v,v_grid,R_grid] = Get_Resolutions(radar_parameters,c);  % 计算距离分辨率、速度分辨率及网格
% del_R: 距离分辨率 (米)  del_v: 速度分辨率 (米/秒)
% v_grid: 速度网格  R_grid: 距离网格

% ====================== 频率域交换 (仅保留正频率分量) ======================
Z_reconstructed_fft =  Get_frequency_swapping_2d(X_2d ,radar_parameters);  % 提取N/2个DFT系数（正频率）
% disp(Z_reconstructed);  % 可选：显示频率交换后的数据

% ====================== FFT: 积累前 RD 图（单通道） ======================
% Z_reconstructed_fft 是频域交换后的多通道RD数据
Z0 = Z_reconstructed_fft;

% 选一个通道/传感器来可视化（默认第1个天线、第1个传感器）
ant_idx = 1;
p_idx   = 1;

% 兼容不同维度情况
if ndims(Z0) == 2
    RD_pre_fft = abs(Z0);
elseif ndims(Z0) == 3
    % 可能是 N×L×A 或 N×L×P
    RD_pre_fft = abs(Z0(:,:,ant_idx));
else
    % 常见：N×L×A×P
    RD_pre_fft = abs(Z0(:,:,ant_idx,p_idx));
end

% 如果你的 plot_2dft 期望的是幅度图/功率图，这里用 abs 或 abs.^2 你二选一
plot_2dft(RD_pre_fft, sprintf('FFT Pre-Integration (ant=%d,p=%d)', ant_idx, p_idx), v_grid, R_grid);



% ====================== 非相干积累 (提升信噪比) ======================
integratedData_fft = Get_Non_Coherent_Data(Z_reconstructed_fft);  % 对多通道数据进行非相干积累
% size(integratedData)  % 可选：显示积累后数据尺寸

% ====================== 原始距离-多普勒谱绘图 ======================
plot_2dft(integratedData_fft, 'integratedData', v_grid, R_grid);  % 绘制积累后的2D-DFT幅度谱

% ====================== 2D CA-CFAR检测 (恒虚警率检测) ======================
running_mode = 0;                          % 检测模式：0-常规CFAR 1-仅检测最大峰值
training_cells = [2,2 ];                   % 训练单元数量 [距离维, 速度维]
guard_cells = [2, 2];                      % 保护单元数量 [距离维, 速度维]，防止目标能量泄露
threshold = 11;                            % CFAR检测阈值 (dB)
[CFAR_output_fft,range_bin, doppler_bin] = ca_cfar_2d_n(integratedData_fft, training_cells, guard_cells,threshold,radar_parameters,running_mode );

% ====================== 目标距离-多普勒信息提取 ======================
target = Range_Doppler_info_Extraction_n2(CFAR_output_fft,radar_parameters,del_R,del_v,threshold);

% ====================== CFAR检测结果绘图 ======================
% plot_2dft(CFAR_output_fft, 'CFAR_output', v_grid, R_grid);  % 绘制CFAR检测后的距离-多普勒谱

% ====================== 目标角度估计 ======================
estimated_angles =  Get_Angle_estimation_FFT_v1zp(target,radar_parameters,range_bin, doppler_bin,Z_reconstructed_fft,'estimated_angles');

% ====================== 目标完整信息提取与显示 ======================
target_info_Extraction_n(target,estimated_angles);
% 可选：显示真实目标参数作为对比
% disp("True Range ,Velocity and angle of the targets:");
% True_targetTable = table((1:length(target_ranges ))',(target_ranges)' ,(target_velocities)',(target_angles*(180/pi))','VariableNames',{'Target','Range','Velocity','Angle'});
% disp(True_targetTable);

% ====================== 稀疏信号重构 (SOMP算法) ======================
stop_mode = 4;                      % 停止准则模式
epsilon = 1650;                     % 残差阈值
epsilon_diff = 0.1;                 % 残差差值阈值
max_iterations = 7;               % 最大迭代次数
tau = 100;                          % 相关系数阈值
normalized = 0.05;                  % 归一化系数

% 构建重构矩阵
H1 = transpose(B)*(F_l)' ;          % 多普勒维重构矩阵
H2 = (A*(conj(F_n))) ;              % 距离维重构矩阵

% 稀疏正交匹配追踪(SOMP)重构
Z_reconstructed_somp = SMOMP_FMCW_Radar4_mem(X_subsampled, H1, H2, epsilon, radar_parameters,stop_mode,tau,normalized,max_iterations,epsilon_diff);
% 备选：普通OMP算法
 %Z_reconstructed_somp = OMP_FMCW_Radar(X_subsampled, H1, H2,epsilon,max_iterations,radar_parameters);

% ====================== 重构信号后处理 ======================
% 频率域交换（提取正频率分量）
Z_reconstructed_somp =  Get_frequency_swapping_2d(Z_reconstructed_somp,radar_parameters);

% ====================== SOMP: 非相干积累前 RD 图（单通道） ======================
Z0 = Z_reconstructed_somp;

% 选择展示的通道（默认第1个天线、第1个传感器）
ant_idx = 1;
p_idx   = 1;

% 兼容不同维度输出（N×L / N×L×A / N×L×A×P）
if ndims(Z0) == 2
    RD_pre_somp = abs(Z0);
elseif ndims(Z0) == 3
    RD_pre_somp = abs(Z0(:,:,ant_idx));
else
    RD_pre_somp = abs(Z0(:,:,ant_idx,p_idx));
end

% 绘制积累前的 SOMP 距离-多普勒谱
plot_2dft(RD_pre_somp, sprintf('SOMP Pre-Integration (ant=%d,p=%d)', ant_idx, p_idx), v_grid, R_grid);


% 非相干积累
integratedData_somp = Get_Non_Coherent_Data(Z_reconstructed_somp);

% 绘制重构后的距离-多普勒谱
% plot_2dft(integratedData_somp, 'integratedData_reconstructed', v_grid, R_grid);

% ====================== 重构信号的2D CA-CFAR检测 ======================
running_mode = 0;                          % 检测模式：0-常规CFAR 1-仅检测最大峰值
training_cells = [2,2 ];                   % 训练单元数量 [距离维, 速度维]
guard_cells = [2, 2];                      % 保护单元数量 [距离维, 速度维]
threshold = 40;                            % 重构信号的CFAR检测阈值 (dB)
[CFAR_output_somp,range_bin, doppler_bin] = ca_cfar_2d_n(integratedData_somp, training_cells, guard_cells,threshold,radar_parameters,running_mode);

% 提取重构信号的目标距离-多普勒信息
target = Range_Doppler_info_Extraction_n2(CFAR_output_somp,radar_parameters,del_R,del_v,threshold);

% 绘制重构信号CFAR检测结果
plot_2dft(CFAR_output_somp, 'CFAR_output_reconstructed', v_grid, R_grid);

% ====================== 重构信号的目标角度估计 ======================
estimated_angles = Get_Angle_estimation_v3(target, radar_parameters, Z_reconstructed_somp, 'estimated_angles_reconstructed');

% ====================== 重构信号的目标完整信息提取 ======================
target_info_Extraction_n(target,estimated_angles); 

% 可选：显示真实目标参数作为对比
% disp("True Range ,Velocity and angle of the targets:");
% True_targetTable = table((1:length(target_ranges ))',(target_ranges)' ,(target_velocities)',(target_angles*(180/pi))','VariableNames',{'Target','Range','Velocity','Angle'});
% disp(True_targetTable);

% plot_2dft_2D_subplot( ...
%     integratedData_fft, CFAR_output_fft, ...
%     integratedData_somp, CFAR_output_somp, ...
%     v_grid, R_grid);
% 
% plot_2dft_3D_subplot( ...
%     integratedData_fft, CFAR_output_fft, ...
%     integratedData_somp, CFAR_output_somp, ...
%     v_grid, R_grid);
