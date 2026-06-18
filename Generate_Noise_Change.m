function Noise = Generate_Noise(radar_parameters,SNR_dB,Rx)
% Generate_Noise - 生成与雷达接收信号维度匹配的复高斯白噪声（AWGN）
% Generate_Noise - Generate complex additive white Gaussian noise (AWGN) matching the dimension of radar received signal
%
% 函数功能/Function Function:
%   生成适用于多天线/多传感器FMCW雷达的复高斯白噪声矩阵，噪声功率由预设信噪比（SNR）控制，
%   输出可直接与无噪声接收信号（Rx）叠加，模拟真实雷达ADC的噪声特性。
%   Generate a complex Gaussian white noise matrix for multi-antenna/multi-sensor FMCW radar, 
%   where the noise power is controlled by the preset Signal-to-Noise Ratio (SNR). 
%   The output can be directly added to the noise-free received signal (Rx) to simulate 
%   the noise characteristics of real radar ADC.
%
% 输入参数/Input Parameters:
%   radar_parameters - 雷达参数结构体/Radar parameter structure
%       .N          - 快时间采样点数/Number of fast-time sampling points (per chirp)
%       .L          - 慢时间chirp数/Number of slow-time chirps
%       .A          - 单传感器天线数/Number of antennas per sensor
%       .P          - 传感器数量/Number of sensors
%
% 输出参数/Output Parameters:
%   Noise           - 复高斯白噪声矩阵/Complex AWGN matrix
%                     维度/Dimension: N × L × A × P（快时间×慢时间×天线数×传感器数）
%                     数据类型/Data Type: 复数矩阵/Complex double
%
% 作者注释/Author Notes:
%   复高斯噪声特性：实部和虚部分别服从均值为0、方差相等的高斯分布，总功率为实虚部功率之和
%   Complex Gaussian noise characteristics: Real and imaginary parts follow Gaussian distribution 
%   with mean 0 and equal variance, and total power is the sum of real/imaginary power.

    %% 1. 预设信号功率和信噪比（可根据场景调整）
    %% 1. Preset signal power and SNR (adjustable according to scenarios)
    signal_power =  mean(abs(Rx(:)).^2); % 参考信号功率（归一化处理）/Reference signal power (normalized) [W]
%     SNR_dB = -10;     % 信噪比（dB），负值表示噪声功率大于信号功率
                      % Signal-to-Noise Ratio (dB), negative value means noise power > signal power
    
    %% 2. 将信噪比从分贝（对数域）转换为线性尺度
    %% 2. Convert SNR from decibel (log domain) to linear scale
    % 公式/Formula: SNR_linear = 10^(SNR_dB/10)
    %以 “噪声主导、信号淹没” 的恶劣场景为默认测试条件，最大化暴露后续信号处理算法的短板，
    % 验证算法的抗干扰 / 鲁棒性 —— 这是雷达仿真的核心目标，而非单纯的 “数值选择”。
    SNR_linear = 10^(SNR_dB/10);
    
    %% 3. 计算噪声功率（由信噪比定义推导）
    %% 3. Calculate noise power (derived from SNR definition)
    % 信噪比定义/ SNR definition: SNR_linear = signal_power / noise_power
    % 变形公式/Derived formula: noise_power = signal_power / SNR_linear
    noise_power = signal_power / SNR_linear;
    
    %% 4. 计算高斯噪声的标准差（σ）
    %% 4. Calculate standard deviation (σ) of Gaussian noise
    % 复高斯噪声特性：总功率 = 实部功率 + 虚部功率，且实虚部功率均分
    % Complex Gaussian noise characteristic: Total power = real part power + imaginary part power,
    % and real/imaginary power are equally divided.
    % 高斯分布方差 = 功率（均值为0时），因此单部分方差 = 总噪声功率 / 2
    % Gaussian distribution variance = power (when mean=0), so single part variance = total noise power / 2
    % 标准差 = 方差的平方根/ Standard deviation = sqrt(variance)
    sigma = sqrt(noise_power / 2);
    
    %% 5. 生成复高斯噪声的实部和虚部
    %% 5. Generate real and imaginary parts of complex Gaussian noise
    % randn()：生成均值为0、方差为1的标准高斯随机数
    % randn(): Generate standard Gaussian random numbers with mean 0 and variance 1
    % sigma * randn()：缩放为均值0、方差σ²的高斯分布
    % sigma * randn(): Scale to Gaussian distribution with mean 0 and variance σ²
    % 维度匹配：与雷达接收信号（Rx）完全一致，保证可直接叠加
    % Dimension matching: Exactly match the radar received signal (Rx) to ensure direct superposition
    real_part = sigma * randn(radar_parameters.N, radar_parameters.L, radar_parameters.A, radar_parameters.P);   % 噪声实部/Real part of noise
    imaginary_part = sigma * randn(radar_parameters.N, radar_parameters.L, radar_parameters.A, radar_parameters.P);% 噪声虚部/Imaginary part of noise
    
    %% 6. 组合实部和虚部，生成复噪声矩阵
    %% 6. Combine real and imaginary parts to generate complex noise matrix
    % complex(real, imag)：将实虚部组合为复数（格式：real + 1i*imag）
    % complex(real, imag): Combine real/imaginary parts into complex numbers (format: real + 1i*imag)
    Noise = complex(real_part, imaginary_part);

end
