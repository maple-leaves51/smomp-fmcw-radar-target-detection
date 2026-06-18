function [X_subsampled,A,B]  =  Get_subsampled_ADC_Data(X,subsampling_rows, subsampling_cols,mode)
% GET_SUBSAMPLED_ADC_DATA 对FMCW雷达ADC采样数据进行维度降采样
% 函数功能：
%   根据指定的采样率和模式，对雷达接收的四维ADC数据（距离点×Chirp数×天线数×传感器数）
%   进行行（距离维）和列（Chirp/多普勒维）方向的降采样，并生成对应的采样选择矩阵
%
% 输入参数：
%   X                - 原始ADC数据，维度为[N,L,ant,Sensors]
%                      N: 每个Chirp的采样点数（距离维）
%                      L: Chirp数量（多普勒维）
%                      ant: 接收天线数量
%                      Sensors: 传感器数量
%   subsampling_rows - 行方向（距离维）降采样率（0~1），例如0.5表示保留50%的行
%   subsampling_cols - 列方向（多普勒维）降采样率（0~1），例如0.5表示保留50%的列
%   mode             - 降采样模式
%                      0: 均匀降采样（等间隔选取采样点）
%                      1: 随机降采样（随机选取采样点，排序后保持维度顺序）
%                      2: 不降采样（保留全部原始数据）
%
% 输出参数：
%   X_subsampled     - 降采样后的ADC数据，维度为[N1,L1,ant,Sensors]
%                      N1: 降采样后距离维点数，L1: 降采样后Chirp数
%   A                - 行方向采样选择矩阵（N1×N），二进制矩阵，1表示选中的行
%   B                - 列方向采样选择矩阵（L×L1），二进制矩阵，1表示选中的列

% 获取原始数据的维度信息
[N,L,ant,Sensors] = size(X) ;
% disp("before subsampling");  % 调试用：显示降采样前数据维度
% disp(size(X) );

% 提取行、列降采样率
r =  subsampling_rows  ;  % 行（距离维）降采样率
c = subsampling_cols  ;  % 列（多普勒维）降采样率

% 计算降采样后的目标维度
N1 = round( r * N);  % 行方向降采样后的点数（距离维）
L1 = round( c * L);  % 列方向降采样后的点数（多普勒维）

% ---------------------- 按模式生成采样索引 ----------------------
if (mode == 0)
    % 模式0：均匀降采样（等间隔选取索引）
    % linspace生成1~N之间等间隔的N1个点，round取整保证索引为整数
    row_indices = round(linspace(1, N, N1));  % 距离维采样行索引
    col_indices = round(linspace(1, L, L1));  % 多普勒维采样列索引
    % row_indices  % 调试用：显示选中的行索引
    % col_indices  % 调试用：显示选中的列索引

elseif (mode == 1)
    % 模式1：随机降采样（随机选取索引后排序）
    row_indices = randperm(N, N1);  % 从N个行中随机选N1个
    row_indices = sort(row_indices);% 排序以保持原始维度顺序
    col_indices = randperm(L, L1);  % 从L个列中随机选L1个
    col_indices = sort(col_indices) ;% 排序以保持原始维度顺序
    % row_indices  % 调试用：显示选中的行索引
    % col_indices  % 调试用：显示选中的列索引

elseif (mode == 2)
    % 模式2：不降采样（保留全部索引）
    row_indices = round(linspace(1, N, N));  % 选取所有行
    col_indices = round(linspace(1, L, L));  % 选取所有列
    % row_indices  % 调试用：显示选中的行索引
    % col_indices  % 调试用：显示选中的列索引

end

% row_indices  % 调试用：显示最终行索引
% col_indices  % 调试用：显示最终列索引

% ---------------------- 构建行采样选择矩阵A ----------------------
% A矩阵：N1×N的二进制矩阵，仅选中的行索引位置为1
A = zeros(N1, N);
for i = 1:N1
    A(i, row_indices(i)) = 1;  % 第i行对应选中的row_indices(i)列置1
end

% ---------------------- 构建列采样选择矩阵B ----------------------
% B矩阵：L×L1的二进制矩阵，仅选中的列索引位置为1
B = zeros(L, L1);
for i = 1:L1
    B(col_indices(i), i) = 1;  % 第col_indices(i)行对应第i列置1
end

% ---------------------- 对每个天线/传感器的数据降采样 ----------------------
% 核心操作：X_subsampled = A * X * B（矩阵乘法实现采样）
% 遍历所有传感器和天线，逐页（pagemtimes）进行矩阵乘法
for p = 1:Sensors          % 遍历每个传感器
    for i=1:ant            % 遍历每个接收天线
        % pagemtimes：页矩阵乘法，避免维度展开，适配多维数组
        X_subsampled(:,:,i,p) = pagemtimes(pagemtimes(A, X(:,:,i,p)), B);
        
        % disp("X_subsampled = A * X * B;")  % 调试用：提示当前计算
        % disp(X_subsampled);               % 调试用：显示降采样后数据
    end
end

end

