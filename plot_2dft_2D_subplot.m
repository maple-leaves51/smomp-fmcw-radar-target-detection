function plot_2dft_2D_subplot( ...
    integratedData_fft, CFAR_output_fft, ...
    integratedData_somp, CFAR_output_somp, ...
    v_grid, R_grid)

    % 创建画布
    figure('Name','距离-速度二维谱对比','Color','w');

    % ====================== 1. 传统 FFT：非相干积累 ======================
    subplot(2,2,1);
    imagesc(v_grid(1,:), R_grid(:,1), abs(integratedData_fft));  % 显示幅度
    axis xy;
    colorbar;
    colormap jet;
    xlabel('速度 v（m/s）');
    ylabel('距离 R（m）');
    title('传统 FFT：非相干积累后的距离-速度谱');

    % ====================== 2. 传统 FFT + CFAR ======================
    subplot(2,2,2);
    imagesc(v_grid(1,:), R_grid(:,1), CFAR_output_fft);          % CFAR 输出
    axis xy;
    colorbar;
    colormap jet;
    xlabel('速度 v（m/s）');
    ylabel('距离 R（m）');
    title('传统 FFT：CA-CFAR 检测结果');

    % ====================== 3. SOMP 重构：非相干积累 ======================
    subplot(2,2,3);
    imagesc(v_grid(1,:), R_grid(:,1), abs(integratedData_somp)); % 显示幅度
    axis xy;
    colorbar;
    colormap jet;
    xlabel('速度 v（m/s）');
    ylabel('距离 R（m）');
    title('SOMP 稀疏重构：非相干积累后的距离-速度谱');

    % ====================== 4. SOMP + CFAR ======================
    subplot(2,2,4);
    imagesc(v_grid(1,:), R_grid(:,1), CFAR_output_somp);        % CFAR 输出
    axis xy;
    colorbar;
    colormap jet;
    xlabel('速度 v（m/s）');
    ylabel('距离 R（m）');
    title('SOMP 稀疏重构：CA-CFAR 检测结果');

end
