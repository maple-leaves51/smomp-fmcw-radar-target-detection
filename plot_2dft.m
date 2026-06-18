function plot_2dft(Data, dataType, v_grid, R_grid)
    % Create figure
    fig = figure('Color', 'w');

    % 3D surface plot
    surf(v_grid, R_grid, abs(Data), 'EdgeColor', 'none');
    shading interp;
    colormap jet;
    grid on;
    box on;

    % View angle
    view(-37.5, 30);

    % ====================== Axis style ======================
    ax = gca;
    set(ax, 'FontSize', 12, 'FontName', 'Times New Roman', 'LineWidth', 1.4);

    xlabel('Velocity (m/s)', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 22);

    yloc = ylabel('Range (m)', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 22);

    zlabel('Magnitude', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 22);

    % ====================== Fine adjustment of ylabel ======================
    R_max = max(R_grid(:));
    R_min = min(R_grid(:));
    R_range = R_max - R_min; %#ok<NASGU>

    pos = get(yloc, 'Position');

    % Slight upward shift in z-direction
    pos(3) = pos(3) + max(abs(Data(:))) * 0.02;

    set(yloc, 'Position', pos);
    set(yloc, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    % ====================== Optional title logic ======================
%     titleStr = 'Range-Doppler 3D Spectrum';
%     if strcmp(dataType, 'CFAR_output')
%         titleStr = 'FFT-Based Range-Doppler 3D Spectrum (CA-CFAR Output)';
%     elseif strcmp(dataType, 'integratedData')
%         titleStr = 'FFT-Based Range-Doppler 3D Spectrum (After Noncoherent Integration)';
%     elseif strcmp(dataType, 'CFAR_output_reconstructed')
%         titleStr = 'SOMP-Based Range-Doppler 3D Spectrum (CA-CFAR Output)';
%     elseif strcmp(dataType, 'integratedData_reconstructed')
%         titleStr = 'SOMP-Based Range-Doppler 3D Spectrum (After Noncoherent Integration)';
%     elseif strcmp(dataType, 'CFAR_output_omp')
%         titleStr = 'OMP-Based Range-Doppler 3D Spectrum (CA-CFAR Output)';
%     elseif strcmp(dataType, 'integratedData_omp')
%         titleStr = 'OMP-Based Range-Doppler 3D Spectrum (After Noncoherent Integration)';
%     end
%
%     title(titleStr, ...
%         'FontName', 'Times New Roman', ...
%         'FontSize', 13, ...
%         'FontWeight', 'bold');

    % ====================== Export high-quality PDF ======================
    set(fig, 'Renderer', 'painters');

    % Sanitize filename
    safe_name = regexprep(dataType, '[() ,]', '_');
    pdf_filename = [safe_name, '_3D_Spectrum.pdf'];

    exportgraphics(fig, pdf_filename, ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'none');

    fprintf('Successfully exported: %s\n', pdf_filename);
end