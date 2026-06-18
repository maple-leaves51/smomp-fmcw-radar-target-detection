function [del_R,del_v,v_grid,R_grid] = Get_Resolutions(radar_parameters,c)

% Range Resolution
del_R = (radar_parameters.T * c) / (2 * radar_parameters.B*radar_parameters.T_s*radar_parameters.N);

% Velocity Resolution
del_v = c / (2 * radar_parameters.f_start * radar_parameters.TRRI * radar_parameters.L);

% Range and velocity limits
R_axis = 0:del_R:((radar_parameters.N/2)-1) * del_R;
v_axis = -del_v * (radar_parameters.L/2) : del_v : del_v * ((radar_parameters.L/2) - 1);
[v_grid, R_grid] = meshgrid(v_axis, R_axis);

end