
function target = Range_Doppler_info_Extraction_n(CFAR_output,radar_parameters,del_R,del_v,threshold)
  % Get the dimensions
    target.numDetectedTargets = 0;
    target.data=[];
   target.binIdx = [];   % <<<<<< 新增：保存 (r_idx, d_idx)
    N = radar_parameters.N;  % Number of range cells
    L = radar_parameters.L;  % Number of doppler cells
    %Range and velocity bins
    range_bins    = 0:del_R:((N/2)-1)* del_R ;
    velocity_bins = -del_v*(L/2) :del_v:del_v*((L/2) - 1);
  
        for i=1:N/2
            for j=1:L
                   if(CFAR_output(i,j) > threshold)
                     target.numDetectedTargets= target.numDetectedTargets+1;
                     SNR=CFAR_output(i,j);
                     range_value = range_bins(i);  % Get the range value for the i-th row
                     velocity_value = velocity_bins(j);  % Get the velocity value for the j-th column
                     target.data(target.numDetectedTargets, :) = [range_value, velocity_value,SNR];
                     target.binIdx(target.numDetectedTargets, :) = [i, j];   % <<<<<< 新增
                  end
             end
        end
end


