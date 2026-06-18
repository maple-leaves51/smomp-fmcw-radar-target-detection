function target_info_Extraction_n(target,estimated_angles)
 %% Display the number of targets

        if (target.numDetectedTargets>0)
            disp("The number of targets detected are:");
            disp(target.numDetectedTargets);
            disp("Estimated Range ,Velocity and angle of the targets");
            Range = target.data(:, 1);
            Velocity = target.data(:, 2);
            SNR= target.data(:,3);
            %targetTable = table(Range, Velocity,SNR,estimated_angles);
            targetTable = table((1:length( Range))', Range, Velocity, estimated_angles,SNR, 'VariableNames', {'Target', 'Range', 'Velocity','Angle', 'SNR'});
            disp(targetTable);
        else
            disp("No target is detected");
        end

end
        
