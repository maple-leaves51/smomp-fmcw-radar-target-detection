
function integratedData =Get_Non_Coherent_Data(Z_reconstructed)

 [N, L, ~,~] = size(Z_reconstructed);
integratedData = zeros(N, L);

% Sum over the antenna dimension (3rd dimension) and squeeze it to remove singleton dimensions

        for n = 1:N
            for l = 1:L
                % Compute the sum of magnitudes across all antennas and store in integratedData
                integratedData(n, l) = sum(sum(abs(squeeze(Z_reconstructed(n, l, :,:)))));
            end
        end
end