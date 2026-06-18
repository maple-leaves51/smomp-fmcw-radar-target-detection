function [p, q] = compute_indices(jl,N)
    % Function to calculate p and q based on j_l and N

    % Case 1: If jl < N
    if jl < N
        p = 1;
        q = jl;

    % Case 2: If jl = nN 
    elseif mod(jl, N) == 0
        n = jl / N;  % Calculate n
        p = n;
        q = N;

    % Case 3: If jl = nN + alpha 
    else
        p = floor(jl / N) + 1;
        q = mod(jl, N);
    end
end
