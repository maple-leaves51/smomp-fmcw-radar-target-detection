function target = Range_Doppler_info_Extraction_n2(CFAR_output, radar_parameters, del_R, del_v, threshold)
    target.numDetectedTargets = 0;
    target.data  = [];
    target.binIdx = [];   % <- 新增：保存 (r_idx, d_idx)

    N = radar_parameters.N;
    L = radar_parameters.L;

    range_bins    = 0:del_R:((N/2)-1)*del_R;
    velocity_bins = -del_v*(L/2) : del_v : del_v*((L/2)-1);

    % 1) 候选点
    candMask = CFAR_output > threshold;
    [ri, dj] = find(candMask);
    if isempty(ri), return; end
    candVal = CFAR_output(sub2ind(size(CFAR_output), ri, dj));

    % 2) 按值排序 + NMS
    [~, order] = sort(candVal, 'descend');

    supR = 1; supD = 1;
    suppressed = false(size(CFAR_output));
    keep_list = [];   % <- 直接保存 “被保留的候选点在 ri/dj 中的索引”

    for k = 1:numel(order)
        idx = order(k);
        r = ri(idx);  d = dj(idx);

        if suppressed(r,d), continue; end
        keep_list(end+1) = idx; %#ok<AGROW>

        r1 = max(1, r-supR); r2 = min(N/2, r+supR);
        d1 = max(1, d-supD); d2 = min(L,   d+supD);
        suppressed(r1:r2, d1:d2) = true;
    end

    % 3) 输出（按 keep_list 的顺序：从强到弱）
    numKeep = numel(keep_list);
    target.numDetectedTargets = numKeep;

    target.data   = zeros(numKeep, 3);
    target.binIdx = zeros(numKeep, 2);

    for t = 1:numKeep
        r = ri(keep_list(t));
        d = dj(keep_list(t));

        SNRdB = CFAR_output(r,d);
        target.data(t,:)   = [range_bins(r), velocity_bins(d), SNRdB];
        target.binIdx(t,:) = [r, d];
    end
end
