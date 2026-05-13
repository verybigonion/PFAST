function S = readHRHorizonTxt(fname)
    lines = readlines(fname);

    % 找到 BODY 起始行
    bodyIdx = find(contains(lines, '#{BODY}'), 1, 'first');
    if isempty(bodyIdx)
        error('未找到 #{BODY}');
    end

    % 解析 header 里的 Horizon 编号（如 Horizon 10/11/12）
    horIdx = find(startsWith(strtrim(lines), 'Horizon'));
    horizonNums = [];
    for i = horIdx'
        % 行格式类似： Horizon 10      0,0,255       3D ...
        tok = regexp(lines(i), 'Horizon\s+(\d+)', 'tokens', 'once');
        if ~isempty(tok)
            horizonNums(end+1) = str2double(tok{1}); %#ok<AGROW>
        end
    end
    horizonNums = unique(horizonNums, 'sorted');

    % 读取 BODY 数值行
    data = [];
    for i = bodyIdx+1:numel(lines)
        line = strtrim(lines(i));
        if line == ""
            continue;
        end
        % 数值行通常以数字开头
        if ~isempty(regexp(line, '^\d', 'once'))
            nums = sscanf(line, '%f')'; % [Trace#, v10, v11, ...]
            if ~isempty(nums)
                data = [data; nums]; %#ok<AGROW>
            end
        end
    end

    if isempty(data)
        error('未解析到任何 BODY 数值行');
    end

    trace = data(:,1);
    Hvals = data(:,2:end); % Ntrace x Nhorizon

    % 组装成结构体，便于你使用
    S.trace = trace;
    S.Hvals = Hvals;
    S.horizonNums = horizonNums;

    % 如果 header 解析到的 horizon 数量与列数不一致，就按列数生成名字
    Nh = size(Hvals,2);
    if numel(horizonNums) ~= Nh
        horizonNums = nan(1,Nh);
        for k = 1:Nh
            horizonNums(k) = k; % fallback：Horizon1, Horizon2...
        end
    end

    % 例如：S.Horizon10 = Hvals(:,1)
    for k = 1:Nh
        hn = horizonNums(k);
        field = sprintf('Horizon%d', hn);
        S.(field) = Hvals(:,k);
    end
end