function d = chiSquareDistance(x, y)
    % 检查输入向量维度是否一致
    if numel(x) ~= numel(y)
        error('输入向量维度不一致');
    end
    
    % 计算分子和分母
    numerator = (x - y).^2;
    denominator = x + y;
    
    % 避免除以零：若分母为零，对应项设为0
    denominator(denominator == 0) = eps; % 使用极小值代替零
    
    % 计算卡方距离
    d = sum(numerator ./ denominator);
end