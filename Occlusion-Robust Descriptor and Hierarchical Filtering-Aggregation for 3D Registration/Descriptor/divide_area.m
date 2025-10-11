%误打误撞3σ全部
%{
function [res,edges]= divide_area(data,num,mr)
% 计算均值和标准差

mu = mean(data);
sigma = std(data);

% 计算3σ边界
low_bound = mu - 3*sigma;  % μ-3σ
high_bound = mu + 3*sigma; % μ+3σ

% 构建分区边界（共8个分区）
edge = linspace(low_bound, high_bound, num+1);    %将(μ-3σ,μ+3σ)分成8个区           
edges=[-inf,...
    edge(2:end-1), ...% 取第二个到倒数第二个元素，并将头尾分别并到第一个和最后一个分区
    inf];

% 计算各区间的频数分布
counts = histcounts(data, edges);
res=counts/sum(counts);
end
%}

%3σ+均匀分区（data是先验的所有属性）

function [res, edges] = divide_area(data, num)
    % 检查是否需要均匀分区
    if num == 17
        % 均匀分区设置
        low_bound = 0;
        high_bound = 180;
        edges = linspace(low_bound, high_bound, num+1);
        %edges = [0, edges(2:end-1), 180];  % 保持第一个和最后一个分区开放
    else
        % 原来的3σ分区方法
        mu = mean(data);
        sigma = std(data);
        low_bound = mu - 3*sigma;
        high_bound = mu + 3*sigma;
        edges = linspace(low_bound, high_bound, num+1);
        edges = [-inf, edges(2:end-1), inf];
    end
    
    % 计算各区间的频数分布
    counts = histcounts(data, edges);
    res = counts / size(data, 1);
end


%全部等宽
%{
function [res, edges] = divide_area(data, num,mr)
    % 检查是否需要均匀分区
    
    if num == 13
        % 均匀分区设置
        
        low_bound = 0;
        high_bound = 30*mr;
        edges = linspace(low_bound, high_bound, num+1);
        %edges = [0, edges(2:end-1), 180];  % 保持第一个和最后一个分区开放
    else
        % 原来的3σ分区方法
        low_bound = 0;
        high_bound = 180;
        edges= linspace(low_bound, high_bound, num+1);
    end
    
    % 计算各区间的频数分布
    counts = histcounts(data, edges);
    res = counts / size(data,1);
end

%}

%等频分区
%{
function [res, edges] = divide_area(data, num)
%DIVIDE_AREA Performs equal-frequency binning
%   [res, edges] = divide_area(data, num)
%   data : input 1D array (Nx1 or 1xN)
%   num  : number of bins
%   res  : normalized histogram (1 x num)
%   edges: bin edges (1 x (num+1))

    % Ensure column vector
    data = data(:);
    N = length(data);

    % Sort the data
    sorted_data = sort(data);

    % Preallocate edges
    edges = zeros(1, num + 1);
    edges(1) = min(data);

    % Compute bin edges based on quantiles
    for i = 1:num
        idx = ceil(i * N / num);
        edges(i+1) = sorted_data(min(idx, N)); % handle boundary
    end

    % Handle edge duplication due to identical values (optional fix)
    edges = unique(edges);
    if length(edges) <= num
        warning('Not enough unique bin edges, consider reducing bin number.');
        % fallback: use linspace as backup if too few edges
        edges = linspace(min(data), max(data), num + 1);
    end

    % Compute histogram and normalize
    counts = histcounts(data, edges);
    res = counts / N;
end
%}

%3σ+等频分区
%{
function [res, edges] = divide_area(data, num)
% 检查是否需要等频分区
if num == 17
    data = data(:);
    N = length(data);
    
    % Sort the data
    sorted_data = sort(data);
    
    % Preallocate edges
    edges = zeros(1, num + 1);
    edges(1) = min(data);
    
    % Compute bin edges based on quantiles
    for i = 1:num
        idx = ceil(i * N / num);
        edges(i+1) = sorted_data(min(idx, N)); % handle boundary
    end
    
    % Handle edge duplication due to identical values (optional fix)
    edges = unique(edges);
    if length(edges) <= num
        warning('Not enough unique bin edges, consider reducing bin number.');
        % fallback: use linspace as backup if too few edges
        edges = linspace(min(data), max(data), num + 1);
    end
else
    % 原来的3σ分区方法
    mu = mean(data);
    sigma = std(data);
    low_bound = mu - 3*sigma;
    high_bound = mu + 3*sigma;
    edges = linspace(low_bound, high_bound, num+1);
    edges = [-inf, edges(2:end-1), inf];
end

% 计算各区间的频数分布
counts = histcounts(data, edges);
res = counts / size(data, 1);
%}

% 可视化频数分布
%{
figure;
bar(edges(1:end-1), counts, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', [0 0.3 0.5], 'BarWidth', 0.8);
xlabel('区间边界');
ylabel('频数');
title('数据频数分布');
grid on;

% 可视化相对频率分布
figure;
bar(edges(1:end-1), res, 'FaceColor', [0.8 0.4 0.4], 'EdgeColor', [0.5 0 0], 'BarWidth', 0.8);
xlabel('区间边界');
ylabel('相对频率');
title('数据相对频率分布');
grid on;
end
%}