function [sceneKeypoints,modelKeypoints,idx_totalmatches,dist,R,P,matchDistances]=computeRPC(scene, model, radius, thresholdValues,feature_des_scene,feature_des_model,Rz)
    % computeRPC - 计算描述符匹配的 RPC 曲线
    % scene: Mx3 矩阵，场景点云
    % model: Nx3 矩阵，模型点云
    % radius: 描述符支撑半径
    % thresholdValues: RPC 计算的阈值数组

    % 1. 随机选取 1000 个关键点
    [sceneKeypoints,scene_key_idx] = datasample(scene, 1000, 1, 'Replace', false); % 下采样并返回索引

   % [modelKeypoints,model_key_idx] = datasample(model, 1000, 1, 'Replace', false); % 下采样并返回索引
    model_key_idx=scene_key_idx;
    modelKeypoints=model(model_key_idx,:);
    % 2. 计算 LDASH 特征（可更换为其他描述符）
    sceneDescriptors = feature_des_scene(scene_key_idx,:);
    modelDescriptors = feature_des_model(model_key_idx,:);
   
    % 3. 这里选择kdtree算法，8棵树，64个checks进行最近点索引构建
    [index, search_params] = flann_build_index(sceneDescriptors', struct( ...
        'algorithm', 'kdtree', ...
        'trees', 8, ...
        'checks', 64 ...
    ));
    [idx_totalmatches, dist] = flann_search(index, modelDescriptors', 2, search_params);

    % 4. 计算匹配正确性
    correctMatches = zeros(length(thresholdValues), 1);
    totalMatches = length(modelKeypoints);
    R=zeros(length(thresholdValues), 1);
    P=zeros(length(thresholdValues), 1);
    for t = 1:length(thresholdValues)
        threshold = thresholdValues(t);
        validMatches = dist(1, :) ./ dist(2, :) < threshold;

        % 计算匹配点之间的欧式距离
        matchedScenePoints = sceneKeypoints(idx_totalmatches( 1,validMatches), :);
        matchedModelPoints = modelKeypoints(validMatches', :);
        matchDistances = sqrt(sum((matchedScenePoints*(Rz \ eye(size(Rz))) - matchedModelPoints) .^ 2, 2));

        % 计算正确匹配数
        correctMatches(t) = sum(matchDistances < radius / 2);


        % 5. 计算 RPC 并绘制曲线
        P(t) = correctMatches(t) / totalMatches;%精度
        R(t) = correctMatches(t) / length(matchedModelPoints);%召回率
        
    end   
        figure;
        plot(R,P, '-o', 'LineWidth',2);
        xlabel('召回率');
        ylabel('精度');
        title('RPC Curve for Feature Matching');
        grid on;

AUC_PR = trapz(R, P);

disp(['AUC-PR = ', num2str(AUC_PR)]);

end


