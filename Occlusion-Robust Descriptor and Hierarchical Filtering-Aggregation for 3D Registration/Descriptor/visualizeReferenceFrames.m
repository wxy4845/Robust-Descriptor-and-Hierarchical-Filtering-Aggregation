function visualizeReferenceFrames(T_src, T_tgt)
    % 可视化源和目标参考帧


    % 绘制源参考帧（红色）
    drawCoordinateFrame(T_src, 0.05);
    text(double(T_src(1,4)), double(T_src(2,4)), double(T_src(3,4)), 'Source', 'Color', 'r', 'FontSize', 10);



    % 绘制目标参考帧（蓝色）
    drawCoordinateFrame(T_tgt, 0.05);
    text(double(T_tgt(1,4)), double(T_tgt(2,4)), double(T_tgt(3,4)), 'Target', 'Color', 'b', 'FontSize', 10);

    legend({'X', 'Y', 'Z'});
    view(3);
end

function drawCoordinateFrame(T, scale)
    % 从变换矩阵中提取坐标轴方向和位置
    origin = T(1:3,4);
    x_axis = T(1:3,1) * scale;
    y_axis = T(1:3,2) * scale;
    z_axis = T(1:3,3) * scale;

    quiver3(origin(1), origin(2), origin(3), x_axis(1), x_axis(2), x_axis(3), ...
        'Color', 'r', 'LineWidth', 2, 'MaxHeadSize', 1);
    quiver3(origin(1), origin(2), origin(3), y_axis(1), y_axis(2), y_axis(3), ...
        'Color', 'g', 'LineWidth', 2, 'LineStyle', '--', 'MaxHeadSize', 1);
    quiver3(origin(1), origin(2), origin(3), z_axis(1), z_axis(2), z_axis(3), ...
        'Color', 'b', 'LineWidth', 2, 'LineStyle', ':', 'MaxHeadSize', 1);
end
