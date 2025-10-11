
function [matches_ini,srcIdx] = descriptorMatching(srcDesp, tarDesp, dis, params)
    % input:
    %   srcDesp/tarDesp: Source/target descriptor matrix (descriptors for each key point in each column)
    %   Dis: Matching method (0=kdtree, 1=Euclidean linear search, 2=chi square linear search)
    %   Params: flann.search parameter (only required when dis=0)
    % output:
    %   matches_ini: Initial matching matrix =>[src_idx, tar_idx]
    
    switch dis
        case 0
            %% Method 0: kdtree search (FLANN)
            [srcIdx, ~] = flann_search(srcDesp, tarDesp, 1, params);
            matches_ini = [srcIdx', (1:length(srcIdx))'];
            
        case 1
            %% Method 1: Euclidean distance linear search
            % Transpose to row vectors (one descriptor per row)
            srcDesp = srcDesp';
            tarDesp = tarDesp';
            % Calculate the distance of the entire matrix and find the nearest neighbor
            distances = pdist2(srcDesp, tarDesp, 'euclidean');
            [~, srcIdx] = min(distances, [], 1);
            matches_ini = [srcIdx', (1:length(srcIdx))'];
            
        case 2
            %% Method 2: Linear search based on chi square distance
            % Transpose to row vector (adapted to chiSquareMatch input)
            [srcIdx, kf_dist] = chiSquareMatch(srcDesp', tarDesp');
            matches_ini = [srcIdx, (1:length(srcIdx))'];
            
        otherwise
            error('The dis parameter is invalid, optional values: 0,1,2');
    end
end


