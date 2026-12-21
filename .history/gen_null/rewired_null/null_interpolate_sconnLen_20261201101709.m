% Simulate theoretical inter-ROI distance
%
% Gabriella Chan 29/08/23
% gabriella.chan@monash.edu
% Monash University
%
% Additional script to null_ROI_dist.ipynb, using MATLAB's pdist2 function
% Generates pairwise euclidean distance between voxels of ROIs
% the mean is taken into a separate array

% Simulate theoretical inter-ROI distance
n_rois = 100;
sconnLen = ifod_len_100;

% Read ROI coordinates into a cell array
roi_coords = cell(n_rois, 1);
reverseStr = '';
for roi = 1:n_rois
    f = sprintf('data/ROI_coordinates_100/ROI%dcoords.csv', roi);
    roi_coords{roi} = readmatrix(f);

    msg = sprintf('Reading %d/%d\n', roi, n_rois); % Fixed: changed 'i' to 'roi'
    fprintf([reverseStr, msg]);
    reverseStr = repmat(sprintf('\b'), 1, length(msg));
end

sc_euc = zeros(n_rois, n_rois);
reverseStr = '';

% Loop over upper triangle only
for roi1 = 1:n_rois
    for roi2 = (roi1 + 1):n_rois
        dist_arr = pdist2(roi_coords{roi1}, roi_coords{roi2});
        d = mean(nonzeros(dist_arr(:)));
        
        sc_euc(roi1, roi2) = d;
        sc_euc(roi2, roi1) = d;

        msg = sprintf('Calculating distance between %d and %d\n', roi1, roi2);
        fprintf([reverseStr, msg]);
        reverseStr = repmat(sprintf('\b'), 1, length(msg));
    end
end

% Mask for empirically connected regions (excludes diagonal)
mask = sconnLen > 0;
off_diag = ~eye(n_rois, 'logical');
unconnected_mask = ~mask & off_diag;

% Fit linear regression on connected pairs
coefficients = polyfit(sc_euc(mask), sconnLen(mask), 1);

% Keep empirical lengths where available; extrapolate unconnected off-diagonal pairs
sconnLen_sim = sconnLen;
sconnLen_sim(unconnected_mask) = polyval(coefficients, sc_euc(unconnected_mask));

% Visualisation
figure;
hold on;
scatter(sc_euc(mask), sconnLen(mask), 'b', 'DisplayName', 'Empirical');
scatter(sc_euc(unconnected_mask), sconnLen_sim(unconnected_mask), 'r', 'DisplayName', 'Extrapolated');
lsline;
xlabel('Euclidean Distance');
ylabel('Connection Length');
legend('Location', 'best');
hold off;