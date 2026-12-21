% Simulate theoretical inter-ROI distance
%
% Gabriella Chan 29/08/23
% gabriella.chan@monash.edu
% Monash University
%
% Additional script to null_ROI_dist.ipynb, using MATLAB's pdist2 function
% Generates pairwise euclidean distance between voxels of ROIs
% the mean is taken into a separate array

n_rois = 66;
workspace_path = '/fs03/kg98/gchan/SIR_SCZ/SIR_simulator/data/workspace_S132.mat';
atlas_path = '/fs03/kg98/gchan/Atlases/Tian/Schaefer_Tian/reordered/Schaefer2018_100Parcels_7Networks_order_Tian_Subcortex_S2_MNI152NLin6Asym_1.5mm_reordered.nii.gz';

%% 1. Load empirical connection lengths (ROIs 1-66)
data = load(workspace_path, 'ifod_l_35');
sconnLen = double(data.ifod_l_35);

% Slice to 66x66 in case ifod_l_35 is stored as 132x132
sconnLen = sconnLen(1:n_rois, 1:n_rois);

% Ensure diagonal (self-connections) is zero
sconnLen(1:n_rois+1:end) = 0;

%% 2. Extract MNI world coordinates (mm) for ROIs 1-66 from NIfTI atlas
atlas_vol = niftiread(atlas_path);
atlas_info = niftiinfo(atlas_path);
T = atlas_info.Transform.T; % 4x4 affine matrix (0-based voxel -> MNI mm)

roi_coords = cell(n_rois, 1);
reverseStr = '';

for roi = 1:n_rois
    [vx, vy, vz] = ind2sub(size(atlas_vol), find(atlas_vol == roi));
    
    if isempty(vx)
        warning('ROI %d has no voxels in the atlas volume.', roi);
        continue;
    end
    
    % Convert 1-based MATLAB indices to 0-based NIfTI indices, then transform to MNI mm
    vox_hom = [vx - 1, vy - 1, vz - 1, ones(numel(vx), 1)];
    mni_coords = vox_hom * T;
    roi_coords{roi} = mni_coords(:, 1:3);

    msg = sprintf('Extracting ROI coordinates: %d/%d\n', roi, n_rois);
    fprintf([reverseStr, msg]);
    reverseStr = repmat(sprintf('\b'), 1, length(msg));
end
fprintf('\n');

%% 3. Compute pairwise mean Euclidean distance (symmetric upper triangle)
sc_euc = zeros(n_rois, n_rois);
reverseStr = '';

for roi1 = 1:n_rois
    for roi2 = (roi1 + 1):n_rois
        dist_arr = pdist2(roi_coords{roi1}, roi_coords{roi2});
        d = mean(dist_arr, 'all');
        
        sc_euc(roi1, roi2) = d;
        sc_euc(roi2, roi1) = d;

        msg = sprintf('Calculating distance between ROI %d and %d\n', roi1, roi2);
        fprintf([reverseStr, msg]);
        reverseStr = repmat(sprintf('\b'), 1, length(msg));
    end
end
fprintf('\n');

%% 4. Linear regression and extrapolation for unconnected pairs
mask = sconnLen > 0;
off_diag = ~eye(n_rois, 'logical');
unconnected_mask = ~mask & off_diag;

% Fit linear model: connection_length = slope * euclidean_dist + intercept
coefficients = polyfit(sc_euc(mask), sconnLen(mask), 1);
fprintf('Regression fit: slope = %.4f, intercept = %.4f\n', coefficients(1), coefficients(2));

% Keep empirical lengths where present; extrapolate missing off-diagonal pairs
sconnLen_sim = sconnLen;
sconnLen_sim(unconnected_mask) = polyval(coefficients, sc_euc(unconnected_mask));

%% 5. Visualisation
figure('Color', 'w');
hold on;
scatter(sc_euc(mask), sconnLen(mask), 18, 'b', 'filled', 'MarkerFaceAlpha', 0.4, 'DisplayName', 'Empirical (Connected)');
scatter(sc_euc(unconnected_mask), sconnLen_sim(unconnected_mask), 18, 'r', 'filled', 'MarkerFaceAlpha', 0.4, 'DisplayName', 'Extrapolated (Unconnected)');

% Plot regression line across the full Euclidean distance range
x_fit = linspace(min(sc_euc(off_diag)), max(sc_euc(off_diag)), 100);
plot(x_fit, polyval(coefficients, x_fit), 'k--', 'LineWidth', 1.5, 'DisplayName', 'Linear Fit');

xlabel('Mean Euclidean Distance (mm)');
ylabel('Connection Length (mm)');
title('Empirical vs. Extrapolated Inter-ROI Connection Lengths (ROIs 1–66)');
legend('Location', 'best');
grid on;
hold off;

%% 6. Save simulated distance matrix to CSV
output_dir = './results';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

output_file = fullfile(output_dir, 'distmat_ifod2.csv');
writematrix(sconnLen_sim, output_file);