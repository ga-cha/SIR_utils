% Load the CSV file
emp_atr = readtable('./results/betas_tiv_unscaled.csv');

% Extract the numeric data (excluding the first column)
% emp_atr = emp_atr(:, 2:end);

% Save the numeric data to a .mat file
save('./results/emp_atr.mat', 'emp_atr');

% Create a new table with the same column names as emp_atr and additional columns
% new_table = cell2table(C, 'VariableNames', [{'risk gene', 'clearance gene'}, emp_atr.Properties.VariableNames]);

% Save the new table to a .mat file
% save('c:/Users/gabri/ga-cha/SIR_utils/emp_atrophy_lme/new_table.mat', 'new_table');