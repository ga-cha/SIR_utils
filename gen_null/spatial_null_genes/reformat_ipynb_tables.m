% run after gene_brainsmash.ipynb to reformat the null gene matrices into MATLAB tables

n_nulls = 1000;
data_dir = './results/null_gene';

for i = 1:n_nulls
    file_path = fullfile(data_dir, sprintf('null_genes%d.mat', i));
    
    % Load raw matrix and gene names
    S = load(file_path, 'surrogates', 'gene_names');
    
    % Convert to MATLAB table with original gene names preserved
    T_null = array2table(S.surrogates, ...
        'VariableNames', string(S.gene_names), ...
        'VariableNamingRule', 'preserve');
    
    % Save back into the same file (replaces raw arrays with the table)
    save(file_path, 'T_null');
    
    if mod(i, 100) == 0 || i == n_nulls
        fprintf('Converted %d/%d files to MATLAB tables\n', i, n_nulls);
    end
end