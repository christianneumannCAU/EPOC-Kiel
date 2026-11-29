folder = 'C:\Users\chris\Desktop\EPOC\EPOC-Kiel\01_data\01_individual_data_after_ICA';
files = dir(fullfile(folder, '*.mat'));

ID = strings(numel(files), 1);
n_retained_components = zeros(numel(files), 1);

for i = 1:numel(files)
    S = load(fullfile(folder, files(i).name), ...
        'IC_table', 'rejected_comps');

    % ID aus dem Dateinamen (ohne .mat)
    [~, ID(i)] = fileparts(files(i).name);

    % Anzahl der behaltenen Komponenten
    n_retained_components(i) = sum( ...
        ~ismember(S.IC_table.IC_Number, S.rejected_comps));
end

retained_components_table = table( ...
    ID, n_retained_components, ...
    'VariableNames', {'ID', 'n_retained_components'});

median(retained_components_table.n_retained_components)
min(retained_components_table.n_retained_components)
max(retained_components_table.n_retained_components)