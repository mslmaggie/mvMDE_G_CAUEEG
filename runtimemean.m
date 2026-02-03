%% ---------------- Load mvMDE(G) computation times ----------------

% Root directory containing subject-level entropy files
dataRoot = 'mvMDEG_graph/mvMDEG_entropy_win90_step45';

% Folder names
groupDirs  = {'normal','dementia','mci'};
groupNames = {'HC','Dementia','MCI'};

% Store computation times for each group
res_comp_time = cell(1, numel(groupDirs));

%% ---------------- Extract computation times ----------------
for g = 1:numel(groupDirs)

    % Path to group folder
    folderPath = fullfile(dataRoot, groupDirs{g});

    % Subject-level entropy files
    files = dir(fullfile(folderPath, '*.mat'));

    % Preallocate computation time vector
    compTime = nan(numel(files), 1);

    % Load computation time from each subject file
    parfor f = 1:numel(files)

        % Load only the entropy struct (memory efficient)
        tmp = load(fullfile(folderPath, files(f).name), 'entropy');

        % Extract computation time (seconds)
        compTime(f) = tmp.entropy.comp_time_s;

        % Optional progress tracker
        % if mod(f,50) == 0
        %     fprintf('  %d / %d\n', f, numel(files));
        % end
    end

    % Store per-group computation times
    res_comp_time{g} = compTime;

    % Compute summary statistics (ignore NaNs)
    mu = mean(compTime, 'omitnan');
    sd = std(compTime,  0, 'omitnan');
    n  = sum(~isnan(compTime));

    % Print group-level results
    fprintf('%s: comp_time_s = %.4f ± %.4f s (N=%d)\n', ...
            groupNames{g}, mu, sd, n);
end

%% ---------------- Combined statistics across all groups ----------------

% Concatenate all subjects from all groups
allCompTime = vertcat(res_comp_time{:});
allCompTime = allCompTime(~isnan(allCompTime));

% Overall statistics
totalMean = mean(allCompTime);
totalStd  = std(allCompTime, 0);
totalN    = numel(allCompTime);

fprintf('TOTAL (all groups): comp_time_s = %.4f ± %.4f s (N=%d)\n', ...
        totalMean, totalStd, totalN);
