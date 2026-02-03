%% ===================== Batch EEG Preprocessing ===================== %%
% This script runs the EEG preprocessing pipeline on multiple subject groups.
% Each group folder contains raw EEG .mat files.
% Processed files will be saved to ICApreprocessed/ subfolders within each group.

% Define folder paths for each group
groupFolders = { ...
    "../../../../EMBC/output/dementia", ...
    "../../../../EMBC/output/mci", ...
    "../../../../EMBC/output/normal" ...
};

% Loop through each folder and run the preprocessing pipeline
for i = 1:length(groupFolders)
    folderPath = groupFolders{i};
    fprintf('Starting preprocessing for folder: %s\n', folderPath);
    
    preprocessEEGpipeline(folderPath);
    
    fprintf('Finished preprocessing for folder: %s\n\n', folderPath);
end

fprintf('All groups processed successfully.\n');
