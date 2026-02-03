function preprocessEEGpipeline(folderPath)
% preprocessEEGpipeline: Preprocess all .mat EEG files in a folder
%
% Args:
%   folderPath (string): path to folder containing raw EEG .mat files
%
% Saves:
%   Cleaned EEG structures in folderPath/ICApreprocessed/

%% -------------------- Setup -------------------- %%
% List all .mat files in the folder
files = dir(fullfile(folderPath, '*.mat'));
preprocFolder = fullfile(folderPath, 'ICApreprocessed');

% Create output folder if it doesn't exist
if ~exist(preprocFolder, 'dir')
    mkdir(preprocFolder);
end

%% -------------------- Loop through files -------------------- %%
for f = 1:length(files)
    fprintf('Processing %s (%d/%d)\n', files(f).name, f, length(files));
    
    % Load raw EEG data (expects variable 'signal', channels x time)
    load(fullfile(folderPath, files(f).name));

    %% -------------------- Define labels -------------------- %%
    % Standard 19 EEG channels + 1 EKG
    chanlabelsEEG = {'FP1','F3','C3','P3','O1','FP2','F4','C4','P4','O2', ...
                     'F7','T3','T5','F8','T4','T6','FZ','CZ','PZ'};
    allLabels = [chanlabelsEEG {'EKG'}];
    FS = 200;  % Sampling rate in Hz

    %% -------------------- Import EEG data -------------------- %%
    EEG = pop_importdata('data', signal, 'srate', FS, ...
                         'nbchan', size(signal,1), ...
                         'chanlocs', struct('labels', allLabels));
    EEG.setname = ['CAUEEG_' files(f).name];
    EEG.data = double(EEG.data);  % Ensure double precision
    EEG = eeg_checkset(EEG);

    %% -------------------- Channel setup -------------------- %%
    EEG_chan_idx = 1:19;  % EEG channels
    EKG_chan_idx = 20;    % EKG channel

    % Assign standard 10-20 locations to EEG channels
    EEG = pop_chanedit(EEG, 'lookup', 'standard_1020.elc', 'chanind', EEG_chan_idx);
    % Label EKG channel correctly
    EEG = pop_chanedit(EEG, 'changefield', {EKG_chan_idx 'type' 'ECG'});
    EEG = eeg_checkset(EEG);

    %% -------------------- Filtering -------------------- %%
    EEG = pop_eegfiltnew(EEG, 0.5, 40);  % Bandpass 0.5–40 Hz
    EEG = eeg_checkset(EEG);

    %% -------------------- ASR (Artifact Subspace Reconstruction) cleaning -------------------- %%
    EEG_noECG = pop_select(EEG, 'channel', EEG_chan_idx);  % Remove EKG for ASR
    EEG_noECG = pop_clean_rawdata(EEG_noECG, ...
                                  'BurstCriterion', 5, ...
                                  'WindowCriterion', 'off', ...
                                  'FlatlineCriterion', 'off', ...
                                  'ChannelCriterion', 'off', ...
                                  'LineNoiseCriterion', 'off');  % Clean only bursts
    EEG.data(EEG_chan_idx, :) = EEG_noECG.data;  % Replace cleaned EEG channels
    EEG = eeg_checkset(EEG);

    %% -------------------- Re-reference -------------------- %%
    EEG = pop_reref(EEG, [], 'exclude', EKG_chan_idx);  % Exclude EKG from re-reference
    EEG = eeg_checkset(EEG);

    %% -------------------- ICA -------------------- %%
    % Compute rank of EEG data
    X = double(EEG.data(EEG_chan_idx,:));
    dataRank = rank(X');

    % Run ICA on EEG channels
    EEG = pop_runica(EEG, 'icatype','runica', 'extended', 1, ...
                     'chanind', EEG_chan_idx, 'pca', dataRank);   
    EEG = eeg_checkset(EEG);

    %% -------------------- ICLabel classification -------------------- %%
    EEG = iclabel(EEG);
    P = EEG.etc.ic_classification.ICLabel.classifications;

    % Identify artifact ICs based on ICLabel probabilities
    muscleICs = find(P(:,2) > 0.85);
    eyeICs    = find(P(:,3) > 0.85);
    heartICs  = find(P(:,4) > 0.85);
    lineICs   = find(P(:,5) > 0.85);

    %% -------------------- EKG correlation -------------------- %%
    W = EEG.icaweights * EEG.icasphere;                      
    icaact = W * EEG.data(EEG.icachansind,:);                
    ekg    = EEG.data(EKG_chan_idx,:);

    r = corr(icaact', ekg', 'Rows','complete');              
    ekgCorrICs = find(abs(r) > 0.3);  % ICs correlated with EKG

    %% -------------------- Remove artifact ICs -------------------- %%
    artifact_ICs = unique([muscleICs; eyeICs; lineICs; heartICs; ekgCorrICs]);
    EEG = pop_subcomp(EEG, artifact_ICs, 0);
    EEG = eeg_checkset(EEG);

    %% -------------------- Save preprocessed EEG -------------------- %%
    saveFile = fullfile(preprocFolder, [files(f).name(1:end-4) '_cleaned.mat']);
    save(saveFile, 'EEG', '-v7.3');
    fprintf('Saved cleaned EEG to %s\n', saveFile);
end

fprintf('All files processed and saved to %s\n', preprocFolder);

end
