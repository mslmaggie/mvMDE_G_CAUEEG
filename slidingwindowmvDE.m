%% ---------------- Parameters ----------------
clear; clc;

% -------- Data paths --------
base_folder_path = 'output/%s/ICApreprocessed';
folder_names = {'mci','dementia','normal'};

% -------- mvMDE parameters --------
fs = 200;             % sampling rate (Hz)
m  = 2;               % embedding dimension
c  = 4;               % number of classes
L  = 1;               % time delay
maxScale = 15;        % number of multiscale levels

% -------- Segment selection --------
seg_sec     = 4 * 60;             % central segment length (seconds)
seg_samples = seg_sec * fs;

%% -------- Sliding window parameters --------
win_sec  = 4 * 60;                % window length (seconds)
step_sec = win_sec * 0.5;         % step size (50% overlap)

win_samples  = win_sec  * fs;
step_samples = step_sec * fs;

% -------- Output directory --------
entropy_out_dir = sprintf( ...
    "mvMDE/entropy_win%d_step%d", win_sec, step_sec);

if ~exist(entropy_out_dir, 'dir')
    mkdir(entropy_out_dir);
end

%% ---------------- Compute mvMDE per scale ----------------
res_ent_scale = cell(numel(folder_names), 1);   % entropy per group
res_time_sec  = cell(numel(folder_names), 1);   % computation time

for i = 1:numel(folder_names)

    % -------- Load subject files for this group --------
    folder_path = sprintf(base_folder_path, folder_names{i});
    files = dir(fullfile(folder_path, '*.mat'));
    files = files(~[files.isdir]);

    nFiles = numel(files);
    ent_per_scale = nan(nFiles, maxScale);
    time_per_subj = nan(nFiles, 1);

    for j = 1:nFiles

        % -------- Load EEG data --------
        data = load(fullfile(files(j).folder, files(j).name));
        signal = double(data.EEG.data);     % [channels x samples]

        [~, nSamp] = size(signal);

        % -------- Extract central 4-minute segment --------
        if nSamp > seg_samples
            startIdx = floor((nSamp - seg_samples) / 2) + 1;
            endIdx   = startIdx + seg_samples - 1;
            X_seg = signal(:, startIdx:endIdx);
        else
            X_seg = signal;
        end

        % -------- Select EEG channels only --------
        X = X_seg(1:19, :);

        % -------- Channel-wise z-score normalization --------
        X_norm = (X - mean(X,2)) ./ std(X,0,2);

        %% -------- Sliding-window mvMDE --------
        start_inds = 1 : step_samples : (size(X_norm,2) - win_samples + 1);
        nWins = numel(start_inds);

        ent_win = nan(nWins, maxScale);

        tStart = tic;   % start timing

        parfor w = 1:nWins
            idx1 = start_inds(w);
            idx2 = idx1 + win_samples - 1;

            % Windowed signal
            Xw = X_norm(:, idx1:idx2);

            % mvMDE computation
            ent_win(w,:) = mvMDE(Xw, m, c, L, maxScale);
        end

        elapsed_time = toc(tStart);   % stop timing

        % -------- Average entropy across windows --------
        ent_vec = mean(ent_win, 1, 'omitnan');

        ent_per_scale(j,:) = ent_vec;
        time_per_subj(j)   = elapsed_time;

        fprintf('Group %s | Subject %d | Time: %.2f s\n', ...
                folder_names{i}, j, elapsed_time);

        %% -------- Save subject-level results --------
        group_dir = fullfile(entropy_out_dir, folder_names{i});
        if ~exist(group_dir, 'dir')
            mkdir(group_dir);
        end

        subj_name = erase(files(j).name, '.mat');
        out_file = fullfile(group_dir, [subj_name '_mvMDE.mat']);

        entropy.subject      = subj_name;
        entropy.group        = folder_names{i};
        entropy.entropy      = ent_vec;        % mean across windows
        entropy.entropy_win  = ent_win;        % windows x scales
        entropy.scales       = 1:maxScale;
        entropy.fs           = fs;
        entropy.m            = m;
        entropy.c            = c;
        entropy.win_sec      = win_sec;
        entropy.step_sec     = step_sec;
        entropy.comp_time_s  = elapsed_time;

        save(out_file, 'entropy');
    end

    % -------- Store group-level results --------
    res_ent_scale{i} = ent_per_scale;
    res_time_sec{i}  = time_per_subj;
end

%% ---------------- Plot entropy vs scale per group ----------------
scales = 1:maxScale;
colors = lines(numel(folder_names));

figure; hold on;
for i = 1:numel(folder_names)

    ent_mat = res_ent_scale{i};
    mean_ent = mean(ent_mat, 1, 'omitnan');
    std_ent  = std(ent_mat, 0, 1, 'omitnan');

    % Shaded ±1 standard deviation
    fill([scales fliplr(scales)], ...
         [mean_ent + std_ent, fliplr(mean_ent - std_ent)], ...
         colors(i,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    plot(scales, mean_ent, ...
         'Color', colors(i,:), 'LineWidth', 2);
end

xlabel('Scale');
ylabel('mvMDE');
title('Multiscale mvMDE (Window-Averaged)');
legend(folder_names, 'Location', 'best');
grid on;

%% ---------------- Save group-level results ----------------
% results.res_ent_scale  = res_ent_scale;
% results.res_time_sec   = res_time_sec;
% results.mean_per_group = cellfun(@(x) mean(x,1,'omitnan'), ...
%                                   res_ent_scale, 'UniformOutput', false);
% results.std_per_group  = cellfun(@(x) std(x,0,1,'omitnan'), ...
%                                   res_ent_scale, 'UniformOutput', false);
% 
% results.parameters.fs        = fs;
% results.parameters.m         = m;
% results.parameters.c         = c;
% results.parameters.maxScale = maxScale;
% results.parameters.win_sec  = win_sec;
% results.parameters.step_sec = step_sec;
% 
% save('mvMDE_windowed_results.mat', 'results');
