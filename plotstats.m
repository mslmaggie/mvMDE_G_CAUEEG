function [insetHandle, plotHandles] = plotstats(dataRoot)
    %% ------------------------------------------------------------
    % plotstats
    %   Loads mvMDE/G entropy values (scales 1–15) for HC / Dementia / MCI,
    %   performs ANOVA + pairwise Welch t-tests across scales,
    %   plots group means ± SD (or SEM), and adds an inset zoom.
    %
    % INPUT
    %   dataRoot : root folder containing group subfolders
    %
    % OUTPUT
    %   insetHandle : handle to inset axes (plotting zoomed scale)
    %   plotHandles : handles used for legend creation outside subplots
    %% ------------------------------------------------------------
    
    %% ---------------- Basic definitions ----------------
    groupDirs  = {'normal','dementia','mci'};
    groupNames = {'HC','Dementia','MCI'};
    
    scales   = 1:15;
    nScales  = numel(scales);
    
    % Store entropy per group: {HC, Dementia, MCI}
    res_ent_scale = cell(1,3);
    
    %% ---------------- Load entropy data ----------------
    for g = 1:3
    
        folderData = fullfile(dataRoot, groupDirs{g});
        filesData  = dir(fullfile(folderData, '*.mat'));
        nFiles     = numel(filesData);
    
        % rows = subjects, cols = scales
        groupData = nan(nFiles, nScales);
    
        parfor f = 1:nFiles
            tmp = load(fullfile(folderData, filesData(f).name), 'entropy');
            ent = tmp.entropy.entropy(:)';   % force row vector
    
            if numel(ent) < nScales
                warning('%s skipped (not enough scales)', filesData(f).name);
                continue;
            end
    
            groupData(f,:) = ent(1:nScales);
        end
    
        res_ent_scale{g} = groupData;
        fprintf('%s: %d subjects loaded\n', groupNames{g}, size(groupData,1));
    end
    
    %% ---------------- Statistics containers ----------------
    pairIdx   = [1 2; 1 3; 2 3];   % HC-Dem, HC-MCI, Dem-MCI
    
    ANOVA_F   = nan(nScales,1);
    ANOVA_p   = nan(nScales,1);
    ANOVA_df1 = nan(nScales,1);
    ANOVA_df2 = nan(nScales,1);
    
    pair_MD     = nan(nScales,3);
    pair_SE     = nan(nScales,3);
    pair_praw   = nan(nScales,3);
    pair_pbonf  = nan(nScales,3);
    pair_cohend = nan(nScales,3);
    
    %% ---------------- ANOVA + pairwise tests ----------------
    for ii = 1:nScales
    
        % Extract scale ii for each group
        YH = res_ent_scale{1}(:,ii); YH = YH(~isnan(YH));
        YM = res_ent_scale{2}(:,ii); YM = YM(~isnan(YM));
        YA = res_ent_scale{3}(:,ii); YA = YA(~isnan(YA));
    
        if any([numel(YH), numel(YM), numel(YA)] < 2)
            continue;
        end
    
        %% ----- One-way ANOVA -----
        Yall = [YH; YM; YA];
        Gall = [ ...
            repmat({'HC'},        numel(YH),1); ...
            repmat({'Dementia'},  numel(YM),1); ...
            repmat({'MCI'},       numel(YA),1)];
    
        [p, tbl] = anova1(Yall, Gall, 'off');
    
        ANOVA_p(ii)   = p;
        ANOVA_F(ii)   = tbl{2,5};
        ANOVA_df1(ii) = tbl{2,3};
        ANOVA_df2(ii) = tbl{3,3};
    
        %% ----- Pairwise Welch t-tests -----
        groups = {YH, YM, YA};
    
        for pidx = 1:3
            a = pairIdx(pidx,1);
            b = pairIdx(pidx,2);
    
            Xa = groups{a};
            Xb = groups{b};
    
            ma = mean(Xa); mb = mean(Xb);
            va = var(Xa,0); vb = var(Xb,0);
            na = numel(Xa); nb = numel(Xb);
    
            md = ma - mb;
            SE = sqrt(va/na + vb/nb);
    
            [~, pval] = ttest2(Xa, Xb, 'Vartype','unequal');
    
            sp = sqrt(((na-1)*va + (nb-1)*vb) / (na+nb-2));
            d  = md / sp;
    
            pair_MD(ii,pidx)     = md;
            pair_SE(ii,pidx)     = SE;
            pair_praw(ii,pidx)   = pval;
            pair_pbonf(ii,pidx)  = min(pval*3,1);
            pair_cohend(ii,pidx) = d;
        end
    end
    
    %% ---------------- Save statistics table ----------------
    ANOVA_p_bonf = min(ANOVA_p * nScales,1);
    
    outTbl = table( ...
        scales(:), ANOVA_F, ANOVA_df1, ANOVA_df2, ANOVA_p, ANOVA_p_bonf, ...
        pair_MD(:,1), pair_SE(:,1), pair_praw(:,1), pair_pbonf(:,1), pair_cohend(:,1), ...
        pair_MD(:,2), pair_SE(:,2), pair_praw(:,2), pair_pbonf(:,2), pair_cohend(:,2), ...
        pair_MD(:,3), pair_SE(:,3), pair_praw(:,3), pair_pbonf(:,3), pair_cohend(:,3), ...
        'VariableNames',{ ...
        'Scale','F','DF1','DF2','ANOVA_p','ANOVA_p_bonf', ...
        'MD_HC_Dementia','SE_HC_Dementia','p_HC_Dementia','pbonf_HC_Dementia','d_HC_Dementia', ...
        'MD_HC_MCI','SE_HC_MCI','p_HC_MCI','pbonf_HC_MCI','d_HC_MCI', ...
        'MD_Dementia_MCI','SE_Dementia_MCI','p_Dementia_MCI','pbonf_Dementia_MCI','d_Dementia_MCI'});
    
    writetable(outTbl,'m2c4mvMDE_anova_scales1_15.csv');
    disp('Saved: m2c4mvMDE_anova_scales1_15.csv');
    
    %% ---------------- Compute group means ----------------
    groupMean = nan(nScales,3);
    groupSD   = nan(nScales,3);
    groupN    = nan(nScales,3);
    
    for ii = 1:nScales
        for g = 1:3
            Xi = res_ent_scale{g}(:,ii);
            Xi = Xi(~isnan(Xi));
            groupN(ii,g) = numel(Xi);
            if ~isempty(Xi)
                groupMean(ii,g) = mean(Xi);
                groupSD(ii,g)   = std(Xi,0);
            end
        end
    end
    
    plot_sem = 0;   % 0 = SD, 1 = SEM
    if plot_sem
        groupErr = groupSD ./ sqrt(max(groupN,1));
    else
        groupErr = groupSD;
    end
    
    %% ---------------- Main plot ----------------
    hold on;
    cols = lines(3);
    x = scales(:);
    
    mainHandles = gobjects(3,1);
    sigHandles  = gobjects(2,1);
    
    for g = 1:3
        y   = groupMean(:,g);
        err = groupErr(:,g);
        valid = ~isnan(y);
    
        mainHandles(g) = errorbar(x(valid), y(valid), err(valid), 'o-', ...
            'Color', cols(g,:), ...
            'MarkerFaceColor', cols(g,:), ...
            'LineWidth', 1.6, 'MarkerSize', 5, ...
            'CapSize', 8, ...
            'DisplayName', groupNames{g});
    end
    
    axMain = gca;
    axMain.FontSize = 16;
    xlabel('Scale','FontSize',16);
    ylabel('mvMDE (mean ± SD)','FontSize',16);
    grid on; box on;
    xlim([0 15]); ylim([0.8 1.01]);
    
    %% ---------------- Significance markers ----------------
    p_strict = 0.001;
    p_loose  = 0.01;
    
    sig_001 = find(ANOVA_p_bonf < p_strict);
    sig_01  = find(ANOVA_p_bonf < p_loose & ANOVA_p_bonf >= p_strict);
    
    yTop  = max(groupMean + groupErr, [], 'all', 'omitnan');
    yMark = yTop + 0.04 * range(groupMean(:),'omitnan');
    
    if ~isempty(sig_01)
        sigHandles(1) = scatter(x(sig_01), yMark*ones(size(sig_01)), ...
            70,'o','filled','MarkerEdgeColor','k', ...
            'DisplayName','ANOVA p_{bonf} < 0.01');
    end
    
    if ~isempty(sig_001)
        sigHandles(2) = scatter(x(sig_001), yMark*ones(size(sig_001)), ...
            120,'*','MarkerEdgeColor','r', ...
            'DisplayName','ANOVA p_{bonf} < 0.001');
    end
    
    %% ---------------- Inset zoom ----------------
    fig = gcf;
    set(fig,'CurrentAxes',[]);   % critical for clean inset creation
    
    axInset = axes( ...
        'Parent', fig, ...
        'Position', [axMain.Position(1)+0.1*axMain.Position(3), ...
                     axMain.Position(2)+0.1*axMain.Position(4), ...
                     0.35*axMain.Position(3), ...
                     0.35*axMain.Position(4)], ...
        'FontSize',8,'Box','on');
    
    hold(axInset,'on');
    zoomIdx = x <= 4;
    
    for g = 1:3
        errorbar(axInset, x(zoomIdx), groupMean(zoomIdx,g), ...
            groupErr(zoomIdx,g), 'o-', ...
            'Color', cols(g,:), 'MarkerFaceColor', cols(g,:), ...
            'LineWidth',1.2,'MarkerSize',4);
    end
    
    xlim(axInset,[1 4]);
    ylim(axInset,[0.99 1]);
    title(axInset,'Zoom: Scale 1–4','FontSize',10);
    grid(axInset,'on');
    
    insetHandle = axInset;
    plotHandles = [mainHandles; sigHandles];

end
