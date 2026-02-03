function G = build_graph_from_labels_caueeg(signal_header, kSigma)
    % BUILD_GRAPH_FROM_LABELS_CAUEEG
    % Construct a weighted EEG graph for CAUEEG using 10–20 template coordinates
    % (FieldTrip standard_1020.elc).
    %
    % Inputs
    %   signal_header : channel labels from data file (cellstr or string)
    %   kSigma        : scale factor for Gaussian kernel width
    %                   sigma = kSigma * median(nonzero edge distances)
    %                   (default = 1.0)
    %
    % Outputs (struct G)
    %   G.nodeLabels  : 1x19 canonical EEG labels (CAUEEG order)
    %   G.extractIdx  : indices into signal rows matching nodeLabels
    %   G.W           : 19x19 weighted adjacency matrix
    %   G.L           : 19x19 graph Laplacian
    %   G.XYZ         : 19x3 electrode coordinates (cm)
    
    % -------------------------------------------------------------------------
    % Defaults and input cleaning
    % -------------------------------------------------------------------------
    if nargin < 2
        kSigma = 1.0;
    end
    
    hdr = signal_header;
    if isstring(hdr)
        hdr = cellstr(hdr);
    end
    
    % Remove common suffixes (e.g., "-AVG")
    hdrClean = regexprep(hdr, '-AVG$', '');
    
    % -------------------------------------------------------------------------
    % Canonical CAUEEG channel ordering (19 channels)
    % -------------------------------------------------------------------------
    canon = { ...
        'Fp1','F3','C3','P3','O1', ...
        'Fp2','F4','C4','P4','O2', ...
        'F7','T3','T5','F8','T4','T6', ...
        'Fz','Cz','Pz'};
    
    % Find channel indices in the input header
    [tf, idxInHdr] = ismember(canon, hdrClean);
    if ~all(tf)
        error('Missing channels: %s', strjoin(canon(~tf), ', '));
    end
    
    % -------------------------------------------------------------------------
    % Load FieldTrip 10–20 electrode template
    % -------------------------------------------------------------------------
    ft_defaults;
    ftRoot = fileparts(which('ft_defaults'));
    templFile = fullfile(ftRoot, 'template', 'electrode', 'standard_1020.elc');
    
    elec = ft_read_sens(templFile);
    elec = ft_convert_units(elec, 'cm');  % enforce consistent units
    
    % Clean template labels ("EEG Fp1" -> "Fp1")
    templLabels = strtrim(regexprep(elec.label, '^EEG\s*', ''));
    
    % -------------------------------------------------------------------------
    % Handle old vs new 10–20 naming (T3/T4/T5/T6 vs T7/T8/P7/P8)
    % -------------------------------------------------------------------------
    canonForTemplate = canon;
    
    hasT3 = any(strcmpi(templLabels, 'T3'));
    hasT7 = any(strcmpi(templLabels, 'T7'));
    
    % If template uses new naming, adapt canon labels
    if ~hasT3 && hasT7
        canonForTemplate(strcmpi(canonForTemplate,'T3')) = {'T7'};
        canonForTemplate(strcmpi(canonForTemplate,'T4')) = {'T8'};
        canonForTemplate(strcmpi(canonForTemplate,'T5')) = {'P7'};
        canonForTemplate(strcmpi(canonForTemplate,'T6')) = {'P8'};
    end
    
    % Exact (case-insensitive) label matching
    [tf2, idxTempl] = ismember(lower(canonForTemplate), lower(templLabels));
    if ~all(tf2)
        error('Missing channels in template: %s', ...
              strjoin(canonForTemplate(~tf2), ', '));
    end
    
    % Extract electrode coordinates
    XYZ = elec.elecpos(idxTempl, :);  % 19 x 3
    
    % -------------------------------------------------------------------------
    % Load canonical 10–20 neighbour structure and build adjacency
    % -------------------------------------------------------------------------
    S = load(fullfile(ftRoot, 'template', 'neighbours', 'elec1020_neighb.mat'));
    
    if isfield(S, 'neighbours')
        neighbours = S.neighbours;
    elseif isfield(S, 'neighb')
        neighbours = S.neighb;
    else
        error('Could not find neighbours struct in elec1020_neighb.mat');
    end
    
    % Logical adjacency matrix (19x19)
    A = adjacency_from_ft_neighbours(neighbours, canon);
    
    % -------------------------------------------------------------------------
    % Distance-based weighting on existing edges
    % -------------------------------------------------------------------------
    D = squareform(pdist(XYZ, 'euclidean'));
    
    % Kernel width scaled by median edge distance
    sigma = kSigma * median(D(A > 0));
    
    % Gaussian weighting on canonical adjacency
    W = A .* exp(-(D.^2) / (2 * sigma^2));
    
    % Remove self-loops
    W(1:size(W,1)+1:end) = 0;
    
    % -------------------------------------------------------------------------
    % Graph Laplacian
    % -------------------------------------------------------------------------
    deg = sum(W, 2);
    L = diag(deg) - W;
    
    % -------------------------------------------------------------------------
    % Output struct
    % -------------------------------------------------------------------------
    G.nodeLabels = canon;
    G.extractIdx = idxInHdr;
    G.W          = W;
    G.L          = L;
    G.XYZ        = XYZ;

end

    
function A = adjacency_from_ft_neighbours(neighbours, canon)
    % Convert FieldTrip neighbour struct to adjacency matrix
    % matching the order of `canon`.
    
    n = numel(canon);
    A = false(n, n);
    
    % Map canonical label -> index
    idxCanon = containers.Map(lower(canon), 1:n);
    
    templLabels = lower(string({neighbours.label}));
    usesOld = any(templLabels == "t3");  % Use old template if T3 exists
    
    % Define mapping between old/new conventions
    if usesOld
        canon2templ = @(lbl) lbl;
        templ2canon = @(lbl) lbl;
    else
        old2new = containers.Map({'T3','T4','T5','T6'}, {'T7','T8','P7','P8'});
        new2old = containers.Map({'T7','T8','P7','P8'}, {'T3','T4','T5','T6'});
        canon2templ = @(lbl) map_if_present(old2new, lbl);
        templ2canon = @(lbl) map_if_present(new2old, lbl);
    end
    
    % Build adjacency
    for i = 1:n
        li = canon{i};
        li_templ = canon2templ(li);
    
        idx = find(strcmpi({neighbours.label}, li_templ), 1);
        if isempty(idx)
            continue
        end
    
        nb = neighbours(idx).neighblabel;
        for k = 1:numel(nb)
            lj = templ2canon(nb{k});
            key = lower(lj);
    
            if isKey(idxCanon, key)
                j = idxCanon(key);
                A(i,j) = true;
                A(j,i) = true;
            end
        end
    end
    
    A(1:n+1:end) = false;  % no self-loops
end


function out = map_if_present(mp, lbl)
    % Safe mapping label if key exists in containers.Map
    if isKey(mp, lbl)
        out = mp(lbl);
    else
        out = lbl;
    end
end
