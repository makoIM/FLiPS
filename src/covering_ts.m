
function C = covering_ts(annotations, predictions, n_obs)

% Evaluation metrics (ported from Python metrics.py)
% Author: G.J.J. van den Burg
% Copyright (c) 2020 - The Alan Turing Institute
% License: See the LICENSE file.

%COVERING_TS  Compute mean segmentation covering
%   C = covering_ts(annotations, predictions, n_obs)
%
% annotations : containers.Map / struct / 1xK cell
%               (each entry contains 0-based change point indices)
% predictions : numeric vector (0-based indices)
% n_obs      : number of observations (time series length, scalar)
%
% This implements the same logic as Python metrics.py covering

% Example 1: single annotator, n_obs=45
%{
ann = { [10 20] };           % 0-based change points
pred = [10 20];              % predicted CPs
n_obs = 45;                  % time series length
C = covering_ts(ann, pred, n_obs);
%}
% Example 2: multiple annotators, n_obs=60
%{
ann2 = containers.Map({1,2}, { [10 20 40], [9 21 40] });   % annotators
pred2 = [21];                                              % predicted CPs
n_obs = 60;
C2 = covering_ts(ann2, pred2, n_obs);
%}

    % normalize annotations
    Ak_lists = normalize_annotations_(annotations);

    % build partitions
    pX = partition_from_cps_(predictions, n_obs);
    K  = numel(Ak_lists);

    Cs = zeros(1, K);
    for k = 1:K
        Ak = partition_from_cps_(Ak_lists{k}, n_obs);
        Cs(k) = cover_single_(pX, Ak);
    end

    C = mean(Cs);
end

%----------------- helper functions -----------------%

function Tks = normalize_annotations_(annotations)
    if isa(annotations, 'containers.Map')
        ks = annotations.keys;
        Tks = cell(1, numel(ks));
        for i = 1:numel(ks)
            v = annotations(ks{i});
            Tks{i} = double(v(:)).';
        end
    elseif isstruct(annotations)
        f = fieldnames(annotations);
        Tks = cell(1, numel(f));
        for i = 1:numel(f)
            v = annotations.(f{i});
            Tks{i} = double(v(:)).';
        end
    elseif iscell(annotations)
        Tks = cell(1, numel(annotations));
        for i = 1:numel(annotations)
            Tks{i} = double(annotations{i}(:)).';
        end
    else
        error('annotations must be Map/struct/cell.');
    end
end

function parts = partition_from_cps_(locations, n_obs)
    % Partition 0..(n_obs-1) based on change point locations
    T = n_obs;
    locs = unique(double(locations(:)).');
    parts = {};
    current = [];

    cp_idx = 1;
    next_cp = nan;
    if ~isempty(locs), next_cp = locs(1); end

    for i = 0:(T-1)
        if ~isnan(next_cp) && i == next_cp
            if ~isempty(current)
                parts{end+1} = current; %#ok<AGROW>
            end
            current = [];
            cp_idx = cp_idx + 1;
            if cp_idx <= numel(locs)
                next_cp = locs(cp_idx);
            else
                next_cp = nan;
            end
        end
        current(end+1) = i; %#ok<AGROW>
    end
    parts{end+1} = current;
end

function C = cover_single_(Sprime, S)
    % Eq. (8) in Arbelaez (2010)
    T1 = sum(cellfun(@numel, Sprime));
    T2 = sum(cellfun(@numel, S));
    assert(T1 == T2, 'Partitions must cover the same universe size.');

    Csum = 0;
    for a = 1:numel(S)
        R = S{a};
        mx = 0;
        for b = 1:numel(Sprime)
            Rprime = Sprime{b};
            ov = overlap_(R, Rprime);
            if ov > mx, mx = ov; end
        end
        Csum = Csum + numel(R) * mx;
    end
    C = Csum / T1;
end

function v = overlap_(A, B)
    % Jaccard index
    inter = numel(intersect(A, B));
    uni   = numel(union(A, B));
    if uni == 0, v = 0; else, v = inter / uni; end
end
