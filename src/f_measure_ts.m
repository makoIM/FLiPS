
function [F, P, R] = f_measure_ts(annotations, predictions, varargin)

% Evaluation metrics (ported from Python metrics.py)
% Author: G.J.J. van den Burg
% Copyright (c) 2020 - The Alan Turing Institute
% License: See the LICENSE file.

%F_MEASURE_TS  Compute F-measure (default F1), Precision, Recall
%   [F] = f_measure_ts(annotations, predictions, 'Margin',5, 'Alpha',0.5)
%   [F,P,R] = f_measure_ts(...)
%
% annotations : containers.Map / struct / 1xK cell
%               (each entry contains 0-based change point indices)
% predictions : numeric vector (0-based indices)
% Name-Value : 'Margin' (default 5), 'Alpha' (default 0.5)
%
% This implements the same logic as Python metrics.py f_measure
% (adds 0 to both annotations and predictions automatically)

% Example 1: single annotator, default margin=5, alpha=0.5
%{
  ann = containers.Map({1}, { [10 20] });   % 0-based change points
  pred = [10 20];                          % predicted CPs
  [F1, P, R] = f_measure_ts(ann, pred);
%}

% Example 2: multiple annotators, custom margin and alpha
%{
  ann2.a = [10 20];       % annotator a
  ann2.b = [11 20];       % annotator b
  pred2  = [10 21];       % predicted CPs
  [Falpha, P2, R2] = f_measure_ts(ann2, pred2, 'Margin', 3, 'Alpha', 0.7);
%}
    % default parameters
    ip = inputParser;
    ip.addParameter('Margin', 5, @(x) isnumeric(x) && isscalar(x));
    ip.addParameter('Alpha',  0.5, @(x) isnumeric(x) && isscalar(x));
    ip.parse(varargin{:});
    margin = ip.Results.Margin;
    alpha  = ip.Results.Alpha;

    % normalize annotations to cell array {1xK}
    Tks = normalize_annotations_(annotations);

    % add 0 to each annotator set
    for k = 1:numel(Tks)
        if ~ismember(0, Tks{k}), Tks{k}(end+1) = 0; end
        Tks{k} = unique(Tks{k});
    end

    % add 0 to predictions
    X = predictions(:).';
    if ~ismember(0, X), X(end+1) = 0; end
    X = unique(X);

    % union of all annotation change points
    Tstar = unique([Tks{:}]);

    % Precision: |TP(T*, X)| / |X|
    TP_all = true_positives_(Tstar, X, margin);
    P = numel(TP_all) / max(1, numel(X));

    % Recall: average over annotators
    K = numel(Tks);
    rec_parts = zeros(1, K);
    for k = 1:K
        TPk = true_positives_(Tks{k}, X, margin);
        rec_parts(k) = numel(TPk) / max(1, numel(Tks{k}));
    end
    R = mean(rec_parts);

    % F_alpha
    denom = alpha*R + (1 - alpha)*P;
    if denom == 0
        F = 0;
    else
        F = (P * R) / denom;
    end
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

function TP = true_positives_(T, X, margin)
    % Prevent double counting: match nearest predicted CP and remove it
    X = unique(X);
    TP = [];
    for tau = T
        if isempty(X), break; end
        diffs = abs(X - tau);
        idx = find(diffs <= margin);
        if isempty(idx), continue; end
        [~, j] = min(diffs(idx));
        xstar = X(idx(j));
        TP(end+1) = tau; %#ok<AGROW>
        X(X == xstar) = [];
    end
    TP = unique(TP);
end
