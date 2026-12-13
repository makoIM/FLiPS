function [theta, isSignal, idxSignal, info] = SpikeletCP_ValleyMag_detectNoiseFloorThreshold(x, opts)
%detectNoiseFloorThreshold
%  Robust noise-floor threshold estimation with a lower bound on theta.
%
%  Extension:
%   - Enforce theta >= opts.minTheta
%
% See previous version for full description.

% -------- defaults --------
if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts,'trimFrac'),       opts.trimFrac = 0.70; end
if ~isfield(opts,'scaleMethod'),    opts.scaleMethod = 'mad'; end
if ~isfield(opts,'k'),              opts.k = 6; end
if ~isfield(opts,'minSignalCount'), opts.minSignalCount = 1; end
if ~isfield(opts,'gateEnabled'),    opts.gateEnabled = true; end
if ~isfield(opts,'gateGamma'),      opts.gateGamma = 1.0; end
if ~isfield(opts,'eps0'),           opts.eps0 = 1e-12; end
if ~isfield(opts,'minTheta'),       opts.minTheta = -Inf; end  % ★ NEW

% -------- sanitize --------
x = x(:);
mask = isfinite(x) & ~isnan(x);
x0 = x(mask);
info = struct();

if isempty(x0)
    theta = NaN; isSignal = false; idxSignal = [];
    info.reason = 'Empty after removing NaN/Inf.';
    return;
end

info.hasNegative = any(x0 < 0);

% -------- trimmed noise candidate set --------
xs = sort(x0);
n = numel(xs);
trimFrac = min(max(opts.trimFrac, 0.1), 0.95);
trimN = max(5, floor(trimFrac * n));
trimN = min(trimN, n);
xNoise = xs(1:trimN);

% -------- robust location/scale --------
m = median(xNoise);
eps0 = opts.eps0;

switch lower(opts.scaleMethod)
    case 'mad'
        s = 1.4826 * median(abs(xNoise - m));
        if s < eps0
            q25 = prctile(xNoise, 25);
            q75 = prctile(xNoise, 75);
            s = (q75 - q25) / 1.349;
        end
    case 'iqr'
        q25 = prctile(xNoise, 25);
        q75 = prctile(xNoise, 75);
        s = (q75 - q25) / 1.349;
        if s < eps0
            s = 1.4826 * median(abs(xNoise - m));
        end
    otherwise
        error('opts.scaleMethod must be ''mad'' or ''iqr''.');
end

% -------- raw threshold --------
theta_raw = m + opts.k * s;

% -------- enforce minimum threshold --------
theta = max(theta_raw, opts.minTheta);
theta_clipped = theta > theta_raw;

% -------- signal candidates --------
idxAll = find(mask);
idxAbove = idxAll(x0 > theta);

isSignal = numel(idxAbove) >= opts.minSignalCount;

% -------- prominence gate --------
gatePass = true;
% i
end
