function Fig_FLiPS_sec1()
rng(7, 'twister');

%% Parameters
motifLengthB    = 80;
motifLengthA    = 150;
numEpisodesA    = 4;
numEpisodesB    = 4;
interpFactor    = 3;
numRepetitions  = 3;
noiseStd        = 0.018;

lineColor       = [0.0000, 0.4470, 0.7410];
boundaryColor   = [1.0000, 0.2500, 0.2500];

% Move all time-series curves downward so that they do not overlap
% the fixed-window arrows.
seriesYOffset   = -0.72;

% Vertical positions of annotations.
windowBarY      = 0.65;
motifLabelY12   = 1.78;
motifLabelY3    = 1.62;

%% Define two clearly distinguishable motif shapes
% v9 is used as the baseline for the layout and plotting.
uA = linspace(0, 1, motifLengthA);
uB = linspace(0, 1, motifLengthB);

% Motif A:
% Three positive peaks, as in the attached example.
% The first and third peaks are high, and the middle peak is lower.
% The motif starts and ends at exactly zero.
motifA = ...
      1.00 * exp(-((uA - 0.22) / 0.055).^2) ...
    + 0.50 * exp(-((uA - 0.50) / 0.085).^2) ...
    + 1.05 * exp(-((uA - 0.78) / 0.055).^2);

% Remove the small endpoint values and set both endpoints exactly to zero.
motifA = removeLinearEndpointTrend(motifA);
motifA([1, end]) = 0;
motifA = motifA / max(abs(motifA));

% Motif B is unchanged from v9.
motifB = ...
    - 0.95 * exp(-((uB - 0.20) / 0.070).^2) ...
    + 0.88 * exp(-((uB - 0.52) / 0.175).^2) ...
    - 0.62 * exp(-((uB - 0.83) / 0.060).^2);

motifB = removeLinearEndpointTrend(motifB);

% Keep the v9 phase alignment for Motif B only.
[~, startB] = min(motifB);
motifB = circshift(motifB, 1 - startB);

% Match the starting height of Motif A to the starting height of Motif B.
% Then scale Motif A around this common starting level so that its maximum
% is approximately equal to the maximum of Motif B.
commonStart = motifB(1);

motifA = motifA + (commonStart - motifA(1));

peakA = max(motifA) - commonStart;
peakB = max(motifB) - commonStart;

if peakA > eps
    motifA = commonStart + (motifA - commonStart) * (peakB / peakA);
end

%% Construct the original series
ampA = [1.00, 0.96, 1.05, 0.99];
ampB = [1.03, 0.97, 1.00, 1.05];

xA = zeros(1, numEpisodesA * motifLengthA);
xB = zeros(1, numEpisodesB * motifLengthB);

for k = 1:numEpisodesA
    idx = (k - 1) * motifLengthA + (1:motifLengthA);

    if k < numEpisodesA
        slowOffset = 0.025 * sin(2*pi*(k - 1)/numEpisodesA);
        xA(idx) = ampA(k) * motifA + slowOffset ...
            + noiseStd * randn(1, motifLengthA);
    else
        % The fourth Motif A looked different from the third because it
        % had a different amplitude, offset, and independent noise.
        % Use the third episode as the fourth episode so that the two
        % recurring motifs have exactly the same visible shape.
        idxPrevious = (k - 2) * motifLengthA + (1:motifLengthA);
        xA(idx) = xA(idxPrevious);
    end
end

for k = 1:numEpisodesB
    idx = (k - 1) * motifLengthB + (1:motifLengthB);
    slowOffset = 0.025 * cos(2*pi*(k - 1)/numEpisodesB);
    xB(idx) = ampB(k) * motifB + slowOffset ...
        + noiseStd * randn(1, motifLengthB);
end

xOriginal = [xA, xB];
nOriginal = numel(xOriginal);

% Exact boundary between Motif A and Motif B:
% xA ends at sample N and xB begins at sample N+1, so the boundary is
% drawn at N+0.5.  Because both motifs now return smoothly to the baseline,
% this numerical boundary also agrees with the visible motif boundary.
cpOriginal = numel(xA) + 0.5;

%% 3x linear interpolation
qOriginal = 1:nOriginal;
qInterp = 1:(1/interpFactor):nOriginal;
xInterp = interp1(qOriginal, xOriginal, qInterp, 'linear');
nInterp = numel(xInterp);

% Map the same physical boundary to the interpolated sample axis.
cpInterp = 1 + interpFactor * (cpOriginal - 1);

%% Threefold repetition
xRepeated = repmat(xOriginal, 1, numRepetitions);
nRepeated = numel(xRepeated);

% Motif A -> Motif B boundary inside each repeated copy.
cpRepeatedMotif = zeros(1, numRepetitions);
for r = 0:(numRepetitions - 1)
    cpRepeatedMotif(r + 1) = r * nOriginal + cpOriginal;
end

% Boundaries between repeated copies.
cpRepeatedCopy = (1:(numRepetitions - 1)) * nOriginal + 0.5;

%% Fixed window selected for the original temporal scale
% Keep the fixed window at the shorter Motif B length.
windowLength = motifLengthB;

% Place the fixed window at the beginning of the second Motif A episode.
% Because Motif A is longer, the fixed window no longer spans one full A.
windowStartOriginal = motifLengthA + 1;
windowEndOriginal   = windowStartOriginal + windowLength - 1;

windowStartInterp = 1 + interpFactor * (windowStartOriginal - 1);
windowEndInterp   = windowStartInterp + windowLength - 1;

%% Plot
fig = figure( ...
    'Color', 'w', ...
    'Units', 'pixels', ...
    'Position', [100, 40, 1500, 1080]);

% Use one blank layout row between panels to increase vertical spacing.
tl = tiledlayout(fig, 11, 1, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

ax1 = nexttile(tl, 1, [3 1]);
plotPanel(ax1, xOriginal, cpOriginal, ...
    lineColor, boundaryColor, seriesYOffset);
title(ax1, '(a) Original', ...
    'FontWeight', 'normal', 'FontSize', 27);

addMotifRegimeLabels(ax1, ...
    [1, numel(xA)], ...
    [numel(xA) + 1, nOriginal], ...
    motifLabelY12, 'Motif A', 'Motif B');

addDoubleHeadedBar(ax1, ...
    windowStartOriginal, windowEndOriginal, ...
    windowBarY, 'fixed window');

ax2 = nexttile(tl, 5, [3 1]);
plotPanel(ax2, xInterp, cpInterp, ...
    lineColor, boundaryColor, seriesYOffset);
title(ax2, '(b) 3\times interpolation', ...
    'FontWeight', 'normal', 'FontSize', 27);

addMotifRegimeLabels(ax2, ...
    [1, cpInterp - 0.5], ...
    [cpInterp + 0.5, nInterp], ...
    motifLabelY12, 'Motif A', 'Motif B');

addDoubleHeadedBar(ax2, ...
    windowStartInterp, windowEndInterp, ...
    windowBarY, 'fixed window');

ax3 = nexttile(tl, 9, [3 1]);
plotPanel(ax3, xRepeated, cpRepeatedMotif, ...
    lineColor, boundaryColor, seriesYOffset);

% Copy boundaries are black dashed lines.
for i = 1:numel(cpRepeatedCopy)
    xline(ax3, cpRepeatedCopy(i), '--', ...
        'Color', [0, 0, 0], ...
        'LineWidth', 1.8, ...
        'HandleVisibility', 'off');
end

title3 = title(ax3, '(c) Threefold repetition', ...
    'FontWeight', 'normal', 'FontSize', 27);
title3.Units = 'normalized';
title3.Position(2) = 1.14;

% Label Motif A and Motif B in each repeated copy.
for r = 0:(numRepetitions - 1)
    offset = r * nOriginal;

    text(ax3, offset + mean([1, numel(xA)]), ...
        motifLabelY3, 'Motif A', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontWeight', 'bold', ...
        'FontSize', 23, ...
        'Color', [0.20, 0.20, 0.20]);

    text(ax3, offset + mean([numel(xA) + 1, nOriginal]), ...
        motifLabelY3, 'Motif B', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontWeight', 'bold', ...
        'FontSize', 23, ...
        'Color', [0.20, 0.20, 0.20]);
end

addDoubleHeadedBar(ax3, ...
    windowStartOriginal, windowEndOriginal, ...
    windowBarY, 'fixed window');

%% Common horizontal scale: displayed length is proportional to sample count
maxSampleCount = max([nOriginal, nInterp, nRepeated]);

xlim(ax1, [1, maxSampleCount]);
xlim(ax2, [1, maxSampleCount]);
xlim(ax3, [1, maxSampleCount]);

linkaxes([ax1, ax2, ax3], 'y');
ylim(ax1, [-2.15, 2.10]);

set([ax1, ax2, ax3], ...
    'FontName', 'Arial', ...
    'FontSize', 23, ...
    'Box', 'off', ...
    'XColor', 'none', ...
    'YColor', 'none', ...
    'XTick', [], ...
    'YTick', []);

xlabel(ax1, '');
xlabel(ax2, '');
xlabel(ax3, '');
ylabel(ax1, '');
ylabel(ax2, '');
ylabel(ax3, '');

end

function y = removeLinearEndpointTrend(y)
% Force both endpoints onto the same baseline before phase alignment.
trend = linspace(y(1), y(end), numel(y));
y = y - trend;
end


function plotPanel(ax, x, changePoints, ...
    lineColor, boundaryColor, seriesYOffset)

plot(ax, 1:numel(x), x + seriesYOffset, ...
    'Color', lineColor, ...
    'LineWidth', 2.0);
hold(ax, 'on');

for i = 1:numel(changePoints)
    xline(ax, changePoints(i), '--', ...
        'Color', boundaryColor, ...
        'LineWidth', 1.8, ...
        'HandleVisibility', 'off');
end

end


function addMotifRegimeLabels(ax, rangeA, rangeB, ...
    yText, labelA, labelB)

text(ax, mean(rangeA), yText, labelA, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'FontWeight', 'bold', ...
    'FontSize', 23, ...
    'Color', [0.20, 0.20, 0.20]);

text(ax, mean(rangeB), yText, labelB, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'FontWeight', 'bold', ...
    'FontSize', 23, ...
    'Color', [0.20, 0.20, 0.20]);

end


function addDoubleHeadedBar(ax, x1, x2, y, labelText)

plot(ax, [x1, x2], [y, y], '-k', ...
    'LineWidth', 1.8, ...
    'HandleVisibility', 'off');

plot(ax, x1, y, '<k', ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 9, ...
    'HandleVisibility', 'off');

plot(ax, x2, y, '>k', ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 9, ...
    'HandleVisibility', 'off');

text(ax, mean([x1, x2]), y + 0.24, labelText, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 26, ...
    'FontWeight', 'bold', ...
    'Color', 'k');

end
