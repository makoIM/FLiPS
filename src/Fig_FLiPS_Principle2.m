function Fig_FLiPS_Principle2
clc;

%% Reproducibility
rng(1);

%% Parameters
nEventsHalf = 6;
baseSupport = 90;
gapLength = 14;
noiseStd = 0.012;

lowMagnitude  = 0.55;
highMagnitude = 1.00;

shortDurationScale = 0.65;
longDurationScale  = 1.35;

%% Base motif
u = linspace(0,1,baseSupport);

peak1 = 0.90*exp(-0.5*((u-0.22)/0.055).^2);
peak2 = 0.55*exp(-0.5*((u-0.50)/0.085).^2);
peak3 = 1.00*exp(-0.5*((u-0.78)/0.045).^2);

baseMotif = peak1 + peak2 + peak3;
baseMotif = baseMotif./max(abs(baseMotif));

%% Magnitude-change example
magFirst = repeatedEventsLocal( ...
    baseMotif,nEventsHalf,lowMagnitude,1.0,gapLength);

magSecond = repeatedEventsLocal( ...
    baseMotif,nEventsHalf,highMagnitude,1.0,gapLength);

xMagnitudeClean = [magFirst magSecond];
xMagnitude = addNoiseLocal(xMagnitudeClean,noiseStd);
cpMagnitude = numel(magFirst);

%% Duration-change example
durFirst = repeatedEventsLocal( ...
    baseMotif,nEventsHalf,1.0,shortDurationScale,gapLength);

durSecond = repeatedEventsLocal( ...
    baseMotif,nEventsHalf,1.0,longDurationScale,gapLength);

xDurationClean = [durFirst durSecond];
xDuration = addNoiseLocal(xDurationClean,noiseStd);
cpDuration = numel(durFirst);

%% Figure
fig = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 18 11.0], ...
    'Renderer','painters');

tl = tiledlayout(fig,2,1, ...
    'TileSpacing','loose', ...
    'Padding','compact');

% (a) Magnitude change
ax1 = nexttile(tl,1);
plotPrinciple2PanelLocal( ...
    ax1,xMagnitude,cpMagnitude, ...
    '(a) Amplitude change', ...
    'Amplitude CP (same shape)');

% (b) Duration change
ax2 = nexttile(tl,2);
plotPrinciple2PanelLocal( ...
    ax2,xDuration,cpDuration, ...
    '(b) Duration change', ...
    'Duration CP (same shape)');


end

%% Local functions
function x = repeatedEventsLocal(motif,nEvents,amplitude,supportScale,gapLength)
    newLength = max(5,round(numel(motif)*supportScale));
    event = amplitude*resizeMotifLocal(motif,newLength);
    gap = zeros(1,gapLength);

    x = gap;
    for k = 1:nEvents
        x = [x event gap]; %#ok<AGROW>
    end
end

function y = resizeMotifLocal(x,newLength)
    uOld = linspace(0,1,numel(x));
    uNew = linspace(0,1,newLength);
    y = interp1(uOld,x,uNew,'pchip');
end

function x = addNoiseLocal(x,relativeStd)
    scale = max(abs(x));
    if scale < eps
        scale = 1;
    end
    x = x + relativeStd*scale*randn(size(x));
end

function plotPrinciple2PanelLocal(ax,x,cpLocation,panelTitle,cpLabel)
    plot(ax,1:numel(x),x,'LineWidth',1.25);
    hold(ax,'on');

    xMin = min(x);
    xMax = max(x);
    dataRange = xMax-xMin;

    if dataRange < eps
        dataRange = 1;
    end

    % Reserve space below the signal for the CP label and semantics text.
    yLower = xMin-0.34*dataRange;
    yUpper = xMax+0.08*dataRange;

    xlim(ax,[1 numel(x)]);
    ylim(ax,[yLower yUpper]);

    yline(ax,0,':', ...
        'Color',[0.72 0.72 0.72], ...
        'LineWidth',0.5);

    % Change-point line:
    %   upper end = maximum value of the time series
    %   lower end = one fifth of the data range below the minimum value
    lineTop = xMax;
    lineBottom = xMin-0.20*dataRange;

    line(ax,[cpLocation cpLocation], ...
        [lineBottom lineTop], ...
        'Color',[1 0 0], ...
        'LineStyle','--', ...
        'LineWidth',1.0);

    % Place the CP label below the lower end of the dashed line.
    cpLabelY = lineBottom-0.055*dataRange;

    text(ax,cpLocation,cpLabelY,cpLabel, ...
        'Color',[0 0 0], ...
        'FontSize',11.5, ...
        'FontWeight','normal', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'Interpreter','none', ...
        'Clipping','off');

    title(ax,panelTitle, ...
        'Color',[0 0 0], ...
        'FontSize',12.5, ...
        'FontWeight','bold');

    ax.XTick = [];
    ax.YTick = [];
    ax.Box = 'off';
    ax.XColor = 'none';
    ax.YColor = 'none';
end
