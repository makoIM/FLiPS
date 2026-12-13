function fig = Demo_ControllabilityFigure

    % ---------------------------------------------------------------------
    % Global appearance
    % ---------------------------------------------------------------------
    fig = figure( ...
        'Color', 'w', ...
        'Units', 'pixels', ...
        'Position', [70, 45, 1480, 980], ...
        'Renderer', 'painters');

    fontName = 'Arial';
    blue   = [0.00, 0.45, 0.74];
    orange = [0.85, 0.33, 0.10];
    red    = [0.90, 0.05, 0.05];

    % Compact panel layout.
    panelA = [0.045, 0.750, 0.910, 0.230];
    panelB = [0.070, 0.535, 0.860, 0.190];
    panelC = [0.050, 0.350, 0.900, 0.155];
    panelD = [0.050, 0.177, 0.900, 0.155];
    panelE = [0.050, 0.004, 0.900, 0.155];

    drawPanelA(fig, panelA, fontName, blue);
    drawPanelB(fig, panelB, fontName, orange);

    drawSeriesPanel(fig, panelC, fontName, blue, red, 'amplitude');
    drawSeriesPanel(fig, panelD, fontName, blue, red, 'duration');
    drawSeriesPanel(fig, panelE, fontName, blue, red, 'Complexity');

    drawnow;

    ThirteenMotifFigure(blue);
end

function ThirteenMotifFigure(blue)

    motifs = buildThirteenBaseMotifs();
    assert(numel(motifs) == 13, ...
        'Expected exactly 13 retained motifs, got %d.', numel(motifs));

    t = linspace(0, 1, 1001).';

    figM = figure( ...
        'Color', 'w', ...
        'Units', 'pixels', ...
        'Position', [80, 80, 1650, 980], ...
        'Renderer', 'painters');

    tiledlayout(figM, 3, 5, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    for i = 1:numel(motifs)
        ax = nexttile;
        y = evaluateAscendingPolynomial(motifs(i).coeffAsc, t);
        plot(ax, t, y, 'Color', blue, 'LineWidth', 2.4);
        xlim(ax, [0, 1]);
        ylim(ax, [-0.03, 1.05]);
        xticks(ax, []);
        yticks(ax, [0, 1]);
        ax.FontSize = 15;
        ax.LineWidth = 1.0;
        box(ax, 'off');
        %{
        title(ax, sprintf('%s %d', motifs(i).group, motifs(i).id), ...
            'FontSize', 17, ...
            'FontWeight', 'normal', ...
            'Interpreter', 'none');
        labelStr = makeMotifLabel(motifs, i);
        %}
        labelStr = makeMotifLabel(motifs, i);

        title(ax, labelStr, ...
            'FontSize', 17, ...
            'FontWeight', 'normal', ...
            'Interpreter', 'none');
    end

    % Blank out the two unused tiles in the 3x5 grid.
    for i = numel(motifs)+1 : 15
        ax = nexttile;
        axis(ax, 'off');
    end

    drawnow;

end

function motifs = buildThirteenBaseMotifs()

    [S, B1, B2, M] = getMotifCoefficientSets();
    retained = getRetainedMotifIDs();

    groups = {'Single', 'BiPeak1', 'BiPeak2', 'Multi'};
    sets   = {S, B1, B2, M};

    polyDegree     = 12;      % config.polyDegree in the generator
    highResolution = 1001;    % config.highResolution in the generator
    t = linspace(0, 1, highResolution).';

    template = struct('group', '', 'id', [], 'coeffAsc', []);
    motifs = repmat(template, 0, 1);

    row = 0;
    for g = 1:numel(groups)
        ids = retained.(groups{g});
        for id = ids
            row = row + 1;
            sourceCoeff = sets{g}(id, :);
            sourceWave = evaluateSourcePolynomial(sourceCoeff, t);
            [baseCoeff, ~] = projectToDegree12(sourceWave, t, polyDegree);
            motifs(row).group    = groups{g};
            motifs(row).id       = id;
            motifs(row).coeffAsc = baseCoeff;
        end
    end
end


function retained = getRetainedMotifIDs()

    retained = struct;
    retained.Single  = 1:5;
    retained.BiPeak1 = [2, 4];
    retained.BiPeak2 = [2, 4];
    retained.Multi   = 1:4;
end


function y = evaluateSourcePolynomial(coeffDesc, t)

    firstNonzero = find(abs(coeffDesc) > 1e-14, 1, 'first');
    if isempty(firstNonzero)
        error('Source motif polynomial is identically zero.');
    end

    y = polyval(coeffDesc(firstNonzero:end), t);
    y = y - linspace(y(1), y(end), numel(y)).';
    y = y - min(y);

    if max(y) <= eps
        error('Source motif polynomial is degenerate.');
    end

    y = y/max(y);
    y([1, end]) = 0;
end


function [coeff, fitWave] = projectToDegree12(target, t, degree)
% Fit p(u)=u(1-u)q(u), degree(q)<=degree-2, so p(0)=p(1)=0 exactly.

    B = zeros(numel(t), degree-1);
    for j = 0:(degree-2)
        B(:, j+1) = t.*(1-t).*(t.^j);
    end

    q = B \ target(:);
    coeff = zeros(1, degree+1);

    for j = 0:(degree-2)
        coeff(j+2) = coeff(j+2) + q(j+1);
        coeff(j+3) = coeff(j+3) - q(j+1);
    end

    [coeff, fitWave] = makeAdmissiblePolynomial(coeff, t);
end


function [coeff, y] = makeAdmissiblePolynomial(coeff, t)
% Preserve degree while enforcing nonnegative values and zero endpoints.

    y = evaluateAscendingPolynomial(coeff, t);
    envelope = t.*(1-t);
    interior = envelope > 1e-12;

    lift = max(0, max(-y(interior)./envelope(interior)));
    coeff(2) = coeff(2) + lift;
    coeff(3) = coeff(3) - lift;

    y = evaluateAscendingPolynomial(coeff, t);
    peak = max(y);
    if peak <= eps
        error('Polynomial became degenerate.');
    end

    coeff = coeff/peak;
    y = y/peak;
    y([1, end]) = 0;
end


function y = evaluateAscendingPolynomial(coeff, x)

    y = zeros(size(x));
    for j = 0:(numel(coeff)-1)
        y = y + coeff(j+1)*(x.^j);
    end
end


function [coeffSetSingle, coeffSetBiPeak1, coeffSetBiPeak2, coeffSetMulti] = ...
        getMotifCoefficientSets()
%GETMOTIFCOEFFICIENTSETS Return the 5 + 12 motif coefficient library.
% Coefficients are ordered for polyval: [t^19, t^18, ..., t, 1].
% Copied verbatim from the v5_balanced generator so the shapes match.

coeffSetSingle = [
    2.452154914508563e-09, -590936.5130345147, 5318428.617310512, -21505982.15290002, 51496808.56416266, -80730450.3118521, 85847672.61674801, -60875955.97601746, 25177148.9403007, -1156032.765450192, -5977201.761823087, 4297719.00698493, -1622376.99391013, 361530.7410947107, -40489.23662461506, -594.8994419832887, 797.9392289131886, -90.86270434356518, 5.047928006417834, 0;
    -17648.57207140181, 264728.5810710271, -1853100.06749719, 8030100.292487822, -24090300.87746347, 52998661.93041963, -88331103.21736604, 113568561.2794706, -113568561.2794706, 88331103.21736604, -52998661.93041963, 24090300.87746347, -8030100.292487822, 1853100.06749719, -264728.5810710271, 17648.57207140181, 0, 0, 0, 0;
    17648.5720714608, -70594.28828586709, 105891.4324290446, -70594.28828757966, 17648.57207877815, -2.27438202812713e-05, 5.426677104941777e-05, -0.000101771899256394, 0.0001522238647843181, -0.0001830883217607039, 0.0001776056953850456, -0.0001386945115101714, 8.657928627392182e-05, -4.263295048828346e-05, 1.620041444839351e-05, -4.585218431052312e-06, 9.104347329766581e-07, -1.131939342038428e-07, 6.639740251433427e-09, 0;
    -163186.911702506, 1814702.428800826, -9862906.043121196, 34189248.09622668, -82970833.560709, 146882304.0176727, -193381771.0943529, 190651359.0939534, -140227782.2360684, 75702906.04261695, -28944270.23794426, 7279798.939914467, -1003791.165649047, 25905.93177246305, 8810.135507651717, -592.1243014913341, 111.0233065296251, -13.06156547407355, 0.7256425738300596, 0;
    163186.9144369363, -1285848.915093026, 5103224.311346672, -13958800.70393524, 29013374.22916465, -46294515.09011761, 55921366.74684631, -50508548.80210302, 33811338.46073991, -16656014.56129067, 6056021.058313224, -1710765.951352185, 438429.5124104655, -114322.5258548832, 25193.69923551099, -3591.164939318482, 282.4490690200536, -10.2355165257723, 0.5686397899600451, 0
];

coeffSetBiPeak1 = [
    3579.224475594738, -62376.7295588913, 475489.1786157428, -2224058.638156165, 7229467.858494872, -17350722.86038769, 31809658.57737743, -45442369.39625347, 51122665.57078516, -45442369.39625347, 31809658.57737743, -17350722.86038769, 7229467.858494871, -2224451.648767653, 476668.2104502113, -63555.76139336151, 3972.235087085094, 0, 4.210960469207789e-10, 0;
    -338424.7740688384, 2847289.651435077, -10708141.86600807, 23683642.52143424, -34051091.53134947, 33169384.29972557, -22185215.06787239, 10346083.2035234, -3849037.787180927, 1819876.2118831, -1248420.264586862, 794449.2592825487, -397224.6296412743, 152778.7037081824, -43651.05820233784, 8730.211640467569, -1091.276455058446, 64.19273265049682, -2.774271479211165e-09, 0;
    -191534.3378850162, 1773326.652367887, -7299087.831214297, 17418703.2767056, -26119136.89787993, 24261799.93561164, -11181888.10081669, -2685473.299509719, 7967068.694014104, -5572179.382989309, 1782925.382634199, -7365.703756658269, -215118.4871189699, 80076.00357924144, -12866.22085174999, 672.4131102594529, 87.64199930957743, -10.31082344818712, 0.5728235380034867, 0;
    -17339.58422162054, 222166.7963199732, -1343250.34721478, 5000741.046518738, -12713616.88877721, 23271111.22392628, -31543616.06407142, 32059083.82957447, -24430913.69630814, 13787508.06690857, -5600914.521013938, 1550952.495072122, -262397.1413415889, 20484.78462855057, 0, 0, 0, 0, 1.862645149527029e-09, 0
];

coeffSetBiPeak2 = [
    -18294.78746285154, 278425.5723380331, -1901424.485318663, 8099348.178936493, -24135362.17169048, 53009698.26285715, -88330976.42414923, 113568398.2596204, -113568398.2596204, 88330976.42414923, -52998585.85448954, 24090266.29749525, -8030088.765831748, 1853097.407499634, -264728.2010713763, 17648.54673809175, 0, 0, 0, 0;
    69571.55605102435, -462905.3523835461, 1487892.181139473, -3588363.368692114, 8263351.429617597, -17768493.29268356, 31879964.38104449, -45442325.79221338, 51122616.51624005, -45442325.79221338, 31809628.05454936, -17350706.21157238, 7229460.921488492, -2224449.514304151, 476667.7530651753, -63555.70040869003, 3972.231275543127, 0, 4.168668965576217e-09, 0;
    16743.79107896792, -274551.7855849084, 1823518.502876692, -7213894.689080973, 19447658.95602263, -37934817.91217752, 55147752.76946411, -60530505.65385717, 50171752.89756323, -30982753.79185298, 13782192.52532156, -4092809.187867632, 649770.8960011909, 9168.749652533746, -21015.15490417797, 1383.026779733856, 474.4071849230942, -74.29725690979922, 5.950636705845568, 0;
    -139587.5665503613, 1359022.785355189, -7015097.762632365, 24203306.53032032, -59369227.37630202, 106408993.6975441, -141802722.3334256, 141802722.3334256, -106352041.7500692, 59084467.63892733, -23633787.05557093, 6445578.287882981, -1074263.047980497, 82635.61907542283, 0, 0, 0, 0, 1.490116119384759e-08, 0
];

coeffSetMulti = [
    -86464.66674615258, 679165.0670787519, -2200167.63385641, 3201683.699951326, 697457.083585216, -13058471.89833403, 31179000.21005036, -46750258.79660509, 52217703.78684319, -45796706.8056737, 31835171.96376378, -17335435.65099232, 7223098.187913466, -2222491.750127221, 476248.2321701187, -63499.76428934916, 3968.735268084322, 0, -1.30285116028972e-08, 0;
    -73925.95590901251, 454364.8164570064, -741017.2159514257, -1865100.544673694, 11541987.76984882, -28213840.33850852, 45083063.76466025, -54531476.12377499, 53818975.95913462, -44427566.55351796, 30195127.75778802, -16329986.19938356, 6775873.280154353, -2071828.254083432, 439300.4001186258, -57329.97409982561, 3349.983521990759, 27.42821873509904, 5.590273133293522e-09, 0;
    355969.6756898427, -3663895.622797115, 16915551.93836738, -46295288.47617839, 83460166.64428854, -104174603.276251, 92505659.36919251, -60059604.0354358, 30536760.57050993, -14324437.87593742, 7205572.456431863, -3502675.496602633, 1348665.894806017, -363843.8620425839, 59705.73492477132, -3091.216138903728, -719.8393383933507, 107.4165114205687, -2.142849098163424e-08, 0;
    -227059.7628277186, 2023312.767489957, -7932956.523516905, 17715567.44098577, -23809623.73603391, 16669536.96703467, 3062492.600706242, -23393947.95680614, 33158758.36972402, -30638248.10790091, 21206823.53975436, -11275815.76501891, 4528190.093278884, -1314797.040018583, 253709.2873426094, -26352.45550741047, 245.3816932873822, 164.8996206971497, -1.012156758406491e-08, 0
];
end


% =========================================================================
% Panel (a): representative motifs
% =========================================================================
function drawPanelA(fig, p, fontName, blue)

    addPanelTitle(fig, ...
        [p(1), p(2)+p(4)-0.034, p(3), 0.030], ...
        '(a) Representative Base Motifs', fontName, 18);

    nMotifs = 6;
    gap = 0.025;
    usableW = p(3) - (nMotifs-1)*gap;
    axW = usableW/nMotifs;

    axY = p(2) + 0.012;
    axH = p(4) - 0.060;

    for k = 1:nMotifs
        axX = p(1) + (k-1)*(axW+gap);
        ax = axes(fig, 'Position', [axX, axY, axW, axH]); 

        t = linspace(-1, 1, 240);
        y = representativeMotif(t, k);

        plot(ax, t, y, ...
            'Color', blue, ...
            'LineWidth', 2.7);

        xlim(ax, [-1.08, 1.08]);
        ylim(ax, [-0.08, 1.12]);
        axis(ax, 'off');
    end
end


function y = representativeMotif(t, motifID)

    switch motifID
        case 1
            y = exp(-5.0*t.^2);

        case 2
            y = 1.00*exp(-14*(t+0.42).^2) + ...
                0.42*exp(-5.5*(t-0.02).^2);

        case 3
            y = 0.95*exp(-18*(t+0.42).^2) + ...
                0.70*exp(-20*(t-0.42).^2);

        case 4
            y = 0.56*exp(-25*(t+0.35).^2) + ...
                1.00*exp(-20*(t-0.42).^2);

        case 5
            y = 0.95*exp(-28*(t+0.55).^2) + ...
                0.70*exp(-24*t.^2) + ...
                0.88*exp(-28*(t-0.55).^2);

        otherwise
            y = 0.35*exp(-40*(t+0.66).^2) + ...
                1.00*exp(-22*(t+0.15).^2) + ...
                0.68*exp(-34*(t-0.55).^2);
    end

    y = y - min(y);
    y = y./max(y);
end


% =========================================================================
% Panel (b): event-level shape perturbations
% =========================================================================
function drawPanelB(fig, p, fontName, orange)

    addPanelTitle(fig, ...
        [p(1), p(2)+p(4)-0.032, p(3), 0.028], ...
        '(b) Event-level Shape Perturbations', fontName, 18);

    names = {'Bump', 'Blend', 'Warp'};
    gap = 0.055;
    n = numel(names);
    usableW = p(3) - (n-1)*gap;
    axW = usableW/n;

    axY = p(2) + 0.002;
    axH = p(4) - 0.045;

    for k = 1:n
        axX = p(1) + (k-1)*(axW+gap);
        ax = axes(fig, 'Position', [axX, axY, axW, axH]); 

        t = linspace(-1.2, 1.2, 360);
        base = exp(-2.2*t.^2);
        base = base./max(base);

        switch k
            case 1
                pert = base.*(1 + 0.24*exp(-20*(t+0.35).^2));
                pert = pert./max(pert);

            case 2
                pert = 0.68*base + 0.32*exp(-2.2*(t-0.16).^2);
                pert = pert./max(pert);

            otherwise
                tw = t + 0.20*sin(pi*t/1.2);
                pert = exp(-2.2*tw.^2);
                pert = pert./max(pert);
        end

        plot(ax, t, pert, '-', ...
            'Color', orange, ...
            'LineWidth', 2.8);
        hold(ax, 'on');

        plot(ax, t, base, '--', ...
            'Color', [0.02, 0.02, 0.02], ...
            'LineWidth', 2.15);

        xlim(ax, [-1.23, 1.23]);
        ylim(ax, [-0.52, 1.12]);
        axis(ax, 'off');

        text(ax, 0, -0.31, names{k}, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontName', fontName, ...
            'FontSize', 20, ...
            'FontWeight', 'bold', ...
            'Color', [0.05, 0.05, 0.05], ...
            'Clipping', 'on');
    end
end


% =========================================================================
% Panels (c)-(e): four-block benchmark structure  [ A | A | A' | A' ]
% =========================================================================
function drawSeriesPanel(fig, p, fontName, blue, red, panelType)

    spec = panelSpecification(panelType);

    titlePos = [p(1), p(2)+p(4)-0.030, p(3), 0.028];
    wavePos  = [p(1)+0.008, p(2)+0.005, p(3)-0.016, p(4)-0.040];

    addPanelTitle(fig, titlePos, spec.title, fontName, 17);

    [widthScale, amplitudeScale, shapeFamily, dynamicsLevel, perturbKind] = ...
        makePanelSequences(panelType);

    [xWave, yWave, edges] = synthesizeEventSeries( ...
        widthScale, amplitudeScale, shapeFamily, dynamicsLevel, perturbKind);

    ax = axes(fig, ...
        'Position', wavePos, ...
        'Color', 'none'); 

    plot(ax, xWave, yWave, ...
        'Color', blue, ...
        'LineWidth', 2.15);
    hold(ax, 'on');

    xlim(ax, [edges(1), edges(end)]);

    yMin = min(yWave, [], 'omitnan');
    yMax = max(yWave, [], 'omitnan');
    yRange = max(yMax-yMin, eps);

    % Lower space is reserved exclusively for CP labels.
    yBottom = yMin - 0.68*yRange;
    yTop    = yMax + 0.12*yRange;
    ylim(ax, [yBottom, yTop]);
    axis(ax, 'off');

    cpX = edges(spec.cpEvent+1);

    % Dashed lines do not extend into the text region.
    lineBottom = yMin + 0.02*yRange;
    lineTop    = yMax + 0.08*yRange;
    labelY     = yMin - 0.42*yRange;

    for i = 1:numel(cpX)
        plot(ax, [cpX(i), cpX(i)], [lineBottom, lineTop], '--', ...
            'Color', red, ...
            'LineWidth', 1.7);

        text(ax, cpX(i), labelY, spec.cpText{i}, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontName', fontName, ...
            'FontSize', 19, ...
            'FontWeight', 'bold', ...
            'Color', red, ...
            'Clipping', 'on');
    end
end


function spec = panelSpecification(panelType)

    switch lower(panelType)
        case 'amplitude'
            spec.title = '(c) Shape Mixture + Amplitude';
            spec.cpEvent = [4, 8, 12];
            spec.cpText = { ...
                'Amplitude CP', ...
                'Shape CP', ...
                'Amplitude CP'};

        case 'duration'
            spec.title = '(d) Shape Mixture + Duration';
            spec.cpEvent = [4, 8, 12];
            spec.cpText = { ...
                'Duration CP', ...
                'Shape CP', ...
                'Duration CP'};

        otherwise
            spec.title = '(e) Shape Mixture + Local Complexity';
            spec.cpEvent = [4, 8, 12];
            spec.cpText = { ...
                'Complexity CP', ...
                'Shape CP', ...
                'Complexity CP'};
    end
end


function [widthScale, amplitudeScale, shapeFamily, dynamicsLevel, perturbKind] = ...
    makePanelSequences(panelType)

    n = 16;
    shapeFamily = [ones(1,8), 2*ones(1,8)];   % A x8, A' x8 (change at q2)

    switch lower(panelType)
        case 'amplitude'
            perturbKind = 'warp';

            widthScale = monotoneWidthsInRange(n, 0.75, 1.50);
            amplitudeScale = [ones(1,4), 1.75*ones(1,8), ones(1,4)];

            dynamicsLevel = zeros(1,n);

        case 'duration'
            perturbKind = 'bump';

            % Duration regime: 1.0 -> 1.5 -> 1.5 -> 1.0 plus mild jitter
            % (benchmark: 0.70 -> 1.45, ratio ~2).
            blockMeans = [ones(1,4), 1.5*ones(1,8), ones(1,4)];
            widthScale = jitteredWidths(31, blockMeans, 0.04);

            amplitudeScale = ones(1,n);
            dynamicsLevel = zeros(1,n);

        otherwise
            perturbKind = 'blend';
            widthScale = monotoneWidthsInRange(n, 1.50, 0.75);

            amplitudeScale = ones(1,n);

            dynamicsLevel = [ ...
                0.020*ones(1,4), ...
                0.120*ones(1,8), ...
                0.025*ones(1,4)];
    end
end


function widthScale = jitteredWidths(seed, blockMeans, jitterFraction)

    rng(seed, 'twister');

    j = randn(size(blockMeans));
    j = max(min(j, 1.6), -1.6);

    widthScale = blockMeans .* (1 + jitterFraction*j);
end


function widthScale = monotoneWidthsInRange(n, startWidth, endWidth)
    if n <= 1
        widthScale = startWidth;
    else
        widthScale = linspace(startWidth, endWidth, n);
    end
end


function [xAll, yAll, edges] = synthesizeEventSeries( ...
    widthScale, amplitudeScale, shapeFamily, dynamicsLevel, perturbKind)

    n = numel(widthScale);
    nominalWidth = 1.0;
    gap = 0.18;

    xCell = cell(1,n);
    yCell = cell(1,n);
    edges = zeros(1,n+1);

    xCursor = 0;
    edges(1) = xCursor;

    for k = 1:n
        width = nominalWidth*widthScale(k);
        t = linspace(-1, 1, 100);

        y = eventMotif(t, shapeFamily(k), perturbKind);

        if dynamicsLevel(k) > 0
            envelope = sin(pi*(t+1)/2).^2;
            ripple = dynamicsLevel(k).* ...
                sin((8 + 2*mod(k,3))*pi*(t+1)).*envelope;
            y = y + ripple;
        end

        y = amplitudeScale(k)*y;

        xLocal = xCursor + (t+1)*width/2;

        xCell{k} = xLocal;
        yCell{k} = y;

        xCursor = xCursor + width + gap;
        edges(k+1) = xCursor;
    end

    xAll = [];
    yAll = [];

    for k = 1:n
        xAll = [xAll, xCell{k}, NaN]; %#ok<AGROW>
        yAll = [yAll, yCell{k}, NaN]; %#ok<AGROW>
    end
end


function y = eventMotif(t, family, perturbKind)

    base = exp(-4.8*t.^2);

    if family == 1
        y = base;
    else
        switch lower(perturbKind)
            case 'bump'
                % Local bump: shoulder on the left flank.
                y = base.*(1 + 0.30*exp(-20*(t+0.35).^2));

            case 'blend'
                % Blend toward a second, offset component.
                y = 0.62*base + 0.38*exp(-8.0*(t-0.45).^2);

            otherwise
                % Warp: asymmetric temporal distortion (peak shift).
                tw = t + 0.24*sin(pi*t/1.2);
                y = exp(-4.8*tw.^2);
        end
    end

    y = y - min(y);
    y = y./max(y);
end


% =========================================================================
% Figure utilities
% =========================================================================
function addPanelTitle(fig, pos, str, fontName, fontSize)

    annotation(fig, 'textbox', pos, ...
        'String', str, ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontName', fontName, ...
        'FontSize', fontSize, ...
        'FontWeight', 'bold', ...
        'Interpreter', 'none', ...
        'FitBoxToText', 'off');
end


function exportFigure(fig, outputFile)

    outputFile = char(outputFile);
    [folder, name, ext] = fileparts(outputFile);

    if isempty(folder)
        folder = pwd;
    end

    if ~exist(folder, 'dir')
        mkdir(folder);
    end

    if isempty(ext)
        ext = '.png';
    end

    outputFile = fullfile(folder, [name, ext]);

    switch lower(ext)
        case '.png'
            exportgraphics(fig, outputFile, ...
                'Resolution', 300, ...
                'BackgroundColor', 'white');

        case '.pdf'
            exportgraphics(fig, outputFile, ...
                'ContentType', 'vector', ...
                'BackgroundColor', 'white');

        case '.svg'
            print(fig, outputFile, '-dsvg', '-painters');

        otherwise
            error('Unsupported output format: %s', ext);
    end

    fprintf('Saved: %s\n', outputFile);
end

%%---
function labelStr = makeMotifLabel(motifs, i)
    group = motifs(i).group;
    id    = motifs(i).id;

    if startsWith(group, 'BiPeak')
        isBiPeak = startsWith({motifs.group}, 'BiPeak');
        biPeakIdxAll = find(isBiPeak);
        biPeakOrder = find(biPeakIdxAll == i, 1);
        labelStr = sprintf('BiPeak %d', biPeakOrder);
    else
        labelStr = sprintf('%s %d', group, id);
    end
end
