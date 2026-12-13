% [Step1] Extract coefficient matrix (rows=subseq, cols=coeffs)
function G = Spikelet_DistanceProfile_subseq2PolyCoeff(D, S, N)
% STEP1_SUBSEQ_TO_POLY_COEFFS
% Input:
%   D : (1 x T) or (T x 1) time series (double)
%   S : (M x 2) array of [start, end] (1-based, inclusive). Variable lengths allowed.
%   N : polynomial degree (nonnegative integer). Output coeff dim is (N+1).
%
% Output:
%   G : (M x (N+1)) coefficient matrix.
%       Row i holds the polynomial coefficients (ascending powers 0..N)
%       of the z-normalized subsequence mapped to time t \in [0,1].
%
% Notes:
% - Each subsequence y is time-normalized to t in [0,1] (uniform grid),
%   amplitude z-normalized ((y-mean)/std) for shape-only comparison.
% - If a subsequence is too short, effective degree is deg = min(N, len-1),
%   and the remaining higher-order coefficients are zero-padded.
% - Coefficients are stored in ascending power order: [a0, a1, ..., aN].
    AlignEnd = true; AlignEnd = false;
    FuncName = 'Spikelet_DistanceProfile_subseq2PolyCoeff';


    D = D(:);                          % column vector
    M = size(S,1);
    K = N + 1;                          % number of coeffs
    G = zeros(M, K);

    for i = 1:M
        s = S(i,1); e = S(i,2);
        if s < 1 || e > numel(D) || e < s
            error('S(%d,:) = [%d %d] is out of bounds or invalid.', i, s, e);
        end
        y = double(D(s:e));
        L = numel(y);

        PrintP = true; PrintP = false;
        if PrintP
          fprintf('[%s] i=%d/%d: len=%d\n',FuncName,i,M,L);
        end

        % z-normalize amplitude (shape only). Handle constant segments.
        mu = mean(y);
        sg = std(y);
        if sg < eps
            % Constant segment -> make it zero signal to avoid NaN
            y = zeros(L,1);
        else
            y = (y - mu) / sg;
        end

        % Time normalize to [0,1]
        t = linspace(0, 1, L).';

        % align both ends
        if AlignEnd == true
          line = y(1) + (y(end)-y(1))*t;  % endpoint baseline
          y = y - line;                   % residual after removing 0/1-order component
        end
        % Fit polynomial of degree deg = min(N, L-1)
        deg = min(N, L-1);
        % polyfit returns descending powers; convert to ascending with padding
        c_desc = polyfit(t, y, deg);              % 1 x (deg+1)
        c_asc  = fliplr(c_desc);                  % ascending powers 0..deg

        % Place into fixed (N+1)-length row (pad higher orders with zeros)
        row = zeros(1, K);
        row(1:(deg+1)) = c_asc;
        G(i,:) = row;
    end
end