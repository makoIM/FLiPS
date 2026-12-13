function [NNdist,NNindex] = Spikelet_DistanceProfile_poly_rowwise(D,S,N)
  DistanceProfile_subseq2PolyCoeff_resampling = true; DistanceProfile_subseq2PolyCoeff_resampling = false; % not as fast as expected
  if DistanceProfile_subseq2PolyCoeff_resampling
    L0 = max(64, 4*(N+1));  
    G = Spikelet_DistanceProfile_subseq2PolyCoeff_resampledPolyfit(D, S, N,L0);  
  else
    G = Spikelet_DistanceProfile_subseq2PolyCoeff(D, S, N);
  end

  NNdist = NaN(size(S,1),1);
  NNindex = NaN(size(S,1),1);
  for i = 1:size(S,1)
    from_i = S(i,1); 
    to_i   = S(i,2); 
    g_i = G(i,:);
    opts.dropConst = true;   % offset-invariant
    opts.unitNorm  = true;   % amplitude-invariant
    % G_i = G;  G_i(i,:) = zeros(1,size(G,2)); 
    DP_i = Spikelet_DistanceProfile_FromPolyCoeff_ForRow_tmp(G, g_i, opts);
    DP_i(i) = inf;
    [min_dist,min_index] = min(DP_i);
    NNdist(i) = min_dist;
    NNindex(i) = min_index;
  end
end

function [distVec, nnIndex] = Spikelet_DistanceProfile_FromPolyCoeff_ForRow_tmp(G, g, opts)
% SPIKELET_DISTANCEPROFILE_FROMPOLYCOEFF_FORROW
% Compute distances from an arbitrary coefficient vector g to all rows of G
% using the polynomial-function embedding (L2([0,1]) distance on [0,1]).
%
% Input:
%   G     : (M x K) coefficient matrix (ascending powers 0..degree).
%           K = degree + 1.
%   g     : (1 x Kq) or (Kq x 1) coefficient vector for the query subsequence.
%           Kq may differ from K; it will be padded/truncated to match K.
%   opts  : (optional struct)
%           .dropConst (default=false) -> drop constant term (offset-invariant)
%           .unitNorm  (default=false) -> L2-normalize in embedded space
%
% Output:
%   distVec : (M x 1) distances from query g to all rows of G
%   nnIndex : nearest neighbor index in G (1..M)
%
% Notes:
% - The function uses an inner-product-preserving embedding Z = G*R, z = g*R
%   where R'*R = Gmat and Gmat(i,j) = ∫_0^1 t^(i+j) dt = 1/(i+j+1).
% - Then ||p_g - p_j||_{L2([0,1])} = ||z - Z_j||_2.
%
% Author: Spikelet utils
    if isempty(G); distVec=[]; nnIndex = []; return; end

    if nargin < 3, opts = struct; end
    if ~isfield(opts, 'dropConst'), opts.dropConst = false; end
    if ~isfield(opts, 'unitNorm'),  opts.unitNorm  = false;  end

    % ---- Shapes & basic checks
    if isempty(G) || ~ismatrix(G)
        error('G must be a non-empty 2D matrix of polynomial coefficients.');
    end
    [M, K] = size(G);

    if isempty(g)
        error('g must be a non-empty coefficient vector.');
    end
    g = g(:).';                 % make row vector
    Kq = numel(g);

    % ---- Align g's dimension to K (pad with zeros or truncate)
    if Kq < K
        g = [g, zeros(1, K-Kq)];
    elseif Kq > K
        warning('Length of g (%d) > size(G,2) (%d). Truncating higher orders.', Kq, K);
        g = g(1:K);
    end

    % ---- Build Gram matrix on [0,1] for degree = K-1 and its sqrt
    degree = K - 1;
    Gmat = gram_monomial_unit_interval(degree);  % K x K

    % Robust symmetric square root via SVD
    [U,S,~] = svd(Gmat);
    R = U * sqrt(S);            % K x K,  R''*R = Gmat

    % ---- Embed coefficients (inner-product preserving)
    Z = G * R;                  % (M x K)
    z = (g * R).';              % (K x 1)

    % ---- Optional invariances (apply to both Z and z)
    if opts.dropConst
        if size(Z,2) == 1
            warning('dropConst requested but only constant term exists; ignoring.');
        else
            Z = Z(:,2:end);
            z = z(2:end);
        end
    end

    if opts.unitNorm
        Z = Z ./ max(vecnorm(Z,2,2), eps);   % row-wise L2 normalize
        z = z ./ max(norm(z,2), eps);        % query normalize
    end

    % ---- Distances from query to all rows (one GEMV)
    row2 = sum(Z.^2, 2);         % (M x 1)
    z2   = sum(z.^2);            % scalar
    dots = Z * z;                % (M x 1)

    D2 = row2 + z2 - 2*dots;
    D2 = max(D2, 0);             % numerical safety against negatives
    distVec = sqrt(D2);

    % ---- Nearest neighbor index
    [~, nnIndex] = min(distVec);
end

function Gmat = gram_monomial_unit_interval(N)
% Gram(i,j) = ∫_0^1 t^(i+j) dt = 1/(i+j+1), basis: [1, t, t^2, ..., t^N]
    K = N+1;
    Gmat = zeros(K,K);
    for a = 0:N
        for b = 0:N
            Gmat(a+1,b+1) = 1/(a+b+1);
        end
    end
end