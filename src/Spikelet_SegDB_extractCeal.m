function [Feature_ceal,Feature_names] =  Spikelet_SegDB_extractCeal(D,SegDB,SegDB_names, eps_std)
  AlignEnd = true;  % AlignEnd = false;

  if nargin < 4 || isempty(eps_std), eps_std = 1e-12; end

  n = size(SegDB,1);
  Feature_names = ["cid","amplitude","length"];
  Feature_ceal = zeros(n, length(Feature_names));
  
  for i = 1:n
    from_i = SegDB(i,SegDB_names=="from");
    to_i = SegDB(i,SegDB_names=="to");
    x = D(from_i:to_i);  % Ensure column vector

    L = numel(x);

    % time normalization
    t = linspace(0,1,L)';           % normalized time
    if AlignEnd
      line = x(1) + (x(end)-x(1))*t;  % endpoint baseline  
      y = x - line;                   % residual after removing 0/1-order component
    else
      y = x;
    end
    % z-normalization (remove scale influence)
    sy = std(y);
    if sy < eps_std, sy = eps_std; end
    ytil = y / sy;

    % CE density after standardization (roughness measure)
    dy = diff(ytil);
    cedens = mean(dy.^2);

    % amplitude and length measured on baseline-removed signal
    A = max(y) - min(y);
    Feature_ceal(i,:) =  [cedens, A, L];

  end
end