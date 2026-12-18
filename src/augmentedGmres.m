% ----------------------------------------------------------------------
% Augmented GMRES (Baglama and Reichel) for  Amat x = b  with x0 = 0.
%   With W empty this is standard GMRES.
%
%  Afun  : function handle, Afun(v) = Amat*v
%  W     : n x ND matrix of augmented vectors (may be empty)
%  AW    : Amat*W (precomputed, may be empty)
%
% The solution is x = [W, V_K] y where y minimizes || b - [AW, Amat V_K] y ||.
% Least squares problems are solved directly (fine for a test code).
%
%  res(k) : relative residual ||b - Amat x_k||/||b|| after k Krylov matrix-vector products
%           (res(1) is the residual after using W only).
% ----------------------------------------------------------------------
function [x,res] = augmentedGmres( Afun, b, W, AW, maxIt, tol )

  n  = length(b);
  ND = size(W,2);
  bNorm = norm(b);

  V = zeros(n,ND+maxIt+1);
  H = zeros(ND+maxIt+1,ND+maxIt);

  if( ND>0 )
    [Q,Rq] = qr(AW,0);           % AW = V1 H11
    V(:,1:ND) = Q;
    H(1:ND,1:ND) = Rq;
    v = b - Q*(Q'*b);
  else
    v = b;
  end
  beta = norm(v);
  V(:,ND+1) = v/beta;

  res = zeros(maxIt+1,1);
  res(1) = beta/bNorm;
  nres = 1;
  y = [];
  for it=1:maxIt
    if( res(nres) < tol ) break; end
    k = ND + it;                 % column index of the new Krylov direction
    w = Afun(V(:,k));
    for i=1:k
      H(i,k) = V(:,i)'*w;
      w = w - H(i,k)*V(:,i);
    end
    for i=1:k                    % re-orthogonalize
      hc = V(:,i)'*w;
      H(i,k) = H(i,k) + hc;
      w = w - hc*V(:,i);
    end
    H(k+1,k) = norm(w);
    if( H(k+1,k) <= 1e-14*norm(H(1:k,k)) )
      % lucky breakdown: the Krylov space is invariant, the least squares solution is exact
      g = V(:,1:k)'*b;
      y = H(1:k,1:k)\g;
      nres = nres+1;
      res(nres) = norm(b - V(:,1:k)*(H(1:k,1:k)*y))/bNorm;
      break;
    end
    V(:,k+1) = w/H(k+1,k);

    g = V(:,1:k+1)'*b;
    y = H(1:k+1,1:k)\g;
    nres = nres+1;
    res(nres) = norm(g - H(1:k+1,1:k)*y)/bNorm;
  end
  res = res(1:nres);

  if( isempty(y) )
    % converged with W only
    if( ND>0 )
      y = H(1:ND,1:ND)\(V(:,1:ND)'*b);
      x = W*y;
    else
      x = zeros(n,1);
    end
  else
    kk = length(y);
    x = [W, V(:,ND+1:kk)]*y;
  end

end
