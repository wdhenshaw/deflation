% ----------------------------------------------------------------------
% Set up the grid and the index sets (nd=1 or nd=2).
%
% 1D: [xa,xb] with N cells,              points x_i = xa + i*h,             i=-ng,...,N+ng
% 2D: [xa,xb]x[ya,yb] with N cells each,  points (x_i,y_j),                   i,j=-ng,...,N+ng
% where ng = order/2 is the number of ghost lines.
%
%  grid.idx(i[,j]) : linear index of grid point (i[,j])
%  grid.iI : interior points (all indices in 1..N-1)
%  grid.ib : boundary points (all indices in 0..N, at least one equal to 0 or N)
%  grid.ig : ghost points (at least one index outside 0..N)
%  grid.iB : boundary and ghost points (sorted)
%  grid.x, grid.y : coordinates of all points (y=0 in 1D)
%  grid.I, grid.J : index (i,j) of each point (J=0 in 1D)
%  grid.weight    : weight for the discrete inner product (u,v)_h = weight * sum_{interior} u v
% ----------------------------------------------------------------------
function grid = setupGrid( par )

  N  = par.N;
  ng = par.order/2;
  h  = (par.xb-par.xa)/N;
  n1 = N+1+2*ng;                   % points per direction

  grid.nd = par.nd;
  grid.N  = N;
  grid.ng = ng;
  grid.h  = h;
  grid.n1 = n1;

  if( par.nd==1 )
    I = (-ng:N+ng)';
    J = zeros(size(I));
    grid.idx = @(i) i + ng + 1;
    grid.weight = h;
    grid.x = par.xa + I*h;
    grid.y = zeros(size(I));
  elseif( par.nd==2 )
    hy = (par.yb-par.ya)/N;
    if( abs(hy-h) > 1e-12*h ) error('setupGrid: use a square domain (hx=hy)'); end
    [Ig,Jg] = ndgrid(-ng:N+ng,-ng:N+ng);
    I = Ig(:); J = Jg(:);
    grid.idx = @(i,j) (j+ng)*n1 + (i+ng) + 1;
    grid.weight = h^2;
    grid.x = par.xa + I*h;
    grid.y = par.ya + J*h;
  else
    error('setupGrid: nd=%d not supported',par.nd);
  end
  grid.I = I; grid.J = J;
  grid.nTot = length(I);

  inRange  = @(k) k>=0 & k<=N;
  inInt    = @(k) k>=1 & k<=N-1;
  if( par.nd==1 )
    isInt = inInt(I);
    isBdy = inRange(I) & ~isInt;
  else
    isInt = inInt(I) & inInt(J);
    isBdy = inRange(I) & inRange(J) & ~isInt;
  end
  isGhost = ~isInt & ~isBdy;

  grid.iI = find(isInt);
  grid.ib = find(isBdy);
  grid.ig = find(isGhost);
  grid.iB = sort([grid.ib; grid.ig]);

end
