% ----------------------------------------------------------------------
% gamma(x) for the gamma lift:  gamma = gb + (gi - gb)*chi,  gb = -alpha^2 (or omega^2 for Helmholtz, see gammaDefiniteness),
% gi = -par.liftShift, chi = chi1(dx/delta) [* chi1(dy/delta) in 2D], delta = par.gammaDelta,
% chi1(t) = t^3 (10 - 15 t + 6 t^2) for 0<=t<=1 (chi1, chi1', chi1'' = 0 at t=0, chi1=1, chi1'=chi1''=0 at t=1).
% ----------------------------------------------------------------------
function gam = gammaFunction( par, grid, gb )
  if( nargin<3 ) gb = -(par.alpha^2 - par.omega^2); end
  gi = -par.liftShift;
  delta = par.gammaDelta;
  chi1 = @(t) (t>=1) + (t>0 & t<1).*t.^3.*(10 - 15*t + 6*t.^2);
  dx = min(grid.x-par.xa, par.xb-grid.x);
  chi = chi1(dx/delta);
  if( grid.nd==2 )
    dy = min(grid.y-par.ya, par.yb-grid.y);
    chi = chi.*chi1(dy/delta);
  end
  gam = gb + (gi-gb)*chi;
end
