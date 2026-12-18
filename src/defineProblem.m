% ----------------------------------------------------------------------
% Define the test problem for  Delta u - alpha^2 u = f,  u = g on the boundary  (alpha=0: Poisson), nd=1 or 2.
% With -omega the equation is Delta u + omega^2 u = f (Helmholtz); in general al2 = alpha^2 - omega^2 replaces alpha^2 below.
%
% All functions take (x,y) (y is ignored in 1D):
%  prob.ue(x,y)   : exact solution (empty if not known)
%  prob.f(x,y)    : forcing
%  prob.lapf(x,y) : Laplacian of the forcing (for the CBC2 data; f_xx in 1D)
%  prob.g(x,y)    : Dirichlet data (evaluated at boundary points)
%  prob.ga,gb     : (1D) Dirichlet data at x=xa and x=xb
%
% Problems:
%   trig           : u = cos(pi*kx*x + phase) [* cos(pi*ky*y + phaseY) in 2D]     (g ~= 0)
%   gaussian       : f = amp*exp(-beta^2 |x-x0|^2), g = 0                         (f negligible at the boundary)
%   gZeroFBoundary : u = e^x sin(pi x) [* e^y sin(pi y) in 2D] on [0,1]^nd: g = 0 but f ~= 0 at the boundary
%   oneSide        : u = exp(-b x) [* exp(-64 (y-1/2)^2) in 2D], b = par.bOne: data and forcing essentially only at x=xa
%
% Compatibility data at the boundary (from Delta u = f + alpha^2 u):
%   CBC1: Delta u   = f + alpha^2 g
%   CBC2: Delta^2 u = Delta f + alpha^2 f + alpha^4 g
% ----------------------------------------------------------------------
function prob = defineProblem( par )

  al2 = par.alpha^2 - par.omega^2;          % Delta u - al2 u = f  (Helmholtz: al2 = -omega^2)
  nd  = par.nd;
  switch par.problem
    case 'trig'
      kx = pi*par.kx; a = par.phase;
      if( nd==1 )
        k2 = kx^2;
        prob.ue = @(x,y) cos(kx*x + a);
      else
        ky = pi*par.ky; b = par.phaseY;
        k2 = kx^2 + ky^2;
        prob.ue = @(x,y) cos(kx*x + a).*cos(ky*y + b);
      end
      prob.f    = @(x,y) -(k2+al2)*prob.ue(x,y);
      prob.lapf = @(x,y)  (k2+al2)*k2*prob.ue(x,y);
      prob.g    = prob.ue;

    case 'gaussian'
      b = par.beta; amp = par.amp;
      if( nd==1 )
        r2 = @(x,y) (x-par.x0).^2;
      else
        r2 = @(x,y) (x-par.x0).^2 + (y-par.y0).^2;
      end
      prob.ue   = [];
      prob.f    = @(x,y) amp*exp(-b^2*r2(x,y));
      prob.lapf = @(x,y) (4*b^4*r2(x,y) - 2*nd*b^2).*prob.f(x,y);
      prob.g    = @(x,y) 0*x;

    case 'gZeroFBoundary'
      % e^x sin(pi x) = Im( exp(z x) ), z = 1 + i pi,  d^n/dx^n = Im( z^n exp(z x) )
      if( par.xa~=0 || par.xb~=1 || (nd==2 && (par.ya~=0 || par.yb~=1)) )
        error('gZeroFBoundary requires the unit interval/square');
      end
      z = 1 + 1i*pi;
      a0 = @(x) imag( exp(z*x) );
      a2 = @(x) imag( z^2*exp(z*x) );
      a4 = @(x) imag( z^4*exp(z*x) );
      if( nd==1 )
        prob.ue = @(x,y) a0(x);
        lapu    = @(x,y) a2(x);
        bilapu  = @(x,y) a4(x);
      else
        prob.ue = @(x,y) a0(x).*a0(y);
        lapu    = @(x,y) a2(x).*a0(y) + a0(x).*a2(y);
        bilapu  = @(x,y) a4(x).*a0(y) + 2*a2(x).*a2(y) + a0(x).*a4(y);
      end
      prob.f    = @(x,y) lapu(x,y) - al2*prob.ue(x,y);
      prob.lapf = @(x,y) bilapu(x,y) - al2*lapu(x,y);
      prob.g    = @(x,y) 0*x;

    case 'oneSide'
      % data essentially only at x=xa:  u = exp(-b x) [* exp(-64 (y-1/2)^2) in 2D], b = par.bOne
      % g(xa)~=0, g(xb)=exp(-b) (tiny), g and f negligible (1e-7) on y=0,1.
      bb = par.bOne;
      if( nd==1 )
        prob.ue = @(x,y) exp(-bb*(x-par.xa));
        lapu    = @(x,y) bb^2*prob.ue(x,y);
        bilapu  = @(x,y) bb^4*prob.ue(x,y);
      else
        % Gaussian in y, centred at y=(ya+yb)/2 with a=8^2: negligible (1e-7) on y=ya, yb
        a = 64; yc = 0.5*(par.ya+par.yb);
        ex  = @(x) exp(-bb*(x-par.xa));
        p0  = @(y) exp(-a*(y-yc).^2);
        p2  = @(y) (4*a^2*(y-yc).^2 - 2*a).*p0(y);
        p4  = @(y) (16*a^4*(y-yc).^4 - 48*a^3*(y-yc).^2 + 12*a^2).*p0(y);
        prob.ue = @(x,y) ex(x).*p0(y);
        lapu    = @(x,y) ex(x).*(bb^2*p0(y) + p2(y));
        bilapu  = @(x,y) ex(x).*(bb^4*p0(y) + 2*bb^2*p2(y) + p4(y));
      end
      prob.f    = @(x,y) lapu(x,y) - al2*prob.ue(x,y);
      prob.lapf = @(x,y) bilapu(x,y) - al2*lapu(x,y);
      prob.g    = prob.ue;

    otherwise
      error('defineProblem: unknown problem=[%s]',par.problem);
  end

  if( nd==1 )
    prob.ga = prob.g(par.xa,0);
    prob.gb = prob.g(par.xb,0);
  end

  prob.alpha = par.alpha;
  prob.cbc1 = @(x,y) prob.f(x,y) + al2*prob.g(x,y);
  prob.cbc2 = @(x,y) prob.lapf(x,y) + al2*prob.f(x,y) + al2^2*prob.g(x,y);

end
