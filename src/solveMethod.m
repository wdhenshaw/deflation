% ----------------------------------------------------------------------
% Solve the discrete Poisson problem with one deflation method.
%
% Methods:
%   none     : no deflation
%   devd     : direct deflation, Algorithm 2 (coefficients (f,phi)/(-lam2), ignore g)
%   devdIt   : devd and also deflate the iterate after each fixed-point step (line 10)
%   devdFlux : Fix 1, continuous form: add the boundary flux term g dphi/dn (one-sided differences)
%   devdLeft : Fix 1, exact form: extended left eigenvectors applied to the full rhs [f_I; G]
%   devdLift : Fix 2, lift the boundary data (par.lift = zero | smooth | ...), iterate with homogeneous BCs
%   devdLiftIt: devdLift and also deflate the iterate after each fixed-point step
%   elim     : eliminate the boundary and ghost points, iterate on the interior with fEff, plain devd
%   agmres   : augmented GMRES with W = extended eigenvectors (no change to the forcing)
%   agmresLift: lift the boundary data (par.lift) and apply augmented GMRES to the remainder problem
%
% In all DEVD variants the coefficients c_m estimate (psi_m,u)_h, the forcing is deflated as
%     fD = f + sum_m lam2_m c_m phi_m
% and the solution is inflated at the end:  u = Ug + v + sum_m c_m phi_m.
% ----------------------------------------------------------------------
function out = solveMethod( method, par, grid, op, ev, prob )

  n  = grid.nTot;
  iI = grid.iI;  iB = grid.iB;
  w  = grid.weight;
  h  = grid.h;
  ND = ev.ND;
  omegaJ = par.omegaJ;

  applyBC   = @(v,G) setRows( v, iB, op.ABBfac\(G - op.ABI*v(iI)) );
  jacobiFull= @(v,f,G) jacobiStep( applyBC(v,G), f, G, op, iI, omegaJ, applyBC );
  % reduced Jacobi uses the same (constant) diagonal as the full system, so its iterates match the full system
  jacobiRed = @(v,f) v + omegaJ*(f - op.Ar*v)./op.dI;

  fI = op.fI;  G = op.G;
  Ug = zeros(n,1);
  c  = zeros(ND,1);
  reduced = 0;
  deflateIterate = 0;
  useAug = 0;

  switch method
    case 'none'
    case {'devd','devdIt'}
      c = -(w*(ev.phiI'*fI))./ev.lam2;
      deflateIterate = strcmp(method,'devdIt');
    case 'devdFlux'
      if( grid.nd~=1 ) error('devdFlux is only implemented in 1D'); end
      N = grid.N; idx = grid.idx; phi = ev.phi;
      % one-sided differences of order par.order for dphi/dx at xa and xb
      if( par.order==2 )
        cd = [-3 4 -1]/(2*h);
      else
        cd = [-25 48 -36 16 -3]/(12*h);
      end
      kk = 0:length(cd)-1;
      dphia =  (cd*phi(idx(kk),:))';      % dphi/dx at xa
      dphib = -(cd*phi(idx(N-kk),:))';    % dphi/dx at xb
      flux  = prob.gb*dphib - prob.ga*dphia;      % oint g dphi/dn
      c = -(w*(ev.phiI'*fI) + flux)./ev.lam2;
    case 'devdLeft'
      c = -(w*(ev.psi'*op.R))./ev.lam2;
    case {'devdLift','devdLiftIt','agmresLift'}
      deflateIterate = strcmp(method,'devdLiftIt');
      switch par.lift
        case 'zero'
          Ug(iB) = op.ABBfac\G;
        case 'smooth'
          if( grid.nd~=1 ) error('lift=smooth is only implemented in 1D'); end
          x = grid.x;
          Ug = prob.ga + (prob.gb-prob.ga)*(x-par.xa)/(par.xb-par.xa);
          Ug = applyBC(Ug,G);
        case {'compatible1','compatible'}
          % polynomial lift that matches the compatibility conditions at both ends:
          %   compatible1 : p=g, p''=CBC1 data                     (cubic)   -> ftilde = 0 on the boundary
          %   compatible  : p=g, p''=CBC1 data, p''''=CBC2 data    (quintic) -> ftilde and ftilde_xx = 0 on the boundary
          if( grid.nd~=1 ) error('lift=%s is only implemented in 1D',par.lift); end
          numDeriv = 1 + strcmp(par.lift,'compatible');
          Ug = compatibleLift( grid.x, par.xa, par.xb, prob, numDeriv );
          Ug = applyBC(Ug,G);
        case 'gamma'
          % one variable-coefficient solve: (Delta_h + gamma(x)) Ug = f with the true boundary rows and data,
          % gamma = (problem coefficient) at the boundary (to O(d^3)), -liftShift in the interior
          Ug = gammaLift( par, grid, prob );
        case {'poisson1','poisson'}
          % Poisson lifts (cgwhDoc 6.6) for u_xx - alpha^2 u = f:
          %   u0: L u0 = f,            u0 = g,  Poisson CBC data f, f_xx
          %   u1: L u1 = alpha^2 u0,   u1 = 0,  CBC data alpha^2 g, alpha^2 f
          %   u2: L u2 = alpha^2 u1,   u2 = 0,  CBC data 0,         alpha^4 g
          % poisson1 : u0 only;  poisson : order/2+1 solves, ftilde = alpha^2 u_last vanishes on the boundary
          numSolves = 1;
          if( strcmp(par.lift,'poisson') ) numSolves = par.order/2 + 1; end
          Ug = poissonLift( par, grid, prob, numSolves );
        otherwise
          error('unknown lift=[%s]',par.lift);
      end
      % remainder problem: ftilde = f - A_I Ug,  Gtilde = G - A_B Ug  (Gtilde = 0 when the lift satisfies all boundary rows)
      fI = fI - op.A(iI,:)*Ug;
      G  = G  - op.A(iB,:)*Ug;
      c  = -(w*(ev.phiI'*fI))./ev.lam2;
      if( strcmp(method,'agmresLift') )
        c = zeros(ND,1); useAug = 1;           % AGMRES on the remainder problem (no direct deflation)
      end
    case 'elim'
      reduced = 1;
      fI = op.fEff;
      c  = -(w*(ev.phiI'*fI))./ev.lam2;
    case 'agmres'
      useAug = 1;
    otherwise
      error('solveMethod: unknown method=[%s]',method);
  end

  % deflated forcing
  if( par.deflateOp )
    % use the discrete operator applied to the vectors: exact for approximate eigenvectors
    if( reduced )
      fD = fI - op.Ar*(ev.phiI*c);
    else
      fD = fI - op.A(iI,:)*(ev.phi*c);
    end
  else
    fD = fI + ev.phiI*(ev.lam2.*c);     % assumes A_h phi = -lam2 phi
  end

  if( reduced )
    Pi = @(v) jacobiRed(v,fD);
    v0 = zeros(length(iI),1);
  else
    Pi = @(v) jacobiFull(v,fD,G);
    v0 = zeros(n,1);
  end
  b = Pi(v0);
  bNorm = norm(b);
  % residuals are normalized by a common reference (the rhs norm of the undeflated problem) when given
  if( isfield(par,'bNormRef') && par.bNormRef>0 ) resScale = bNorm/par.bNormRef; else resScale = 1; end

  solver = par.solver;
  if( useAug ) solver='gmres'; end

  if( bNorm < 1e-14*max(par.bNormRef,1e-300) )
    % the remainder problem is (numerically) zero, e.g. the lift is the solution
    v = v0; res = bNorm/max(par.bNormRef,1e-300); numMatVec = 0;
  elseif( strcmp(solver,'jacobi') )
    postFcn = [];
    if( deflateIterate )
      postFcn = @(v) v - ev.phi*(w*(ev.phiI'*v(iI)));
    end
    [v,res] = fixedPoint( Pi, v0, par.maxIt, par.tol/resScale, bNorm, postFcn );
    res = res*resScale;
    numMatVec = length(res);
  elseif( strcmp(solver,'gmres') )
    Afun = @(v) v - (Pi(v) - b);
    W = []; AW = [];
    if( useAug )
      W = ev.phi;
      AW = zeros(n,ND);
      for m=1:ND
        AW(:,m) = Afun(W(:,m));
      end
    end
    [v,res] = augmentedGmres( Afun, b, W, AW, min(par.maxIt,length(v0)), par.tol/resScale );
    res = res*resScale;
    numMatVec = length(res)-1;
  else
    error('unknown solver=[%s]',solver);
  end

  % --- inflate ---
  if( reduced )
    uI = v + ev.phiI*c;
    u = zeros(n,1); u(iI) = uI;
    u = applyBC(u,op.G);
  else
    u = Ug + v + ev.phi*c;
    u = applyBC(u,op.G);              % final BC with the true data
  end

  out.method    = method;
  out.bNorm     = bNorm;
  out.GtildeMax = max(abs(G));          % remainder boundary data (0 when the lift satisfies all boundary rows)
  out.solver    = solver;
  out.u         = u;
  out.res       = res;
  out.numMatVec = numMatVec;
  out.c         = c + w*(ev.psiI'*Ug(iI));   % coefficient estimate for the full solution u
  out.isDevd    = ~any(strcmp(method,{'none','agmres','agmresLift'}));
end

% ---------------------------------------------------------------------------
% Polynomial lift p(x) with p=g, p''=CBC1 data and (numDeriv=2) p''''=CBC2 data at x=xa and x=xb.
% ---------------------------------------------------------------------------
function p = compatibleLift( x, xa, xb, prob, numDeriv )
  L = xb-xa;
  deg = 2*numDeriv+1;                       % 3 or 5
  nc = deg+1;
  M = zeros(nc,nc); rhs = zeros(nc,1);
  % p(t) = sum_k a_k t^k, t=(x-xa)/L, d^n p/dx^n = L^{-n} d^n p/dt^n
  dtn = @(n,t) arrayfun(@(k) (k>=n)*prod(k-n+1:k)*t^(max(k-n,0)), 0:deg);
  data = { [prob.ga, prob.cbc1(xa,0), prob.cbc2(xa,0)], [prob.gb, prob.cbc1(xb,0), prob.cbc2(xb,0)] };
  row = 0;
  for side=1:2
    t = side-1;
    for k=0:numDeriv
      n = 2*k;
      row = row+1;
      M(row,:) = dtn(n,t)/L^n;
      rhs(row) = data{side}(k+1);
    end
  end
  a = M\rhs;
  t = (x-xa)/L;
  p = zeros(size(x));
  for k=0:deg
    p = p + a(k+1)*t.^k;
  end
end

% ---------------------------------------------------------------------------
% Poisson lifts for  L u - alpha^2 u = f  (L = D_xx), using the shifted operator M = L - s (s = par.liftShift >= 0):
%     M u = f + kappa u,   kappa = alpha^2 - s,
%   u0: M u0 = f,           u0 = g
%   u1: M u1 = kappa u0,    u1 = 0
%   u2: M u2 = kappa u1,    u2 = 0
% so that ftilde = f - (L - alpha^2)(u0+u1+...) = kappa*u_last vanishes on the boundary.
% s = 0 gives the (unshifted) Poisson lifts; each solve amplifies the low modes by about |kappa|/(lambda_1^2+s).
% Each solve uses the CBCs of M with the known boundary values as data:
%   M v = h, v = gamma  =>  CBC1: L v = h + s*gamma,  CBC2: L^2 v = h_xx + s*(h + s*gamma)
% (for u0: h=f, gamma=g;  u1: h_b = kappa g, h_xx,b = kappa (f + s g);  u2: h_b = 0, h_xx,b = kappa^2 g).
% The boundary rows are the same as for the full problem (the shift is only in the interior rows).
% ---------------------------------------------------------------------------
function Ug = poissonLift( par, grid, prob, numSolves )
  sh = par.liftShift;
  parM = par; parM.alpha = sqrt(sh); parM.omega = 0;
  opM = buildOperator( parM, grid, prob );       % interior rows Delta_h - s, same boundary rows
  kap = par.alpha^2 - par.omega^2 - sh;
  x = grid.x; y = grid.y; iI = grid.iI;
  % boundary values at the point each Dirichlet/CBC row is applied at
  kb = opM.bpt; rowT = opM.rowType;
  rDir = find(rowT==1); rC1 = find(rowT==2); rC2 = find(rowT==3);
  g  = @(r) prob.g(x(kb(r)),y(kb(r)));
  f  = @(r) prob.f(x(kb(r)),y(kb(r)));
  lf = @(r) prob.lapf(x(kb(r)),y(kb(r)));
  hI = prob.f(x(iI),y(iI));
  Ug = zeros(grid.nTot,1);
  for k=1:numSolves
    rhs = zeros(grid.nTot,1);
    rhs(iI) = hI;
    switch k
      case 1   % M u0 = f, u0 = g
        rhs(rDir) = g(rDir);
        rhs(rC1)  = f(rC1) + sh*g(rC1);
        rhs(rC2)  = lf(rC2) + sh*(f(rC2) + sh*g(rC2));
      case 2   % M u1 = kappa u0, u1 = 0
        rhs(rC1)  = kap*g(rC1);
        rhs(rC2)  = kap*(f(rC2) + 2*sh*g(rC2));
      case 3   % M u2 = kappa u1, u2 = 0
        rhs(rC2)  = kap^2*g(rC2);
      otherwise
        error('poissonLift: at most 3 solves');
    end
    uk = opM.A\rhs;
    Ug = Ug + uk;
    hI = kap*uk(iI);                             % forcing for the next solve
  end
end

% ---------------------------------------------------------------------------
% Gamma lift: solve (Delta_h + gamma) Ug = f with the boundary rows and data of the full problem, where
%     gamma = gb + (gi - gb)*chi,   gb = -alpha^2 (the coefficient of the problem Delta u - alpha^2 u = f),
%     gi = -liftShift (interior value), chi = chi(dx/delta) [* chi(dy/delta) in 2D],
% and chi(t) = t^3 (10 - 15 t + 6 t^2) for 0<=t<=1, chi = 1 for t>=1 (chi, chi', chi'' = 0 at t=0).
% Then the remainder forcing ftilde = (gamma + alpha^2) Ug = O(d^3) at the boundary, so ftilde and Delta ftilde vanish there,
% and the remainder boundary rows are homogeneous (the lift satisfies the true rows exactly).
% For Helmholtz (Delta u + omega^2 u = f) the analogue is gb = omega^2; see gammaDefiniteness.m.
% ---------------------------------------------------------------------------
function Ug = gammaLift( par, grid, prob )
  par0 = par; par0.alpha = 0; par0.omega = 0;
  op0 = buildOperator( par0, grid, prob );      % Laplacian interior rows, same boundary rows (data includes alpha)
  gam = gammaFunction( par, grid );
  iI = grid.iI;
  n = grid.nTot;
  Alift = op0.A + sparse(iI,iI,gam(iI),n,n);
  rhs = op0.R;                                  % f in the interior, the true boundary data
  Ug = Alift\rhs;
end

% ---------------------------------------------------------------------------
function v = setRows( v, rows, vals )
  v(rows) = vals;
end

% ---------------------------------------------------------------------------
% One damped-Jacobi step on the interior points followed by the boundary conditions.
% ---------------------------------------------------------------------------
function v = jacobiStep( v, f, G, op, iI, omegaJ, applyBC )
  r = f - op.A(iI,:)*v;
  v(iI) = v(iI) + omegaJ*r./op.dI;
  v = applyBC(v,G);
end
