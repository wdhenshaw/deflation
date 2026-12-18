% ----------------------------------------------------------------------
% Local lifts for the Helmholtz equation  Delta u + omega^2 u = f,  u = g  (deflationTests.tex, local lifts).
%
% A lift needs only to satisfy the true boundary and ghost rows exactly and to give a remainder forcing that is smooth and
% compatible near the boundaries with data. It can therefore be computed in a layer R of width w next to the boundaries
% with data (interior points with distance d < w), with U = 0 at the interior points outside R, and extended by zero.
% Lifts compared:
%   global gamma  : the global gamma lift (layer delta = w, interior gamma = -s)
%   loc gamma     : gamma lift solved only in R (gamma ramps from omega^2 at the boundary to -s at d = w), zero outside
%   loc gamma cut : loc gamma multiplied by a cutoff chi_c (1 for d <= w/2, smooth ramp to 0 at d = w)
%   loc helm      : the true Helmholtz operator solved in R (U = 0 outside R), zero outside
%   loc helm cut  : loc helm multiplied by chi_c (ftilde = 0 exactly where chi_c = 1 and the stencil is inside that region)
% In all cases the boundary and ghost values are set from the true rows and data, so the remainder rows are homogeneous.
% Reported: size of R, smallest eigenvalue of the local operator (definite if > 0), |Gtilde|/|G|, max|Ug|, the near-boundary
% ratio max|ftilde| (d<=2h) / max|ftilde|, and the error of the right-eigenvector deflation coefficients for the
% N_D modes of the main problem nearest resonance, divided by max|Uref| (each phi_m has unit norm, so this is the
% equivalent error in the solution).
%
%   localLiftHelmholtz('-nd=1','-N=200','-order=4','-bcApproach=extrap','-omega=50','-widths=[0.25 0.5 1]','-sides=all')
%   sides = all  : layers next to every boundary;  left : only next to x=xa (use with -problem=oneSide)
% ----------------------------------------------------------------------
function out = localLiftHelmholtz( varargin )

  par.nd=1; par.N=200; par.order=4; par.bcApproach='extrap';
  par.xa=0; par.xb=1; par.ya=0; par.yb=1;
  par.problem='trig'; par.kx=1.5; par.phase=0.3; par.ky=1.25; par.phaseY=0.2;
  par.amp=1; par.beta=20; par.x0=0.4; par.y0=0.3; par.bOne=20;
  par.alpha=0; par.omega=50; par.liftShift=0; par.gammaDelta=0.2;
  par.numDeflate=4; par.eigType='discrete';
  par.widths=[0.25 0.5 1];             % w/lambda
  par.sFactor=0;                       % interior gamma = -sFactor*omega^2
  par.sides='all';                     % all | left
  for i=1:nargin
    par = assignCommandLineOption( varargin{i}, par, 0 );
  end
  if( ischar(par.widths) || isstring(par.widths) ) par.widths = str2num(char(par.widths)); end %#ok<ST2NM>
  par.liftShift = par.sFactor*par.omega^2;

  grid = setupGrid( par );
  prob = defineProblem( par );
  op   = buildOperator( par, grid, prob );        % Helmholtz system (true rows and data)
  iI = grid.iI; iB = grid.iB; w = grid.weight; h = grid.h;
  iIb = sort([iI; grid.ib]);
  Uref = op.A\op.R;
  [Phi,Psi,lam2] = nearResonanceModes( op.Ar, par.numDeflate, w );
  cScale = max(abs(Uref(iIb)));                    % coefficient errors relative to max|Uref| (equivalent solution error)

  par0 = par; par0.alpha=0; par0.omega=0;
  op0 = buildOperator( par0, grid, prob );        % Laplacian, same boundary rows
  Ar0 = full(op0.Ar); ArH = full(op.Ar);
  lam = 2*pi/par.omega;

  % distance to the boundaries with data
  if( strcmp(par.sides,'left') )
    dist = grid.x - par.xa;
  else
    dist = min(grid.x-par.xa, par.xb-grid.x);
    if( grid.nd==2 ) dist = min(dist, min(grid.y-par.ya, par.yb-grid.y)); end
  end
  distAll = min(grid.x-par.xa, par.xb-grid.x);
  if( grid.nd==2 ) distAll = min(distAll, min(grid.y-par.ya, par.yb-grid.y)); end
  nearB = iI(distAll(iI) <= 2*h+1e-12);
  chi1 = @(t) (t>=1) + (t>0 & t<1).*t.^3.*(10 - 15*t + 6*t.^2);

  fprintf('\n--- local lifts for Helmholtz: nd=%d, N=%d, order=%d (%s), problem=%s, sides=%s, omega=%g (PPW=%.1f), s=%g*omega^2 ---\n',...
          grid.nd,par.N,par.order,par.bcApproach,par.problem,par.sides,par.omega,lam/h,par.sFactor);
  fprintf('  number of interior points: %d\n',numel(iI));
  out = {};
  Ug0 = zeros(grid.nTot,1); Ug0(iB) = op.ABBfac\op.G;
  report('zero lift', Ug0, NaN, NaN, NaN);

  for wl = par.widths
    wid = wl*lam;
    fprintf('\n  w=%.2f lambda (%.1f cells)\n',wl,wid/h);
    inR  = dist(iI) < wid;                         % local region (logical over interior points)
    R    = find(inR);
    chiC = 1 - chi1( (dist - wid/2)/(wid/2) );     % cutoff: 1 for d<=w/2, 0 for d>=w
    rhs  = op.fEff;                                % true boundary data eliminated

    % global gamma lift with delta = w
    par.gammaDelta = wid;
    gam = gammaFunction( par, grid );
    Arl = Ar0 + diag(gam(iI));
    UI = Arl\rhs;
    report('global gamma', fullLift(UI), numel(iI), minEig(Arl), NaN);

    % local gamma lift: solve in R only
    UI = zeros(numel(iI),1); UI(R) = Arl(R,R)\rhs(R);
    Ug = fullLift(UI);
    report('loc gamma', Ug, numel(R), minEig(Arl(R,R)), NaN);
    report('loc gamma cut', cutLift(Ug,chiC), numel(R), NaN, NaN);

    % local Helmholtz lift
    UI = zeros(numel(iI),1); UI(R) = ArH(R,R)\rhs(R);
    Ug = fullLift(UI);
    report('loc helm', Ug, numel(R), minEig(ArH(R,R)), NaN);
    report('loc helm cut', cutLift(Ug,chiC), numel(R), NaN, NaN);
  end

  % -------------------------------------------------------------------------
  function U = fullLift( UI )
    U = zeros(grid.nTot,1); U(iI) = UI;
    U(iB) = op.ABBfac\(op.G - op.ABI*UI);         % true boundary rows and data
  end
  function U = cutLift( U, chiC )
    UI = U(iI).*chiC(iI);
    U = fullLift(UI);
  end
  function mu = minEig( M )
    mu = min(real(eig(-M)));
  end
  function report( name, Ug, nR, muMin, dummy ) %#ok<INUSD>
    Gt = op.G - op.A(iB,:)*Ug;
    ft = op.fI - op.A(iI,:)*Ug;
    ftFull = zeros(grid.nTot,1); ftFull(iI) = ft;
    nearRatio = max(abs(ftFull(nearB)))/max(max(abs(ft)),realmin);
    Ut = Uref - Ug;
    cTrue = w*(Psi'*Ut(iI));
    cRight = -(w*(Phi'*ft))./lam2;
    cErr = max(abs(cRight-cTrue))/cScale;
    sz = ''; if( ~isnan(nR) ) sz = sprintf('n=%5d',nR); end
    mu = ''; if( ~isnan(muMin) ) mu = sprintf('min eig=%9.3g',muMin); end
    fprintf('    %-14s %-8s %-18s G=%8.1e Ug=%8.1e near=%8.1e cErr=%8.1e\n',name,sz,mu,max(abs(Gt))/max(abs(op.G)),max(abs(Ug(iIb))),nearRatio,cErr);
    out{end+1} = struct('name',name,'n',nR,'muMin',muMin,'Gt',max(abs(Gt))/max(abs(op.G)),'Ugmax',max(abs(Ug(iIb))),'near',nearRatio,'cErr',cErr);
  end
end

% ---------------------------------------------------------------------------
% N_D eigenpairs of Ar nearest resonance (smallest |lam2|), orthonormalized within clusters, biorthogonal left eigenvectors.
% ---------------------------------------------------------------------------
function [Phi,Psi,lam2] = nearResonanceModes( Ar, ND, w )
  [V,D] = eig(full(Ar)); lam2All = -real(diag(D)); V = real(V);
  [~,p] = sort(abs(lam2All)); V = V(:,p); lam2All = lam2All(p);
  n = numel(lam2All); m = 1;
  while( m<=n )
    q = m; while( q<n && abs(lam2All(q+1)-lam2All(m)) <= 1e-8*max(1,abs(lam2All(m))) ) q=q+1; end
    if( q>m ) [Q,~] = qr(V(:,m:q),0); V(:,m:q) = Q; end
    m = q+1;
  end
  VL = inv(V).';
  while( ND<n && abs(lam2All(ND+1)-lam2All(ND)) <= 1e-8*max(1,abs(lam2All(ND))) ) ND = ND+1; end
  Phi = V(:,1:ND); Psi = VL(:,1:ND); lam2 = lam2All(1:ND);
  for k=1:ND
    Phi(:,k) = Phi(:,k)/sqrt(w*(Phi(:,k)'*Phi(:,k)));
    Psi(:,k) = Psi(:,k)/(w*(Psi(:,k)'*Phi(:,k)));
  end
end
