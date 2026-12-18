% ----------------------------------------------------------------------
% Test of the gamma lift for the Helmholtz equation  Delta u + omega^2 u = f,  u = g  (cgwhDoc 6.6, deflationTests.tex).
%
% The lift solves (Delta_h + gamma) Ug = f with the true boundary rows and data; gamma = omega^2 at the boundary
% (to O(d^3)) and -s in the interior, layer width delta. For delta beyond about 0.45 lambda (s=0) the lift operator
% is indefinite. The lift is computed in several ways:
%   direct     : sparse direct solve
%   gmres      : GMRES (no preconditioner) stopped after partialIts iterations (a partially converged lift)
%   drop       : deflate the bad modes of the lift operator (mu <= muCut) from its forcing, solve (direct or partial GMRES),
%                and do NOT inflate
% Every variant satisfies the true boundary rows (the remainder rows are homogeneous) because U_B is set from the rows.
% For each lift we report: |Gtilde| (remainder boundary data), max|Ug|, max|ftilde| near the boundary (within 2h) relative
% to max|ftilde|, and the error of the right-eigenvector deflation coefficients of the main Helmholtz problem
% (N_D modes nearest resonance), relative to max|c|.
%
%   gammaLiftHelmholtz( '-nd=1', '-N=200', '-order=4', '-bcApproach=extrap', '-omega=50', '-deltas=[0.25 0.5 0.6 0.7]' )
% ----------------------------------------------------------------------
function out = gammaLiftHelmholtz( varargin )

  par.nd=1; par.N=200; par.order=4; par.bcApproach='extrap';
  par.xa=0; par.xb=1; par.ya=0; par.yb=1;
  par.problem='trig'; par.kx=1.5; par.phase=0.3; par.ky=1.25; par.phaseY=0.2;
  par.amp=1; par.beta=20; par.x0=0.4; par.y0=0.3;
  par.alpha=0; par.omega=50; par.liftShift=0; par.gammaDelta=0.2;
  par.numDeflate=4; par.eigType='discrete';
  par.deltas=[0.25 0.5 0.6 0.7];        % delta/lambda
  par.sFactor=0;                        % interior gamma = -sFactor*omega^2
  par.muCutFactor=0.5;                  % bad modes: mu <= muCutFactor * (smallest eigenvalue of -Delta_h)
  par.partialIts=20;                    % GMRES iterations for a partially converged lift
  for i=1:nargin
    par = assignCommandLineOption( varargin{i}, par, 0 );
  end
  if( ischar(par.deltas) || isstring(par.deltas) ) par.deltas = str2num(char(par.deltas)); end %#ok<ST2NM>
  par.liftShift = par.sFactor*par.omega^2;

  grid = setupGrid( par );
  prob = defineProblem( par );
  op   = buildOperator( par, grid, prob );        % Helmholtz system (true rows and data)
  iI = grid.iI; iB = grid.iB; w = grid.weight; h = grid.h;
  Uref = op.A\op.R;

  % --- deflation modes of the main problem: the N_D eigenvalues nearest resonance ---
  [Phi,Psi,lam2] = nearResonanceModes( op.Ar, par.numDeflate, w );
  cTrueOf = @(Ut) w*(Psi'*Ut(iI));               % true coefficients of the remainder

  % --- Laplacian (same boundary rows) for the lift operator ---
  par0 = par; par0.alpha=0; par0.omega=0;
  op0 = buildOperator( par0, grid, prob );
  muLap = min(real(eig(-full(op0.Ar))));
  lam = 2*pi/par.omega;
  dist = min(grid.x-par.xa, par.xb-grid.x);
  if( grid.nd==2 ) dist = min(dist, min(grid.y-par.ya, par.yb-grid.y)); end
  nearB = iI(dist(iI) <= 2*h+1e-12);              % interior points within 2h of the boundary

  fprintf('\n--- gamma lift for Helmholtz: nd=%d, N=%d, order=%d (%s), omega=%g (PPW=%.1f), s=%g*omega^2, N_D=%d ---\n',...
          grid.nd,par.N,par.order,par.bcApproach,par.omega,lam/h,par.sFactor,par.numDeflate);
  fprintf('  lam2 of the deflated modes (lambda^2-omega^2): %s\n',sprintf('%.3g ',lam2));
  out = {};
  iIb = sort([iI; grid.ib]);                     % interior and boundary points (for max|Ug|)
  % baseline: zero lift
  Ug0 = zeros(grid.nTot,1); Ug0(iB) = op.ABBfac\op.G;
  report('zero lift', Ug0, NaN, NaN);
  for dl = par.deltas
    par.gammaDelta = dl*lam;
    gam = gammaFunction( par, grid );             % gb = omega^2 (from alpha^2-omega^2)
    Arl = full(op0.Ar) + diag(gam(iI));           % reduced lift operator (homogeneous rows)
    [V,D] = eig(-Arl); mu = real(diag(D)); [mu,p] = sort(mu); V = real(V(:,p));
    muCut = par.muCutFactor*muLap;
    bad = find(mu <= muCut);
    fprintf('\n  delta=%.2f lambda: eig(-(Delta_h+gamma)): min=%.3g, #nonpositive=%d, #bad(mu<=%.3g)=%d\n',...
            dl,mu(1),sum(mu<=0),muCut,numel(bad));
    rhs = op.fEff;                                % true boundary data eliminated
    % direct
    UI = Arl\rhs;                                          report('direct',        fullLift(UI), NaN, NaN);
    [UI,fl,rr,it] = gmres(Arl,rhs,[],1e-14,par.partialIts); report(sprintf('gmres %d its',par.partialIts), fullLift(UI), it(end), fl);
    if( ~isempty(bad) )
      Vb = V(:,bad); VL = inv(V).'; Wb = VL(:,bad);     % right and (biorthogonal) left eigenvectors of the bad modes
      rd = rhs - Vb*(Wb.'*rhs);                          % deflate the bad modes from the forcing, do not inflate
      UI = Arl\rd;                                       report(sprintf('drop %d, direct',numel(bad)), fullLift(UI), NaN, NaN);
      [UI,fl,rr,it] = gmres(Arl,rd,[],1e-14,par.partialIts); report(sprintf('drop %d, gmres %d',numel(bad),par.partialIts), fullLift(UI), it(end), fl);
    end
  end

  % -------------------------------------------------------------------------
  function U = fullLift( UI )
    U = zeros(grid.nTot,1); U(iI) = UI;
    U(iB) = op.ABBfac\(op.G - op.ABI*UI);         % true boundary rows and data
  end

  function report( name, Ug, its, flag )
    Gt = op.G - op.A(iB,:)*Ug;
    ft = op.fI - op.A(iI,:)*Ug;
    ftFull = zeros(grid.nTot,1); ftFull(iI) = ft;
    nearRatio = max(abs(ftFull(nearB)))/max(abs(ft));
    Ut = Uref - Ug;                                % remainder solution
    cTrue = cTrueOf(Ut);
    cRight = -(w*(Phi'*ft))./lam2;                 % right-eigenvector estimate
    cErr = max(abs(cRight-cTrue))/max(abs(cTrue));
    itStr = ''; if( ~isnan(its) ) itStr = sprintf('its=%4d flag=%d',its,flag); end
    fprintf('    %-18s %-18s |Gt|/|G|=%8.1e max|Ug|=%8.1e |f~| near bdy/max=%8.1e  rel c-err (right eigs)=%8.1e\n',...
            name,itStr,max(abs(Gt))/max(abs(op.G)),max(abs(Ug(iIb))),nearRatio,cErr);
    out{end+1} = struct('name',name,'its',its,'Gt',max(abs(Gt)),'Ugmax',max(abs(Ug(iIb))),'near',nearRatio,'cErr',cErr);
  end
end

% ---------------------------------------------------------------------------
% N_D eigenpairs of Ar nearest resonance (smallest |lam2|, Ar phi = -lam2 phi), orthonormalized within clusters,
% with biorthogonal left eigenvectors; normalized (phi,phi)_h = 1, (psi,phi)_h = 1.
% ---------------------------------------------------------------------------
function [Phi,Psi,lam2] = nearResonanceModes( Ar, ND, w )
  [V,D] = eig(full(Ar)); lam2All = -real(diag(D)); V = real(V);
  [~,p] = sort(abs(lam2All)); V = V(:,p); lam2All = lam2All(p);
  % orthonormalize clusters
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
