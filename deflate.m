%
%  --- DEFLATION TESTS ---------
%
%  Test eigenvector deflation for problems with inhomogeneous boundary conditions.
%  Model problem: Delta u - alpha^2 u = f (Poisson for alpha=0), u = g on the boundary, in 1D or on the unit square (-nd=2),
%  solved with damped Jacobi
%  (the analogue of the WaveHoltz fixed-point iteration) or GMRES, with the boundary and ghost
%  points kept as unknowns (as in cgWave).  See doc/deflationTests.tex for the plan.
%
%  For usage run deflate with no arguments.
%
%  Examples:
%    deflate -N=20 -numDeflate=4 -solver=jacobi
%    deflate -N=40 -numDeflate=6 -solver=gmres -methods=none,devd,devdLeft,elim,agmres
%
function outPar = deflate(varargin)

  addpath(genpath(pwd)); % allow matlab to find files in subfolders

  clearvars -except varargin;
  clearOpenFigures(1:7);

  fontSize=14; lineWidth=2; markerSize=7;
  set(0,'DefaultLineMarkerSize',markerSize);
  set(0,'DefaultLineLineWidth',lineWidth);
  set(0,'DefaultAxesFontSize',fontSize);

  % ---------------- default parameters ----------------
  % Grid and discretization
  par.nd    = 1;                    % number of space dimensions: 1 or 2 (unit square)
  par.xa    = 0; par.xb = 1;        % domain
  par.ya    = 0; par.yb = 1;        % domain in y (2D)
  par.N     = 20;                   % number of grid cells
  par.order = 2;                    % order of accuracy: 2 or 4
  par.bcApproach = 'extrap';        % ghost points for order 4: extrap | cbc1 | cbc

  % Problem
  par.problem = 'trig';             % trig | gaussian | gZeroFBoundary | oneSide
  par.alpha   = 0;                  % solve Delta u - alpha^2 u = f  (alpha=0: Poisson)
  par.omega   = 0;                  % Helmholtz: Delta u + omega^2 u = f (indefinite: use only with gammaLiftHelmholtz or direct solves)
  par.kx    = 1.5;                  % trig: u = cos(pi*kx*x + phase) [* cos(pi*ky*y + phaseY) in 2D]
  par.phase = 0.3;
  par.ky    = 1.25;
  par.phaseY= 0.2;
  par.amp   = 1;                    % gaussian: f = amp*exp(-(beta*(x-x0))^2)
  par.beta  = 20;
  par.x0    = 0.4;
  par.y0    = 0.3;
  par.bOne  = 20;                   % oneSide: u = exp(-bOne*x) [* sin(pi y)]

  % Iteration
  par.solver  = 'jacobi';           % jacobi | gmres
  par.omegaJ  = 2/3;                % damped Jacobi weight
  par.tol     = 1e-10;              % convergence tolerance (relative residual)
  par.maxIt   = 4000;               % maximum number of iterations

  % Deflation
  par.methods    = 'none,devd,devdIt,devdFlux,devdLeft,devdLift,elim'; % comma separated list (also agmres)
  par.numDeflate = 4;               % number of eigenvectors to deflate
  par.eigType    = 'discrete';      % discrete | continuous | coarse
  par.deflateOp  = 0;               % 1 = deflate the forcing with A_h*(sum c_m phi_m) (exact for approximate eigenvectors)
  par.lift       = 'zero';          % lift for devdLift: zero | smooth | compatible1 | compatible | poisson1 | poisson | gamma
  par.liftShift  = 0;               % shift s >= 0 for the Poisson lifts (solves with Delta - s); interior gamma=-s for the gamma lift
  par.gammaDelta = 0.2;             % width of the boundary layer for the gamma lift

  % Output
  par.plotOption = 1;               % 1 = plot
  par.savePlots  = 0;               % 1 = save plots in figDir
  par.figDir     = 'fig';
  par.plotSuffix = '';              % added to the names of saved plots
  par.xMax       = -1;              % >0 : max iteration shown in the residual plot
  par.echo       = 1;

  % ---------------- read command line args ----------------
  temp_par.echo = 0;
  for i = 1 : nargin
    temp_par = assignCommandLineOption( varargin{i}, temp_par, temp_par.echo, 1 );
  end
  par = assignDefaults(temp_par, par);

  if( nargin==0 )
    fprintf('Usage\n');
    fprintf(' deflate -nd=[1|2] -N=<i> -order=[2|4] -bcApproach=[extrap|cbc1|cbc] -problem=[trig|gaussian|gZeroFBoundary] -solver=[jacobi|gmres]\n');
    fprintf('         -omegaJ=<f> -tol=<f> -maxIt=<i> -methods=<list> -numDeflate=<i> -eigType=[discrete|continuous|coarse]\n');
    fprintf('         -lift=[zero|smooth|compatible1|compatible|poisson1|poisson|gamma] -liftShift=<f> -gammaDelta=<f> -alpha=<f> -deflateOp=[0|1]\n');
    fprintf('         -kx=<f> -phase=<f> -plotOption=<i> -savePlots=<i> -plotSuffix=<s> -xMax=<i>\n');
    fprintf(' methods (comma separated): none, devd, devdIt, devdFlux, devdLeft, devdLift, devdLiftIt, elim, agmres\n');
    outPar=0;
    return
  end

  % ---------------- setup ----------------
  grid = setupGrid( par );
  prob = defineProblem( par );
  op   = buildOperator( par, grid, prob );
  ev   = getEigenvectors( par, grid, op, prob );

  % reference solution of the full discrete system
  Uref = op.A\op.R;
  iCheck = sort([grid.iI; grid.ib]);    % interior and boundary points (for errors)
  if( ~isempty(prob.ue) )
    truncErr = max(abs(Uref(iCheck) - prob.ue(grid.x(iCheck),grid.y(iCheck))));
  else
    truncErr = NaN;
  end
  cTrue = grid.weight*(ev.psiExactI'*Uref(grid.iI));   % true coefficients (psi_m,U)_h (exact left eigenvectors)

  % predicted rates for damped Jacobi:  S = I - omegaJ*D^{-1}*Ar with constant D, so mu = 1 - omegaJ*lam2/(-D)
  rates.muAll   = 1 - par.omegaJ*ev.lam2All/(-op.dI(1));
  rates.rhoNone = max(abs(rates.muAll));
  rates.rhoDefl = max(abs(rates.muAll(ev.ND+1:end)));

  % ---------------- solve with each method ----------------
  % common reference for the residuals: norm of b = Pi(0) for the undeflated problem
  parRef = par; parRef.maxIt = 1; parRef.solver = 'jacobi'; parRef.bNormRef = 0;
  outRef = solveMethod( 'none', parRef, grid, op, ev, prob );
  par.bNormRef = outRef.bNorm;

  methods = strsplit(par.methods,',');
  results = cell(length(methods),1);
  for i=1:length(methods)
    results{i} = solveMethod( methods{i}, par, grid, op, ev, prob );
  end

  % ---------------- summary ----------------
  if( par.order==4 ) bcStr=sprintf(' (%s)',par.bcApproach); else bcStr=''; end
  fprintf('\n---- Deflation tests: nd=%d, problem=%s, alpha=%g, N=%d, order=%d%s, solver=%s, omegaJ=%.3g, N_D=%d, eigType=%s, lift=%s, deflateOp=%d ----\n',...
          par.nd,par.problem,par.alpha,par.N,par.order,bcStr,par.solver,par.omegaJ,ev.ND,par.eigType,par.lift,par.deflateOp);
  fprintf('  max |imag(eig(Ar))| = %8.2e, ||Ar-Ar^T||/||Ar|| = %8.2e\n',ev.maxImag,norm(full(op.Ar-op.Ar.'))/norm(full(op.Ar)));
  if( par.nd==1 )
    fprintf('  g=[%g,%g], truncation error |Uref-ue|=%9.2e\n',prob.ga,prob.gb,truncErr);
  else
    gB = prob.g(grid.x(grid.ib),grid.y(grid.ib));
    fprintf('  max|g|=%g, truncation error |Uref-ue|=%9.2e\n',max(abs(gB)),truncErr);
  end
  if( strcmp(par.solver,'jacobi') )
    fprintf('  predicted Jacobi rates: no deflation rho=%.5f, deflating %d modes rho=%.5f\n',rates.rhoNone,ev.ND,rates.rhoDefl);
  end
  fprintf('  %-9s %-7s %6s %10s %10s %11s %11s %11s\n','method','solver','its','rate','res','|u-Uref|','|u-ue|','max|c-cTrue|');
  for i=1:length(results)
    r = results{i};
    nr = length(r.res);
    if( nr>11 )
      rate = (r.res(end)/r.res(end-10))^(1/10);
    else
      rate = NaN;
    end
    errRef = max(abs(r.u(iCheck)-Uref(iCheck)));
    if( ~isempty(prob.ue) )
      errEx = max(abs(r.u(iCheck)-prob.ue(grid.x(iCheck),grid.y(iCheck))));
    else
      errEx = NaN;
    end
    if( r.isDevd )
      cErr = max(abs(r.c - cTrue));
      cStr = sprintf('%11.2e',cErr);
    else
      cErr = NaN;
      cStr = sprintf('%11s','-');
    end
    results{i}.cErr = cErr;
    fprintf('  %-9s %-7s %6d %10.4f %10.2e %11.2e %11.2e %s\n',r.method,r.solver,r.numMatVec,rate,r.res(end),errRef,errEx,cStr);
    results{i}.errRef = errRef;
    results{i}.errEx  = errEx;
    results{i}.rate   = rate;
  end

  if( par.plotOption )
    if( par.savePlots && ~exist(par.figDir,'dir') ) mkdir(par.figDir); end
    plotResults( par, grid, op, ev, results, rates );
  end

  outPar.par     = par;
  outPar.results = results;
  outPar.rates   = rates;
end
