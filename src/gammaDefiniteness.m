% ----------------------------------------------------------------------
% Definiteness of the gamma-lift operator for Helmholtz (Delta u + omega^2 u = f) in 1D or 2D:
%     L_gamma = Delta_h + gamma(x),   gamma = omega^2 at the boundary, -s in the interior, layer width delta.
% Prints the smallest eigenvalue of -L_gamma (reduced operator, homogeneous boundary rows), scaled by pi^2,
% as a function of delta/lambda (lambda = 2 pi/omega). The lift problem is definite when it is positive.
%
%   gammaDefiniteness( nd, order, bcApproach, N, omegas, sFactors )
%     sFactors : interior gamma = -sFactor*omega^2
% ----------------------------------------------------------------------
function gammaDefiniteness( nd, order, bcApproach, N, omegas, sFactors )

  if( nargin<1 ) nd=1; end
  if( nargin<2 ) order=2; end
  if( nargin<3 ) bcApproach='extrap'; end
  if( nargin<4 ) N=200; end
  if( nargin<5 ) omegas=[20 50]; end
  if( nargin<6 ) sFactors=[0 1]; end

  par.nd=nd; par.order=order; par.bcApproach=bcApproach; par.N=N;
  par.xa=0; par.xb=1; par.ya=0; par.yb=1; par.alpha=0; par.omega=0;
  par.problem='gaussian'; par.beta=20; par.amp=1; par.x0=0.4; par.y0=0.3;
  grid = setupGrid( par );
  prob = defineProblem( par );
  op   = buildOperator( par, grid, prob );     % Laplacian, homogeneous ghost rows (extrap) or CBC rows
  Ar0  = full(op.Ar);
  iI   = grid.iI;

  ratios = [0.1 0.25 0.4 0.5 0.6 0.7 0.8 1.0 1.25 1.5];
  fprintf('\n--- gamma-lift definiteness: nd=%d, order=%d (%s), N=%d: min eig of -(Delta_h+gamma) / pi^2 ---\n',nd,order,bcApproach,N);
  fprintf('%8s %6s %8s |',' omega','s/w^2','PPW');
  fprintf(' d/lam=%4.2f',ratios); fprintf('\n');
  for omega=omegas
    lam = 2*pi/omega;
    for sf=sFactors
      par.liftShift = sf*omega^2;
      line = sprintf('%8g %6g %8.1f |',omega,sf,lam/grid.h);
      for r=ratios
        par.gammaDelta = r*lam;
        gam = gammaFunction( par, grid, omega^2 );
        Ag = Ar0 + diag(gam(iI));
        mu = min(real(eig(-Ag)));
        line = [line sprintf(' %10.2f',mu/pi^2)]; %#ok<AGROW>
      end
      fprintf('%s\n',line);
    end
  end
  fprintf('(-Delta alone: smallest eigenvalue/pi^2 = %.2f; positive entries = definite)\n', min(real(eig(-Ar0)))/pi^2);
end
