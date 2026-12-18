% ----------------------------------------------------------------------
% Eigenvectors used for deflation.
%
% The discrete eigenproblem with homogeneous boundary rows is
%     A_II phi_I + A_IB phi_B = -lam2 phi_I,     A_BI phi_I + A_BB phi_B = 0,
% so phi_I is an eigenvector of the reduced operator Ar (Schur complement) and
% phi_B = -A_BB^{-1} A_BI phi_I.
%
% Left eigenvectors: psi_I is a left eigenvector of Ar, and the extended vector
%     psi_B = -A_BB^{-T} A_IB^T psi_I
% gives  psi^T [f_I; G] = psi_I^T fEff  (left eigenvector of the pencil (A, diag(I,0))).
%
% Normalization (inner product (u,v)_h = h sum_I u v):
%     (phi_m,phi_m)_h = 1,   (psi_m,phi_m)_h = 1.
%
% eigType:
%   discrete   : eigenvectors of Ar
%   continuous : sin(m pi x) sampled on the grid, continuous eigenvalues (approximate eigenvectors)
%   coarse     : discrete eigenvectors on a grid with N/2 cells, interpolated (spline) to this grid
%
% Also returned (for diagnostics, always from the exact discrete problem):
%   ev.lam2All  : all discrete eigenvalues (sorted)
%   ev.psiExactI: exact discrete left eigenvectors for the first ND modes (for the true coefficients)
% ----------------------------------------------------------------------
function ev = getEigenvectors( par, grid, op, prob )

  w  = grid.weight;
  iI = grid.iI; iB = grid.iB;
  ND = par.numDeflate;

  [V,lam2,VL,maxImag] = discreteEigenvectors( op.Ar );

  % complete clusters of (nearly) equal eigenvalues (repeated eigenvalues occur in 2D)
  ND = min(ND,length(lam2));
  while( ND<length(lam2) && abs(lam2(ND+1)-lam2(ND)) <= 1e-8*abs(lam2(ND)) )
    ND = ND+1;
  end
  if( ND~=par.numDeflate )
    fprintf('getEigenvectors: numDeflate increased from %d to %d to complete a cluster of equal eigenvalues\n',par.numDeflate,ND);
  end

  % normalize the exact vectors
  [V,VL] = normalize( V, VL, w );
  lam2Discrete = lam2;
  ev.psiExactI = VL(:,1:ND);
  ev.clusterND = ND;
  ev.maxImag   = maxImag;

  switch par.eigType
    case 'discrete'
      phiI = V(:,1:ND);
      psiI = VL(:,1:ND);
    case 'continuous'
      xI = grid.x(iI);
      L  = par.xb-par.xa;
      if( grid.nd==1 )
        m  = 1:ND;
        phiI = sin( pi*(xI-par.xa)*m/L );
        lam2 = (pi*m'/L).^2 + par.alpha^2 - par.omega^2;   % continuous eigenvalues (shifted)
      else
        % sin(m pi x) sin(n pi y), ordered by m^2+n^2 (within a cluster the basis may differ from the discrete one)
        yI = grid.y(iI);
        M = ceil(sqrt(ND))+3;
        [mm,nn] = ndgrid(1:M,1:M);
        k2 = mm(:).^2 + nn(:).^2;
        [k2,perm] = sort(k2); mm = mm(perm); nn = nn(perm);
        phiI = zeros(length(iI),ND);
        for q=1:ND
          phiI(:,q) = sin(pi*mm(q)*(xI-par.xa)/L).*sin(pi*nn(q)*(yI-par.ya)/L);
        end
        lam2 = pi^2*k2(1:ND)/L^2 + par.alpha^2 - par.omega^2;
      end
      psiI = phiI;                   % use the same vectors as "left" eigenvectors
    case 'coarse'
      if( grid.nd~=1 ) error('eigType=coarse is only implemented in 1D'); end
      if( mod(par.N,2)~=0 ) error('eigType=coarse requires N even'); end
      parC = par; parC.N = par.N/2; parC.eigType = 'discrete';
      gridC = setupGrid( parC );
      opC   = buildOperator( parC, gridC, prob );
      evC   = getEigenvectors( parC, gridC, opC, prob );
      % interpolate from the coarse interior and boundary points (phi=0 on the boundary);
      % psi is interpolated from the interior points only (its extended boundary entries scale like 1/h^2)
      xI  = grid.x(iI);
      iIb = sort([gridC.iI; gridC.ib]);
      phiI = interp1( gridC.x(iIb), evC.phi(iIb,:), xI, 'spline' );
      psiI = interp1( gridC.x(gridC.iI), evC.psiI, xI, 'spline', 'extrap' );
      lam2 = evC.lam2;               % coarse-grid eigenvalues
    otherwise
      error('getEigenvectors: unknown eigType=[%s]',par.eigType);
  end
  [phiI,psiI] = normalize( phiI, psiI, w );

  ev.lam2All = lam2Discrete;         % all discrete eigenvalues (for rate predictions)
  ev.ND   = ND;
  ev.lam2 = lam2(1:ND);
  ev.phiI = phiI;
  ev.psiI = psiI;

  % extended vectors (homogeneous boundary and ghost values)
  n = grid.nTot;
  ev.phi = zeros(n,ND);
  ev.psi = zeros(n,ND);
  ev.phi(iI,:) = ev.phiI;
  ev.phi(iB,:) = -(op.ABBfac\(op.ABI*ev.phiI));
  ev.psi(iI,:) = ev.psiI;
  ev.psi(iB,:) = -(op.ABB.')\(op.AIB.'*ev.psiI);

end

% ---------------------------------------------------------------------------
% Right and left eigenvectors of Ar, sorted by lam2 = -eigenvalue (increasing).
% The left eigenvectors are the columns of inv(V)^T, so they are biorthogonal to V also
% within clusters of repeated eigenvalues.
% ---------------------------------------------------------------------------
function [V,lam2,VL,maxImag] = discreteEigenvectors( Ar )
  Ar = full(Ar);
  [V,D] = eig(Ar);
  d = diag(D);
  maxImag = max(abs(imag(d)));
  lam2 = -real(d);
  [lam2,perm] = sort(lam2);
  V = real(V(:,perm));
  % Orthonormalize the eigenvectors within each cluster of (nearly) equal eigenvalues. eig returns an arbitrary,
  % generally non-orthogonal, basis of a repeated eigenspace when Ar is not exactly symmetric (e.g. asymmetry
  % at round-off level), and projecting with such a basis gives wrong coefficients.
  n = length(lam2); m = 1;
  while( m<=n )
    q = m;
    while( q<n && abs(lam2(q+1)-lam2(m)) <= 1e-8*abs(lam2(m)) ) q = q+1; end
    if( q>m )
      [Q,~] = qr(V(:,m:q),0);
      V(:,m:q) = Q;
    end
    m = q+1;
  end
  VL = inv(V).';
end

% ---------------------------------------------------------------------------
% (phi_m,phi_m)_h = 1 and (psi_m,phi_m)_h = 1, with a fixed sign for phi_m
% ---------------------------------------------------------------------------
function [phi,psi] = normalize( phi, psi, w )
  for m=1:size(phi,2)
    % sign convention: phi > 0 at the first interior point (as for sin(m pi x))
    sgn = sign(phi(1,m)); if( sgn==0 ) sgn=1; end
    phi(:,m) = sgn*phi(:,m)/sqrt( w*(phi(:,m)'*phi(:,m)) );
    psi(:,m) = psi(:,m)/( w*(psi(:,m)'*phi(:,m)) );
  end
end
