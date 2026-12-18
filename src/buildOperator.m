% ----------------------------------------------------------------------
% Build the full discrete system  A U = R  including the boundary and ghost rows (nd=1 or 2).
%
%   interior rows (iI) : Delta_h U - alpha^2 U = f        (order 2: 3/5-point, order 4: wide 5-point in each direction)
%   boundary rows (ib) : U = g
%   ghost rows    (ig) :
%     order 2                        : third-order extrapolation along the normal, data 0
%     order 4, bcApproach=extrap     : fifth-order extrapolation along the normal, data 0
%     order 4, bcApproach=cbc1       : CBC1 on the first ghost line (as for cbc), extrapolation on the second ghost line
%     order 4, bcApproach=cbc        : at ghost points next to a boundary point that is not a corner of the boundary:
%                                        first ghost line : CBC1  Delta_4h U   = f + alpha^2 g
%                                        second ghost line: CBC2  Delta_2h^2 U = Delta f + alpha^2 f + alpha^4 g
%                                      other ghost points (near the corners): fifth-order extrapolation
%     corner ghost points (2D, both indices outside 0..N): extrapolation in the x-direction
%   The alpha terms are put in the data (not the matrix) so that the boundary rows are the same as for Poisson.
%
% The blocks are
%    [ A_II  A_IB ] [U_I]   [ f_I ]
%    [ A_BI  A_BB ] [U_B] = [  G  ]
%
% op.rowType(k) for each row: 0=interior, 1=Dirichlet, 2=CBC1, 3=CBC2, 4=extrapolation
% op.bpt(k)    : for Dirichlet/CBC rows, the index of the boundary point the condition is applied at
% ----------------------------------------------------------------------
function op = buildOperator( par, grid, prob )

  n   = grid.nTot;
  h   = grid.h;
  N   = grid.N;
  nd  = grid.nd;
  x   = grid.x; y = grid.y;
  I   = grid.I; J = grid.J;
  idx = grid.idx;
  if( nd==1 ) id = @(i,j) idx(i); else id = idx; end

  if( par.order==2 )
    lap1 = [1 -2 1]/h^2;                 off = -1:1;
    ex   = [1 -3 3 -1];
  elseif( par.order==4 )
    lap1 = [-1 16 -30 16 -1]/(12*h^2);   off = -2:2;
    ex   = [1 -5 10 -10 5 -1];
  else
    error('buildOperator: order=%d not implemented',par.order);
  end
  al2 = par.alpha^2 - par.omega^2;          % Delta u - al2 u = f  (Helmholtz: al2 = -omega^2)

  % --- stencils (as lists of [di,dj,coeff]) ---
  lapSt = stencilLap( lap1, off, nd );
  % (D+D-)^2 in 1D, (D+xD-x + D+yD-y)^2 in 2D
  d2 = [1 -2 1]/h^2;
  bihSt = stencilProduct( stencilLap(d2,-1:1,nd), stencilLap(d2,-1:1,nd) );

  rows = []; cols = []; vals = [];
  R = zeros(n,1);
  rowType = zeros(n,1);
  bpt = zeros(n,1);

  % --- interior equations ---
  for k = grid.iI'
    [r,c,v] = rowEntries( k, lapSt, I(k), J(k), id );
    rows = [rows; r; k]; cols = [cols; c; k]; vals = [vals; v; -al2]; %#ok<AGROW>
    R(k) = prob.f(x(k),y(k));
  end

  % --- boundary rows: Dirichlet ---
  for k = grid.ib'
    rows = [rows; k]; cols = [cols; k]; vals = [vals; 1]; %#ok<AGROW>
    R(k) = prob.g(x(k),y(k));
    rowType(k) = 1; bpt(k) = k;
  end

  % --- ghost rows ---
  useCbc  = par.order==4 && strcmp(par.bcApproach,'cbc');
  useCbc1 = par.order==4 && strcmp(par.bcApproach,'cbc1');    % CBC1 on the first ghost line, extrapolation on the second
  if( par.order==4 && ~any(strcmp(par.bcApproach,{'extrap','cbc','cbc1'})) )
    error('buildOperator: unknown bcApproach=[%s]',par.bcApproach);
  end
  inR = @(k) k>=0 & k<=N;
  for k = grid.ig'
    i = I(k); j = J(k);
    ib = i; jb = j; dist = -1;
    if( nd==1 || inR(j) )
      % ghost in the x-direction (or 1D): the normal direction is x
      if( i<0 ) side=-1; ib=0; else side=1; ib=N; end
      dist = abs(i-ib); dirN = 1;
    elseif( inR(i) )
      % ghost in the y-direction
      if( j<0 ) side=-1; jb=0; else side=1; jb=N; end
      dist = abs(j-jb); dirN = 2;
    else
      % corner ghost: extrapolate in the x-direction
      dirN = 1; side = sign(i);
    end
    tangentialInterior = (nd==1) || (dirN==1 && jb>=1 && jb<=N-1) || (dirN==2 && ib>=1 && ib<=N-1);
    if( (useCbc && dist>0 && tangentialInterior) || (useCbc1 && dist==1 && tangentialInterior) )
      kb = id(ib,jb);
      if( dist==1 )
        [r,c,v] = rowEntries( k, lapSt, ib, jb, id );  R(k) = prob.cbc1(x(kb),y(kb));  rowType(k) = 2;
      else
        [r,c,v] = rowEntries( k, bihSt, ib, jb, id );  R(k) = prob.cbc2(x(kb),y(kb));  rowType(k) = 3;
      end
      bpt(k) = kb;
    else
      % extrapolation from the ghost point inward along direction dirN
      m = (0:length(ex)-1)';
      if( dirN==1 ) st = [-side*m, 0*m, ex(:)]; else st = [0*m, -side*m, ex(:)]; end
      [r,c,v] = rowEntries( k, st, i, j, id );
      R(k) = 0; rowType(k) = 4;
    end
    rows = [rows; r]; cols = [cols; c]; vals = [vals; v]; %#ok<AGROW>
  end

  A = sparse(rows,cols,vals,n,n);

  iI = grid.iI; iB = grid.iB;
  op.A   = A;
  op.R   = R;
  op.rowType = rowType;
  op.bpt = bpt;
  op.fI  = R(iI);
  op.G   = R(iB);
  op.AII = A(iI,iI);  op.AIB = A(iI,iB);
  op.ABI = A(iB,iI);  op.ABB = A(iB,iB);
  op.ABBfac = decomposition(op.ABB);
  op.dI  = full(diag(op.AII));          % diagonal of the interior equations (for Jacobi, constant)

  % --- eliminated (reduced) system:  Ar U_I = fEff ---
  op.Ar   = op.AII - op.AIB*(op.ABBfac\op.ABI);
  op.fEff = op.fI  - op.AIB*(op.ABBfac\op.G);

end

% ---------------------------------------------------------------------------
% Matrix entries for row k: stencil st (rows [di,dj,coeff]) centred at (i0,j0)
% ---------------------------------------------------------------------------
function [r,c,v] = rowEntries( k, st, i0, j0, id )
  ns = size(st,1);
  r = k*ones(ns,1); c = zeros(ns,1); v = st(:,3);
  for m=1:ns
    c(m) = id(i0+st(m,1), j0+st(m,2));
  end
end

% Laplacian stencil from a 1D second-derivative stencil
function st = stencilLap( c1, off, nd )
  st = [off(:), zeros(numel(off),1), c1(:)];
  if( nd==2 )
    st = [st; zeros(numel(off),1), off(:), c1(:)];
  end
  st = combine(st);
end

% product of two stencils (composition of the operators)
function st = stencilProduct( a, b )
  st = zeros(size(a,1)*size(b,1),3); m=0;
  for p=1:size(a,1)
    for q=1:size(b,1)
      m=m+1; st(m,:) = [a(p,1)+b(q,1), a(p,2)+b(q,2), a(p,3)*b(q,3)];
    end
  end
  st = combine(st);
end

function st = combine( st )
  [u,~,ic] = unique(st(:,1:2),'rows');
  st = [u, accumarray(ic,st(:,3))];
  st = st(st(:,3)~=0,:);
end
