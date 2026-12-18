% ----------------------------------------------------------------------
% Fixed-point iteration  v <- Pi(v)
%
%  res(k) = ||Pi(v_k) - v_k|| / bNorm   (= ||b - (I-S) v_k||/bNorm)
%  postFcn(v) : optional function applied after each step (e.g. deflate the iterate)
% ----------------------------------------------------------------------
function [v,res] = fixedPoint( Pi, v0, maxIt, tol, bNorm, postFcn )

  if( nargin<6 ) postFcn=[]; end

  v = v0;
  res = zeros(maxIt,1);
  for k=1:maxIt
    vn = Pi(v);
    if( ~isempty(postFcn) ) vn = postFcn(vn); end
    res(k) = norm(vn-v)/bNorm;      % change in the iterate (after any deflation of the iterate)
    v = vn;
    if( res(k) < tol ) break; end
  end
  res = res(1:k);

end
