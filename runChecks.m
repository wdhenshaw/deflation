% ----------------------------------------------------------------------
% Regression tests for deflate.m
%
%   runChecks              : run all cases and compare with the saved check files in check/
%   runChecks -replace=1   : run all cases and save new check files (after a deliberate change or a new case)
%   runChecks -itsTol=1    : allow iteration counts to differ by this much (default 0)
%
% Each case stores, for every method: the number of iterations, the max error against the direct solution of the
% full discrete system (errRef), and the max error in the deflation coefficients (cErr).
% Iteration counts are compared exactly (up to itsTol). Errors are compared with a relative tolerance relTol,
% except that two values both below absTol (round-off level) are considered equal.
% ----------------------------------------------------------------------
function numFailed = runChecks( varargin )
% Cases are {name, options} for deflate, or {name, @fn, options} for the Helmholtz lift routines
% (gammaLiftHelmholtz, localLiftHelmholtz), whose results are stored as: lift name, GMRES iterations, max|Ug|, coefficient error.

  addpath(genpath(pwd));

  par.replace = 0;
  par.itsTol  = 0;
  par.relTol  = 1e-2;
  par.absTol  = 1e-11;
  for i = 1 : nargin
    par = assignCommandLineOption( varargin{i}, par, 0 );
  end
  checkDir = 'check';
  if( ~exist(checkDir,'dir') ) mkdir(checkDir); end

  % ---------------- the cases (one per documented finding, see doc/deflationTests.tex) ----------------
  P1 = {'-N=20','-numDeflate=4'};
  P2 = {'-nd=2','-N=20','-numDeflate=4'};
  cases = {
    { 'o2TrigJacobi',          [P1, {'-methods=none,devd,devdIt,devdFlux,devdLeft,devdLift,elim','-maxIt=2500'}] }
    { 'o2TrigGmres',           {'-N=100','-numDeflate=6','-solver=gmres','-methods=none,devd,devdLeft,devdLift,elim,agmres'} }
    { 'o2TrigCoarseDeflateOp', [P1, {'-eigType=coarse','-deflateOp=1','-methods=devd,devdLeft,devdLift'}] }
    { 'o4CbcGZeroFBoundary',   [P1, {'-order=4','-bcApproach=cbc','-problem=gZeroFBoundary','-methods=none,devd,devdLeft,devdLift,elim'}] }
    { 'o4ExtrapGaussian',      [P1, {'-order=4','-bcApproach=extrap','-problem=gaussian','-methods=devd,devdIt,devdLeft,devdLift'}] }
    { 'o4ExtrapTrigCompatible',[P1, {'-order=4','-bcApproach=extrap','-lift=compatible','-methods=devdLeft,devdLift'}] }
    { 'o4CbcAlpha5Poisson1',   [P1, {'-order=4','-bcApproach=cbc','-alpha=5','-lift=poisson1','-methods=devdLeft,devdLift'}] }
    { 'o4CbcAlpha5Poisson',    [P1, {'-order=4','-bcApproach=cbc','-alpha=5','-lift=poisson','-methods=devdLift'}] }
    { 'o4ExtrapAlpha20Shift',  [P1, {'-order=4','-bcApproach=extrap','-alpha=20','-lift=poisson','-liftShift=200','-methods=devdLift'}] }
    { 'o4ExtrapAlpha5PoissonLiftIt', [P1, {'-order=4','-bcApproach=extrap','-alpha=5','-lift=poisson','-methods=devdIt,devdLift,devdLiftIt'}] }
    { 'o4CbcAlpha5GammaLift',     [P1, {'-order=4','-bcApproach=cbc','-alpha=5','-lift=gamma','-gammaDelta=0.2','-methods=devdLift'}] }
    { 'o4ExtrapAlpha20GammaLiftIt',[P1, {'-order=4','-bcApproach=extrap','-alpha=20','-lift=gamma','-gammaDelta=0.2','-methods=devdLift,devdLiftIt'}] }
    { 'o4Cbc1Trig',               [P1, {'-order=4','-bcApproach=cbc1','-methods=devdLeft,devdLift,devdLiftIt'}] }
    { 'o2TrigSmoothLift',         [P1, {'-lift=smooth','-methods=devdLift'}] }
    { 'o4ExtrapTrigCompatible1',  [P1, {'-order=4','-bcApproach=extrap','-lift=compatible1','-methods=devdLift,devdLiftIt'}] }
    { 'o2TrigContinuous',         [P1, {'-eigType=continuous','-methods=devd,devdLeft,devdIt'}] }
    { 'o2GaussianCoarseIt',       [P1, {'-problem=gaussian','-eigType=coarse','-methods=devdLeft,devdIt'}] }
    { 'o4ExtrapCoarseAgmres',     {'-N=100','-numDeflate=6','-order=4','-bcApproach=extrap','-eigType=coarse','-solver=gmres','-methods=agmres,agmresLift'} }
    { 'o4ExtrapAlpha5AgmresPoissonLift', {'-N=100','-numDeflate=6','-order=4','-bcApproach=extrap','-alpha=5','-lift=poisson','-solver=gmres','-methods=agmres,agmresLift'} }
    { 'o4ExtrapOneSide',          [P1, {'-order=4','-bcApproach=extrap','-problem=oneSide','-lift=compatible','-methods=devd,devdLift,devdLiftIt'}] }
    % Helmholtz lift routines (omega>0)
    { 'helmGammaLift',  @gammaLiftHelmholtz, {'-nd=1','-N=100','-order=4','-bcApproach=extrap','-omega=30','-deltas=[0.25 0.6]'} }
    { 'helmLocalLift',  @localLiftHelmholtz, {'-nd=1','-N=100','-order=4','-bcApproach=extrap','-omega=30','-problem=oneSide','-sides=left','-widths=[0.25 0.5]'} }
    % 2D (unit square)
    { 'sq_o2TrigJacobi',       [P2, {'-order=2','-methods=none,devd,devdLeft,devdLift,elim','-maxIt=2500'}] }
    { 'sq_o4CbcGZeroFBoundary',[P2, {'-order=4','-bcApproach=cbc','-problem=gZeroFBoundary','-methods=devd,devdLeft,devdLift'}] }
    { 'sq_o4ExtrapTrig',       [P2, {'-order=4','-bcApproach=extrap','-methods=devdLeft,devdLift','-maxIt=2500'}] }
    { 'sq_o4CbcAlpha5Poisson', [P2, {'-order=4','-bcApproach=cbc','-alpha=5','-lift=poisson','-methods=devdLeft,devdLift'}] }
    { 'sq_o4ExtrapAlpha5PoissonLiftIt', [P2, {'-order=4','-bcApproach=extrap','-alpha=5','-lift=poisson','-methods=devdLiftIt'}] }
    { 'sq_o4CbcAlpha5GammaLift', [P2, {'-order=4','-bcApproach=cbc','-alpha=5','-lift=gamma','-gammaDelta=0.2','-methods=devdLift'}] }
    { 'sq_o4Cbc1GZeroFBoundary', [P2, {'-order=4','-bcApproach=cbc1','-problem=gZeroFBoundary','-methods=devdLeft,devdLift'}] }
    { 'sq_o4CbcGmres',         {'-nd=2','-N=40','-numDeflate=10','-order=4','-bcApproach=cbc','-solver=gmres','-methods=none,devdLeft,devdLift,agmres,agmresLift'} }
  };

  numFailed = 0;
  fprintf('\n--------------- deflate regression tests (replace=%d) ---------------\n',par.replace);
  for ic=1:numel(cases)
    name = cases{ic}{1};
    if( isa(cases{ic}{2},'function_handle') )
      % a Helmholtz lift routine: fn(opts{:}) returns a cell array of structs (name, its, Ugmax, cErr)
      fn = cases{ic}{2}; caseOpts = cases{ic}{3};
      evalc('res = fn(caseOpts{:});');
      outPar.results = cellfun(@liftResult, res, 'UniformOutput',false);
      caseOpts = [{func2str(fn)}, caseOpts];
    else
      caseOpts = cases{ic}{2};
      opts = [caseOpts, {'-plotOption=0'}];
      evalc('outPar = deflate(opts{:});');          % run quietly
    end
    lines = writeCheckFile( name, caseOpts, outPar );
    fileName = sprintf('%s/%s.check',checkDir,name);

    if( par.replace )
      writeCheckFile( name, caseOpts, outPar, fileName );
      fprintf('  %-24s : saved %s\n',name,fileName);
      continue;
    end

    if( ~exist(fileName,'file') )
      fprintf('  %-24s : ** no check file (run runChecks -replace=1)\n',name);
      numFailed = numFailed+1;
      continue;
    end
    saved = strsplit(strtrim(fileread(fileName)),newline);
    [ok,msg] = compareLines( lines, saved, par );
    if( ok )
      fprintf('  %-24s : passed\n',name);
    else
      fprintf('  %-24s : ** FAILED **\n%s',name,msg);
      numFailed = numFailed+1;
    end
  end
  if( ~par.replace )
    if( numFailed==0 )
      fprintf('All %d cases passed.\n',numel(cases));
    else
      fprintf('%d of %d cases FAILED.\n',numFailed,numel(cases));
    end
  end
end

% ---------------------------------------------------------------------------
% Convert a result of the Helmholtz lift routines to the check-file fields.
function r = liftResult( q )
  its = 0;
  if( isfield(q,'its') && ~isnan(q.its) ) its = q.its; end
  r = struct('method',strrep(q.name,' ','_'),'numMatVec',its,'errRef',q.Ugmax,'cErr',q.cErr);
end

% ---------------------------------------------------------------------------
function [ok,msg] = compareLines( lines, saved, par )
  ok = 1; msg = '';
  lines = lines(2:end); saved = saved(2:end);       % skip the comment line
  if( numel(lines)~=numel(saved) )
    ok = 0; msg = sprintf('    number of methods differs: %d (now) vs %d (saved)\n',numel(lines),numel(saved)); return;
  end
  for i=1:numel(lines)
    a = parseLine(lines{i}); b = parseLine(saved{i});
    if( ~strcmp(a.method,b.method) )
      ok = 0; msg = [msg sprintf('    method %s vs %s\n',a.method,b.method)]; continue;
    end
    if( abs(a.its-b.its) > par.itsTol )
      ok = 0; msg = [msg sprintf('    %-9s its=%d (saved %d)\n',a.method,a.its,b.its)];
    end
    for f={'errRef','cErr'}
      x = a.(f{1}); y = b.(f{1});
      if( isnan(x) && isnan(y) ) continue; end
      if( max(abs(x),abs(y)) < par.absTol ) continue; end
      if( abs(x-y) > par.relTol*max(abs(x),abs(y)) )
        ok = 0; msg = [msg sprintf('    %-9s %s=%.3e (saved %.3e)\n',a.method,f{1},x,y)];
      end
    end
  end
end

% ---------------------------------------------------------------------------
function r = parseLine( line )
  t = regexp(line,'^(\S+)\s+its=(\d+)\s+errRef=(\S+)\s+cErr=(\S+)','tokens','once');
  r.method = t{1};
  r.its    = str2double(t{2});
  r.errRef = str2double(t{3});
  r.cErr   = str2double(t{4});
end
