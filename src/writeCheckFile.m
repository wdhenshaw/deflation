% ----------------------------------------------------------------------
% Return the lines of a check file for one run of deflate (and optionally write them to a file).
%
% Format:
%   % <case name>: <options>
%   <method>  its=<i>  errRef=<e>  cErr=<e>
% ----------------------------------------------------------------------
function lines = writeCheckFile( caseName, options, outPar, fileName )

  lines = {};
  lines{end+1} = sprintf('%% %s: %s', caseName, strjoin(options,' '));
  for i=1:length(outPar.results)
    r = outPar.results{i};
    lines{end+1} = sprintf('%-9s its=%d errRef=%.3e cErr=%.3e', r.method, r.numMatVec, r.errRef, r.cErr);
  end

  if( nargin>=4 && ~isempty(fileName) )
    fid = fopen(fileName,'w');
    fprintf(fid,'%s\n',lines{:});
    fclose(fid);
  end
end
