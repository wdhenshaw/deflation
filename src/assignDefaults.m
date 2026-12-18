% ----------------------------------------------------------------------
% Merge the user-supplied options in temp_par into the defaults in par.
% (Case-dependent automatic defaults can be added here.)
% ----------------------------------------------------------------------
function par = assignDefaults( temp_par, par )

  names = fieldnames(temp_par);
  for n = 1:length(names)
    name = names{n};
    par.(name) = temp_par.(name);
  end

end
