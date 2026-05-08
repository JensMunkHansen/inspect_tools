% $Id: jmh_shrink_outer.m,v 1.3 2012/05/09 07:28:19 jmh Exp $
function jmh_shrink_outer(varargs)
  if nargin == 1
    hAxis = varargs{1};
  else
    hAxis = gca;
  end
  
  old_pos = get(hAxis, 'OuterPosition');
  new_pos = old_pos - ...
      get(hAxis, 'TightInset') * [-1 0 1 0; 0 -1 0 1; 0 0 1 0; 0 0 0 1];

  set(hAxis,'Position', new_pos);


end

% 1x4 4x4
