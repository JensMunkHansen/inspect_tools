function opt = va_arg(opt,varargs)
%function opt = va_arg(varargin)
% splits argument varargin and returns a struct with (name,value) pairs,
% e.g. opt = va_arg(opt,{'a',2,'b',3}) returns
% opt =
%     a: 2
%     b: 3
%
% $Id: jmh_va_arg.m,v 1.2 2011/07/14 10:22:13 jmh Exp $

  if nargin < 1, help(mfilename), error(mfilename), end
  if nargin == 1 && strcmp(opt, 'test'), va_arg_test, clear, return, end

  % Allow introduction of new members in output (default: no)
  allow_new_members = 0;

  % Member names
  names = fieldnames(opt);

  % Un-even number of elements in varargs, last element is assumed to
  % be a bolean indicating whether we allow new members
  if (mod(length(varargs),2)==1)
    allow_new_members = varargs{end};
  end

  for k=1:1:floor(length(varargs)/2)
    eval(['arg','=varargs{',int2str(2*k-1),'};']);
    if ismember(arg,names)
      eval(['opt.',arg,'=varargs{',int2str(2*k),'};']);
    else
      if allow_new_members
        disp(['New struct member ' arg ' introduced']);
        eval(['opt.',arg,'=varargs{',int2str(2*k),'};']);      
      else
        error(['Unknown struct member ' arg]);
      end
    end
  end
end

function va_arg_test
  args = {'a', 1, 'b', 2, 'c', 3};
  opt.a = 0;
  opt.b = 0;
  opt.c = 0;
  opt = va_arg(opt, args);
  
  if ((opt.a ~= cell2mat(args(2))) || (opt.b ~= cell2mat(args(4))) || (opt.c ~= cell2mat(args(6))))
    error 'Should not get here'
  end
end
