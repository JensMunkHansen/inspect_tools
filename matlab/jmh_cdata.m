% $Id: jmh_cdata.m,v 1.5 2012/04/18 16:51:53 jmh Exp $
function [cdata xlim1 ylim1] = jmh_cdata(varargin)

  % Defaults
  opt.CurrentAxes = [];
  
  opt = jmh_va_arg(opt,varargin);
  
  if isempty(opt.CurrentAxes)
    opt.CurrentAxes = gca;
  end
  
  hAxis = opt.CurrentAxes;

  hDClist = get(hAxis,'Children');
  
  if isempty(hDClist)
    error('No image associated with current axes');
  end
  hDC = hDClist(1);

  for i=1:length(hDClist)
    if strcmp(get(hDClist(i),'Type'),'image')
      hDC = hDClist(i);
      break;
    end
  end

  cdata = [];
  xlim1  = [];
  ylim1  = [];
  
  if strcmp(get(hDC,'CDataMapping'),'scaled')
    xlim1 = get(hAxis,'XLim');
    ylim1 = get(hAxis,'YLim');
    xdata = get(hDC,'XData');
    ydata = get(hDC,'YData');
    cdata = get(hDC,'CData');
  
    xrange = xdata(end)-xdata(1);
    yrange = ydata(end)-ydata(1);
    a = round((xlim1(1) - xdata(1)) * size(cdata,2) / xrange);
    b = round((ylim1(1) - ydata(1)) * size(cdata,1) / yrange);
    a = max(a,1);
    b = max(b,1);
    b = min(b,size(cdata,1));
    a = min(a,size(cdata,2));
    na = floor((xlim1(2) - xlim1(1)) * size(cdata,2) / xrange);
    nb = floor((ylim1(2) - ylim1(1)) * size(cdata,1) / yrange);
    nb = min(nb,size(cdata,1)-1);
    na = min(na,size(cdata,2)-1);

    if (nb<1)
      b_low = max(b+nb,1);
      b_high = b;
    else
      b_low = b;
      b_high = b + nb;
    end
    
    a_low = a;
    a_high = a+na;

    % b_low = b;
    % b_high = b+nb;
    % a_low = a;
    % a_high = a+na;
    
    cdata = cdata(b_low:b_high,a_low:a_high);
  end
  
end
