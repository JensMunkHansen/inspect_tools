function st = jmh_scale_image(varargin)
  %
  % st = jmh_scale_image(options)
  %
  % Scale the image using the histogram of the pixel values. The method
  % assumes values are all negative. Options are string-arguments
  % pairs, where the strings equal any of the folowing
  %
  % CurrentAxes Axis used for getting the image (default: gca)
  % Threshold   Cut-off value for (default: -120)
  % nBins       (default: 120)
  % DynRange (default: 60)
  % Method       any of the following,
  %              'None', 'Histogram', 'Median', or 'Mean' (default: 'Median')
  % HistLow      (default: 0.005)
  % HistHigh     (default: 0.995)
  % Sticky       (default: false), when true the image are unchanged
  %
  % $Id: jmh_scale_image.m,v 1.7 2012/05/09 07:28:29 jmh Exp $
  %

  % Defaults
  opt.CurrentAxes  = [];
  opt.Threshold    = -120;
  opt.nBins        =  120;
  opt.DynRange     = 60;
  opt.Method       = 'Range'; % Histogram
                              %  opt.Method       = 'Histogram';
  opt.HistLow      = 0.005;
  opt.HistHigh     = 0.995;
  opt.Sticky       = false;

  % For user defined limits
  opt.High         = 0;
  opt.Low          = -60;

  opt = jmh_va_arg(opt,varargin);

  if isempty(opt.CurrentAxes)
    opt.CurrentAxes = gca;
  end

  hDClist = get(opt.CurrentAxes,'Children');

  hDC = hDClist(1);

  for i=1:length(hDClist)
    if strcmp(get(hDClist(i),'Type'),'image')
      hDC = hDClist(i);
      break;
    end
  end


  ud = get(opt.CurrentAxes,'UserData');

  if isempty(ud)
    % Original CData
    ud.cdata = jmh_cdata('CurrentAxes',opt.CurrentAxes);
    ud.clim = get(opt.CurrentAxes,'CLim');
    set(opt.CurrentAxes,'UserData',ud)
  end

  cdata = ud.cdata;

  cdata(cdata<opt.Threshold) = opt.Threshold;

  [count centers] = hist(cdata(:),opt.nBins);
  count = count/prod(size(cdata));
  csum = cumsum(count);

  if ~strcmpi(opt.Method,'None')
    if (strcmpi(opt.Method,'Histogram') || strcmpi(opt.Method,'Quantiles'))
      [dummy low]  = find(csum > opt.HistLow,1,'first');
      [dummy high] = find(csum > opt.HistHigh,1,'first');
      st.Low  = centers(low);
      st.High = centers(high);
    elseif (strcmpi(opt.Method,'Range') || (strcmpi(opt.Method,'Median')))
      [dummy center]  = find(csum > 0.5,1,'first');
      st.High = min(0,centers(center) + opt.DynRange/2);
      st.Low  = centers(center) - opt.DynRange/2;
    elseif (strcmpi(opt.Method,'User'))
      st.High = opt.High;
      st.Low  = opt.Low;
    else
      avg = sum(count.*centers)/sum(count);
      [dummy center]  = find(centers > avg,1,'first');
      st.High = min(0,centers(center) + opt.DynRange/2);
      st.Low  = centers(center) - opt.DynRange/2;
    end

    st.range = st.High - st.Low;

    cdata = cdata - (opt.DynRange - st.range)/2;

    clim = [-opt.DynRange 0];
  else
    cdata = ud.cdata;
    clim  = ud.clim;
  end

  if ~opt.Sticky
    set(hDC,'CData',cdata);
    set(opt.CurrentAxes,'CLim',clim);
  end
end
