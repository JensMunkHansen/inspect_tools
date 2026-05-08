function st = inspect_fwhm(varargin)
  %function st = inspect_fwhm(options)
  %
  % Select a region using the mouse in an image. A struct
  % containing the minimum and maximum value, the mean, the cystic
  % resolution CTR_20, and fwhm is returned. Optionally, the
  % clutter level and clutter energy to total energy ratio can also
  % be returned. Options are given as string-argument pairs
  %
  % options:
  %       'mode'      'circle' or 'box' (default: 'box')
  %       'coord'     display coordinates (default: 1)
  %       'log'       logarithmic data, 20*log(ratio) (default: 0)
  %       'nover'     oversampling used for FWHM interpolation (default: 4)
  %       'script'    enable scripting, rectangle option must be set (default: 0)
  %       'rect'      rectangle used for inspection, when script is enabled
  %       'interp'    interpolation used (default: 'spline'),
  %                   values similar to interp1
  %       'show'      show ellipsis used
  %       'color'     color to show 'k' or 'y' (default: 'y')
  %       'fh'        figure handle
  %       'ih'        image handle
  %       'ctr'       Clutter energy total energy ratio (default: false)
  %       'clutter'   Clutter as function of radius (default: false)
  %
  % $Id: inspect_fwhm.m,v 1.53 2018/04/22 11:13:42 jmh Exp $
  %

  if (length(varargin) > 0)
    if strcmpi(varargin{1}, 'test')
      st = inspect_fwhm_test(varargin{2:end});
      return;
    end
  end

  % Defaults
  opt.mode              = 'box'; % This is checked for in inspec_fwhm_do
  opt.coord             = 1;
  opt.log               = 1;
  opt.script            = 0;
  opt.rect              = [];
  opt.nover             = 4;
  opt.interp            = 'spline';
  opt.show              = 0;
  opt.color             = 'y';
  opt.fh                = [];
  opt.ih                = [];
  % Entire CTR plot
  opt.ctr               = false;
  opt.clutter           = false;

  % CTR_{R=20dB}
  opt.cystic_resolution = false;
  opt.ctr_limit         = 20; % dB

  opt = va_arg(opt, varargin);

  opt.have_image_toolbox = license('test', 'image_toolbox');
  
  if ~opt.script
    fprintf('Select region using the mouse\n')
    if opt.coord
      rect = rubberband('-return=rectangle',sprintf('-mode=%s',opt.mode),...
                        '-anim=xor','-coord',sprintf('-color=%s',opt.color));
    else
      rect = rubberband('-return=rectangle',sprintf('-mode=%s',opt.mode),...
                        '-anim=xor',sprintf('-color=%s',opt.color));
    end
  else
    rect = opt.rect;
  end

  if isempty(opt.fh)
    hFigure = get(0, 'CurrentFigure');
  else
    hFigure = opt.fh;
  end

  if isempty(hFigure)
    error('Can not determine current figure');
  end

  % Original 'NextPlot', 'CurrentAxes'
  opt.CurrentAxes = get(hFigure,'CurrentAxes');

  % Find axis for non-Colorbar image
  tem = get(hFigure, 'Children');
  for i=1:length(tem)
    if strcmpi(get(tem(i),'Tag'),'')
      hAxis = tem(i);
    end
  end

  st = inspect_fwhm_do(rect,hAxis,opt);
  set(hFigure,'CurrentAxes',opt.CurrentAxes);
end

function st = inspect_fwhm_do(rect,hAxis,opt)

  if ~opt.have_image_toolbox && strcmp(opt.mode,'circle')
    warning('Circle option requires image toolbox - reverting to rect');
    opt.mode = 'box';
  end
    
  if isempty(opt.ih)
    hDClist = get(hAxis,'Children');

    hDC = hDClist(1);

    for i=1:length(hDClist)
      if strcmpi(get(hDClist(i),'Type'),'image')
        hDC = hDClist(i);
        break;
      end
    end
  else
    hDC = opt.ih;
  end

  if ~strcmpi(get(hDC,'Type'),'image')
    error('Figure must contain an image')
  end

  % Coordinates on axes
  xdata = get(hDC,'XData');
  ydata = get(hDC,'YData');

  % Range on axes
  xrange = xdata(end)-xdata(1);
  yrange = ydata(end)-ydata(1);

  cdata = get(hDC,'CData');

  % Size in pixels
  [ny nx] = size(cdata);

  if any([nx ny]<2)
    error('Too small an image');
  end

  % Rectangular contour surrounding region - pixels
  x = nx*(rect(1) - xdata(1))/xrange;
  y = ny*(rect(2) - ydata(1))/yrange;

  dx = (nx-1)*rect(3)/xrange;
  dy = (ny-1)*rect(4)/yrange;

  if (strcmpi(opt.mode,'circle'))
    hEllipse = imellipse(hAxis,rect);
    api = iptgetapi(hEllipse);
    api.setResizable(false);
    fcn = makeConstrainToRectFcn('imellipse',rect(1)+[0 rect(3)], rect(2)+[0 ...
                        rect(4)]);
    setPositionConstraintFcn(hEllipse,fcn);

    tmp = getVertices(hEllipse);
    r = ny*(tmp(:,2)-ydata(1))./yrange;
    c = nx*(tmp(:,1)-xdata(1))./xrange;

    if ~opt.show
      delete(hEllipse);
    end
  elseif strcmpi(opt.mode,'box')

    % Contour surrounding region (UL, LL, LR, UR)
    r = [floor(y) ceil(y+dy)  ceil(y+dy) floor(y)];
    c = [floor(x) floor(x)   ceil(x+dx)  ceil(x+dx)];

    if opt.show
      hRect = imrect(hAxis,rect);
      api = iptgetapi(hRect);
      api.setResizable(false);
      fcn = makeConstrainToRectFcn('imrect',rect(1)+[0 rect(3)], rect(2)+[0 ...
                          rect(4)]);
      setPositionConstraintFcn(hRect,fcn);
    end
  end

  if license('test', 'image_toolbox')
    % Mask for extracting region (works for both box and circle)
    mask = roipoly(cdata,c,r);
  else
    if strcmpi(opt.mode,'circle')
      % You should not reach this point 
      error('Image Toolbox is needed for roipoly');
    else
      mask = logical(zeros(size(cdata)));
      mask(min(r(1:2)):max(r(1:2)), min(c(2:3)):max(c(2:3))) = 1;
    end
  end

  % Global 1D indices of mask
  ixy = find(mask>0);

  % Data inside mask
  roi =  cdata(mask(:));

  st.mean = mean(roi(:));
  st.var = var(roi(:));
  st.min = min(roi(:));
  [st.max imax] = max(roi(:));

  % Global indices
  j = 1:size(cdata,1);
  i = 1:size(cdata,2);

  js = ndgrid(j,i);
  is = meshgrid(i,j);

  % Global indices of masked pixels (inside selected region)
  is = is(mask(:));
  js = js(mask(:));

  % Sub-indices of mask
  [subiy subix] = ind2sub([ny nx],ixy);

  % Position of maximum (one-dimensional)
  subixmax = is(imax);
  subiymax = js(imax);

  % Position of maximum
  st.x = (subixmax-1)*xrange/(nx-1) + xdata(1);
  st.y = (subiymax-1)*yrange/(ny-1) + ydata(1);

  % FWHM x-direction

  % Find row
  subirow = find(subiy == subiymax);

  % One-dimensional indices for data on this row
  irow = sub2ind([ny nx], subiy(subirow), subix(subirow));

  % Extract data for this row
  rowdata = cdata(irow);
  nrowdata = length(rowdata);

  % Interpolate data
  rowdata = ...
      interp1(0:opt.nover:opt.nover*(nrowdata-1),rowdata,...
              0:1:opt.nover*(nrowdata-1),opt.interp);

  if isempty(rowdata)
    help(mfilename), error('No data found in specified region')
  end

  if opt.log
    ifwhm_rowx = find(rowdata <= (st.max+20*log10(0.5)));
  else
    ifwhm_rowx = find(rowdata <= st.max*0.5);
  end

  % Find maximum
  [~,irow_maxx] = max(rowdata);

  % Distances of elements outside half maximum
  dists = ifwhm_rowx - irow_maxx;

  % Allow for asymmetric data
  st.fwhm_x = abs(xrange)/nx*(min(dists(dists>0)) -max(dists(dists<0)))/opt.nover;

  % FWHM y-direction

  % Find column
  subicol = find(subix == subixmax);
  icol = sub2ind(size(cdata), subiy(subicol), subix(subicol));

  coldata = cdata(icol);
  ncoldata = length(coldata);
  coldata = interp1(0:opt.nover:opt.nover*(ncoldata-1),coldata,0:1:opt.nover*(ncoldata-1),opt.interp);

  if opt.log
    ifwhm_coly = find(coldata <= (st.max-6));
  else
    ifwhm_coly = find(coldata <= st.max*0.5);
  end
  [~,icol_maxy] = max(coldata);
  dists = ifwhm_coly - icol_maxy;
  st.fwhm_y = abs(yrange)/ny*(min(dists(dists>0)) - max(dists(dists<0)))/opt.nover;

  if isempty(st.fwhm_x)
    st.fwhm_x = NaN;
  end

  if opt.log
    % Not necessary to subtract min(roi(:))
    cst.total_energy = sum(10.^(roi./10));
  else
    cst.total_energy = sum(roi.^2);
  end

  % Adjust nover to have equal axial and lateral resolution
  if (dx==max(dx,dy))
    nover_x = opt.nover;
    nover_y = ceil(opt.nover*dy/dx);
  else
    nover_y = opt.nover;
    nover_x = ceil(opt.nover*dx/dy);
  end

  cst.total_energy = cst.total_energy * nover_x * nover_y;

  cst.max_radius = min(rect(3),rect(4))/2;

  cst.cdata = imresize(cdata,[nover_y*ny nover_x*nx]);

  if opt.log
    % Power
    cst.cdata = 10.^(cst.cdata./10);
  else
    % Power
    cst.cdata = cst.cdata.^2;
  end

  [cst.ny cst.nx]  = size(cst.cdata);

  i = 1:cst.nx;
  j = 1:cst.ny;
  cst.js = ndgrid(j,i);
  cst.is = meshgrid(i,j);

  cst.imax = (st.x - xdata(1))*cst.nx/xrange;
  cst.jmax = (st.y - ydata(1))*cst.ny/yrange;
  cst.xrange = xrange;
  cst.yrange = yrange;
  cst.ctr_limit = opt.ctr_limit;

  varfun = @(beta) inspect_fwhm_contrast_over(beta,cst);

  if (opt.cystic_resolution)
    [beta_optimal fval, exitflag] = ...
        fminbnd(@(beta) varfun(beta),0.0, 1.0,...
                optimset('TolFun',1e-2,'MaxIter',25,'MaxFunEvals',25));

    if (exitflag==0)
      disp('warn: Tolerance of 1% on 20 dB energy radius exceeded');
    end

    eval(['st.radius',num2str(cst.ctr_limit),'dB = beta_optimal*cst.max_radius;']);
    eval(['st.ctr',num2str(cst.ctr_limit),'dB = beta_optimal*cst.max_radius;']);

    st.err = fval;
  end

  % TODO: Experiment with less oversampling
  if (opt.ctr)
    st.radius = (1:100)/100*cst.max_radius;

    % TODO: Verify that it works with all powers of 2
    mask = imresize(mask,[nover_y*ny nover_x*nx]);
    roi =  cst.cdata(mask(:));
    cst.total_energy = sum(roi);

    % Mask points inside ellipsis
    for i=1:100
      beta = i/100;
      imask = ((cst.is - cst.imax).^2) / (beta*cst.max_radius*cst.nx/cst.xrange)^2 + ...
              ((cst.js - cst.jmax).^2) / (beta*cst.max_radius*cst.ny/cst.yrange)^2 < 1;
      erg_roi =  sum(cst.cdata(imask(:)));
      %      st.ct(i) = 20*log10(1-abs(erg_roi/cst.total_energy)); % Old
      % Works
      st.ct(i) = 10*log10(1-abs(erg_roi/cst.total_energy));
    end
  end

  cdata_large = imresize(cdata,[nover_y*ny nover_x*nx]);

  if (opt.clutter)
    %xs = linspace(xdata(1),xdata(end),nx*opt.nover); % old
    xs = linspace(xdata(1),xdata(end),nx*nover_x);
    xs = meshgrid(xs, cdata_large(:,1));
    %ys = linspace(ydata(1),ydata(2),ny*opt.nover); %old
    ys = linspace(ydata(1),ydata(2),ny*nover_y);
    ys = ndgrid(ys,cdata_large(1,:));
    thetas = 2*pi*[0:100-1]/100;
    for i=1:100
      xi = (i-1)/100*cst.max_radius*cos(thetas)+st.x;
      yi = (i-1)/100*cst.max_radius*sin(thetas)+st.y;
      st.clutter(i) = mean(interp2(xs,ys,cdata_large,xi,yi)) - st.max;
    end
  end
  st.rect = rect;
end

function [ratio] = inspect_fwhm_contrast_over(beta,cst)

  % Mask points inside ellipsis
  imask = ((cst.is - cst.imax).^2) / (beta*cst.max_radius*cst.nx/cst.xrange)^2 + ...
      ((cst.js - cst.jmax).^2) / (beta*cst.max_radius*cst.ny/cst.yrange)^2 < 1;

  % Energy inside ellipsis
  erg_roi =  sum(cst.cdata(imask(:)));

  ratio = abs(erg_roi/cst.total_energy - (1-10.^(-cst.ctr_limit/10)));
end

function st = inspect_fwhm_test(varargin)

  img_size = 300;

  x=-img_size:img_size;
  y=-2*img_size:2*img_size;

  xs = meshgrid(x,y);
  ys = ndgrid(y,x);

  x = xs;
  y = ys;

  sigmas = 25:-5:5;

  z = exp((1./(2*sigmas(1)^2)).*(-x.^2 - y.^2));
  z = z + exp((1./(2*sigmas(2)^2)).*(-(x-130).^2 - (y-140).^2));
  z = z + exp((1./(2*sigmas(3)^2)).*(-(x+130).^2 - (y-140).^2));
  z = z + exp((1./(2*sigmas(4)^2)).*(-(x+130).^2 - (y+140).^2));
  z = z + exp((1./(2*sigmas(5)^2)).*(-(x-130).^2 - (y+140).^2));

  fh = figure;
  imagesc([img_size -img_size],[img_size -img_size],z);
  colormap(gray)
  title('Two-dimenstional Gaussian (\sigma=5.0)');
  colorbar

  disp(sprintf(['By selection a region containing a peak, you should ' ...
               'obtain\n a FWHM of around 2*sqrt(2*log(2))*sigma = ' ...
               '(%f, %f, %f, %f, %f)\n\n'], 2*sqrt(2*log(2))*sigmas(5), ...
               2*sqrt(2*log(2))*sigmas(4), 2*sqrt(2*log(2))*sigmas(3), ...
               2*sqrt(2*log(2))*sigmas(2), 2*sqrt(2*log(2))*sigmas(1)));

  args = [varargin 'log', 0];
  st = inspect_fwhm(args{:});
  pause(1)
  close(fh)
end
