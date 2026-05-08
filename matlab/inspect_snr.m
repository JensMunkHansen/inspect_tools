function st = inspect_snr(varargin)
%function st = inspect_snr(options)
%
% Select a region using the mouse. A struct containing
    % speckle information density (SID), snr and nid is returned
%
% options:
%       'mode'    'circle' or 'box' (default: 'box')
%       'coord'   display coordinates (default: 1)
%       'log'     logarithmic data, 20*log(ratio) (default: 1)   
%       'script'  enable scripting, rectangle option must be set (default: 0)
%       'rect'    rectangle used for inspection, when script is enabled
%       'show'    show ellipses or rectangles used
%       'color'   color to show 'k' or 'y' (default: 'y')
%       'fit'     Type of fit applied to the auto-covariance, 'ls'
%                 or 'log-linear' (default: 'log-linear')
%
% TODO:
%
% $Id: inspect_snr.m,v 1.13 2012/01/16 13:21:27 jmh Exp $
%

  if (nargin == 1) && strcmp(varargin{1}, 'test')
    st = inspect_snr_test;
    return
  end

  % Defaults
  opt.mode = 'box';
  opt.log  = 1; % The data are assumed to be log-compressed
  opt.color = 'y';
  opt.script = 0;
  opt.rect = [];
  opt.show = 0;
  opt.axis = [];
  opt.cx_cutoff = 0.3;%0.05;
  opt.cy_cutoff = 0.4;
  opt.nover = 4;
  opt.fit   = 'log-linear';
  %opt.fit   = 'ls';

  opt = va_arg(opt, varargin);

  opt.have_image_toolbox = license('test', 'image_toolbox');
  
  if ~opt.script
    if strcmp(opt.mode,'box')
      fprintf('Select a region using the mouse')
    else
      fprintf(['Select a region using the mouse - center then upper ' ...
               'right\n'])
    end
    rect1 = rubberband('-return=rectangle',...
                       sprintf('-mode=%s',opt.mode),'-anim=xor','-coord',...
                       sprintf('-color=%s',opt.color));

  else
    rect1 = opt.rect;
  end

  hFigure = get(0, 'CurrentFigure');
  if isempty(hFigure)
    error('Can not determine current figure');
  end

  % Find axis for non-Colorbar image
  tem = get(hFigure, 'Children');
  for i=1:length(tem)
    if ~strcmp(get(tem(i),'Tag'),'Colorbar')
      hAxis = tem(i);
    end
  end

  st1 = inspect_snr_do(rect1, hAxis,opt);

  st.snr0 = st1.mean / sqrt(st1.var);
  st.Neff = (st.snr0 / 1.91)^2
  st.rect = st1.rect;
  st.Cy = st1.Cy;
  st.Cx = st1.Cx;
  st.Sy = st1.Sy;
  st.Sx = st1.Sx;

  % NID = 1/(2*(sigma^2/mu^2)*A_speckle)
  st.SID = 1/(st.Sx*st.Sy)*(st.snr0/1.91)^2;

end

function st = inspect_snr_do(rect,hAxis,opt)

  if ~opt.have_image_toolbox && strcmp(opt.mode,'circle')
    warning('Circle option requires image toolbox - reverting to rect');
    opt.mode = 'rect';
  end
    
  if isempty(opt.axis)
    hDClist = get(hAxis,'Children');

    hDC = hDClist(1);

    for i=1:length(hDClist)
      if strcmp(get(hDClist(i),'Type'),'image')
        hDC = hDClist(i);
        break
      end
    end


    if ~strcmp(get(hDC,'Type'),'image')
      error('Figure must contain an image')
    end
  else
    hDC = opt.axis;
  end

  xdata = get(hDC,'XData');
  ydata = get(hDC,'YData');
  if (opt.log)
    cdata = 10.^(get(hDC,'CData')/20.0);
  else
    cdata = get(hDC,'CData');
  end

  xrange = xdata(end)-xdata(1);
  yrange = ydata(end)-ydata(1);
  dimc = size(cdata);

  % Rectangular contour surrounding region
  x = dimc(2)*(rect(1) - xdata(1))/xrange;
  y = dimc(1)*(rect(2) - ydata(1))/yrange;

  st.rect = rect;

  dx = dimc(2)*rect(3)/xrange;
  dy = dimc(1)*rect(4)/yrange;

  if (strcmp(opt.mode,'circle'))
    hEllipse = imellipse(hAxis,rect);
    api = iptgetapi(hEllipse);
    api.setColor('y');
    api.setResizable(false);

    fcn = makeConstrainToRectFcn('imellipse',rect(1)+[0 rect(3)],...
                                 rect(2)+[0 rect(4)]);
    setPositionConstraintFcn(hEllipse,fcn);

    tmp = getVertices(hEllipse);
    r = dimc(1)*(tmp(:,2)-ydata(1))./yrange;
    c = dimc(2)*(tmp(:,1)-xdata(1))./xrange;

    f = @(varargin) delete(varargin{1});
    set(hEllipse,'ButtonDownFcn',f)
    set(hEllipse,'HitTestArea','on');

    if ~opt.show
      delete(hEllipse);
    end
  elseif (strcmp(opt.mode,'box'))
    % image data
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
      
      mask(min(r(1:2)):max(r(1:2)),...
          min(c(2:3)):max(c(2:3))) = 1;
    end
  end
 
  %disp(mask)
  %[m,n,unused] = size(cdata);
  %mask = poly2mask(c,r,m,n);

  % Global 1D indices of mask
  ixy = find(mask>0);

  % Data inside mask
  roi =  cdata(mask(:));

  % Mean and variance
  st.mean = mean(roi(:));
  st.var  = var(roi(:));

  % Global indices
  i = 1:size(cdata,1);
  j = 1:size(cdata,2);
  js = meshgrid(i,j)';
  is = ndgrid(j,i)';

  % Global indices of masked pixels (inside selected region)
  is = is(mask(:));
  js = js(mask(:));

  % Sub-indices of masked pixels
  [subiy subix] = ind2sub(dimc,ixy);

  % Compute auto-covariance

  % Longest row - length of xcov
  ncx   = 2*opt.nover*(1+(max(subix)-min(subix))) - 1;
  rows  = unique(subiy);
  nrows = length(rows);

  H = zeros(1,ncx);
  for i=1:nrows
    subirow = find(subiy==rows(i));
    irow = sub2ind(dimc, subiy(subirow), subix(subirow));
    nrowdata = length(irow);
    tmp0 = interp1(0:opt.nover:opt.nover*(nrowdata-1), ...
                   cdata(irow),0:1:opt.nover*(nrowdata-1),'spline');
    if (i==0)
      disp(tmp0)
    end
    tmp = xcov(tmp0,'coeff');
    H = H + [zeros(1,(ncx-length(tmp))/2) tmp zeros(1,(ncx-length(tmp))/2)];
  end

  H = H/max(H);

  % Longest column - length of xcov
  ncy   = 2*opt.nover*(1+(max(subiy)-min(subiy))) - 1;
  cols = unique(subix);
  ncols = length(cols);

  V = zeros(1,ncy);

  for i=1:ncols
    subicol = find(subix==cols(i));
    icol = sub2ind(dimc,subiy(subicol),subix(subicol));
    ncoldata = length(icol);
    tmp = xcov(interp1(0:opt.nover:opt.nover*(ncoldata-1), ...
                       cdata(icol),0:1:opt.nover*(ncoldata-1),'spline'),'coeff');
    V = V + [zeros(1,(ncy-length(tmp))/2) tmp zeros(1,(ncy-length(tmp))/2)];
  end

  V = V/max(V);

  xrange = xdata(end)-xdata(1);
  yrange = ydata(end)-ydata(1);
  dx = xrange/dimc(2)/opt.nover;
  dy = yrange/dimc(1)/opt.nover;

  xdata = ([0:length(H)-1] - (length(H)-1)/2)*dx;
  ydata = ([0:length(V)-1] - (length(V)-1)/2)*dy;

  xdata = xdata;
  ydata = ydata;

  cx = (length(H)+1)/2;
  [dummy i_end]   = find(H(cx:end) > opt.cx_cutoff,1,'last');
  [dummy i_start] = find(H(1:cx) < opt.cx_cutoff,1,'last');

  xdata = xdata(i_start:cx+(i_end-1));
  H     = H(i_start:cx+(i_end-1));
  if strcmp(opt.fit,'log-linear')
    [A mu sigma] = gauss_fit(xdata,H);
  else
    [A mu sigma] = gauss_lsfit(xdata,H);
  end

  st.Sx = A*sqrt(2)*sigma*sqrt(pi);

  cy = (length(V)+1)/2;
  [dummy i_end] = find(V(cy:end) > opt.cy_cutoff,1,'last');
  [dummy i_start] = find(V(1:cy) < opt.cy_cutoff,1,'last');

  ydata = ydata(i_start:cy+(i_end-1));
  V     = V(i_start:cy+(i_end-1));
  if strcmp(opt.fit,'log-linear')
    [A mu sigma] = gauss_fit(ydata,V);
  else
    [A mu sigma] = gauss_lsfit(ydata,V);
  end

  st.Sy = A*sqrt(2)*sigma*sqrt(pi);

  st.Cy = V;
  st.Cx = H;

end

function [A mu sigma] = gauss_fit(x,y)
  ylog = log(y);
  p=polyfit(x,ylog,2);
  A2=p(1);
  A1=p(2);
  A0=p(3);
  sigma=sqrt(-1/(2*A2));
  mu=A1*sigma^2;
  A=exp(A0+mu^2/(2*sigma^2));
end

function [A mu sigma] = gauss_lsfit(x,y)

  tol   = 0.001;
  options = optimset('Display','off','TolFun',tol,'LargeScale','off');

  v     = sum(y);
  v     = v.*(v>0);
  mu    = sum(v.*x)/sum(v);
  sigma = sqrt(sum(v.*(abs(x-mu).^2))/sum(v));
  A     = max(y(:));
  ip1D  = [mu,sigma,A];
  fp1D  = fminunc(@fitGaussian1D,ip1D,options,y,x);
  mu     = fp1D(1);
  sigma  = fp1D(2);
  A      = fp1D(3);
end

function z = fitGaussian1D(p,v,x);

  zx = p(3)*exp(-0.5*(x-p(1)).^2./(p(2)^2)) - v;

  z = sum(zx.^2);
end

function st = inspect_snr_test()

  img_size = 300;

  x=-img_size:img_size;

  [x y] = ndgrid(x,x);

  sigmas = 25:-5:5;

  z = exp((1./(2*sigmas(1)^2)).*(-x.^2 - y.^2));
  z = z + exp((1./(2*sigmas(2)^2)).*(-(x-130).^2 - (y-130).^2));
  z = z + exp((1./(2*sigmas(3)^2)).*(-(x+130).^2 - (y-130).^2));
  z = z + exp((1./(2*sigmas(4)^2)).*(-(x+130).^2 - (y+130).^2));
  z = z + exp((1./(2*sigmas(5)^2)).*(-(x-130).^2 - (y+130).^2));

  fh = figure;
  imagesc([img_size -img_size],[-img_size img_size],z);
  colormap(gray)
  title('Two-dimenstional Gaussian (\sigma=5.0)');

  st = inspect_snr()
  close(fh)

end
