function st = inspect_cnr(varargin)
%function st = inspect_cnr(options)
%
% Select a two regions using the mouse. A struct containing snr, cnr and
% speckle index is returned
%
% options:
%       'mode'    'circle' or 'box' (default: 'box')
%       'coord'   display coordinates (default: 1)
%       'script'  enable scripting, rectangle option must be set (default: 0)
%       'rect1'   rectangle used for inspection, when script is enabled
%       'rect2'   rectangle used for inspection, when script is enabled
%       'show'    show ellipses used
%       'color'   color to show 'k' or 'y' (default: 'y')
%
% TODO: Show also rectangles,
%
% $Id: inspect_cnr.m,v 1.15 2011/10/01 11:07:22 jmh Exp $
%

if (nargin == 1) && strcmp(varargin{1}, 'test'), inspect_cnr_test, return, end

% Defaults
opt.mode = 'circle';
opt.color = 'y';
opt.script = 0;
opt.rect1 = [];
opt.rect2 = [];
opt.show = 0;
opt.axis = [];

opt = va_arg(opt, varargin);

opt.have_image_toolbox = license('test', 'image_toolbox');

if ~opt.have_image_toolbox && strcmp(opt.mode,'circle')
  opt.mode = 'box'
end
if ~opt.script
  fprintf('Select first region using the mouse - center then upper right\n')
  rect1 = rubberband('-return=rectangle', sprintf('-mode=%s',opt.mode),...
                     '-anim=xor','-coord', sprintf('-color=%s',opt.color));
  
  fprintf('Select second region using the mouse - center then upper right\n')
  rect2 = rubberband('-return=rectangle', sprintf('-mode=%s',opt.mode),...
                     '-anim=xor','-coord', sprintf('-color=%s',opt.color));
else
  rect1 = opt.rect1;
  rect2 = opt.rect2;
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

st1 = inspect_cnr_do(rect1, hAxis,opt);
st2 = inspect_cnr_do(rect2, hAxis,opt);

st.cnr = (st1.mean - st2.mean) / sqrt(st1.var + st2.var);
st.cr  = (st1.mean - st2.mean);
st.speckle_index = sqrt(st1.var)/st1.mean + sqrt(st2.var)/st2.mean;
st.snr = (st1.mean - st2.mean) / sqrt(st1.mean^2+st2.mean^2);
st.snr0_1 = st1.mean / sqrt(st1.var);
st.snr0_2 = st2.mean / sqrt(st2.var);
st.rect1 = st1.rect;
st.rect2 = st2.rect;
end

function st = inspect_cnr_do(rect,hAxis,opt)

if ~opt.have_image_toolbox && strcmp(opt.mode,'circle')
  warning('Circle option requires image toolbox - reverting to rect');
  opt.mode = 'box';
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
cdata = get(hDC,'CData');

xrange = xdata(end)-xdata(1);
yrange = ydata(end)-ydata(1);
dimc = size(cdata);

% Rectangular contour surrounding region
x = dimc(2)*(rect(1) - xdata(1))/xrange;
y = dimc(1)*(rect(2) - ydata(1))/yrange;
dx = dimc(2)*rect(3)/xrange;
dy = dimc(1)*rect(4)/yrange;

% image data
r = [floor(y) ceil(y+dy)  ceil(y+dy) floor(y)];
c = [floor(x) floor(x)   ceil(x+dx)  ceil(x+dx)];

st.rect = rect;


if (strcmp(opt.mode,'circle'))
  hEllipse = imellipse(hAxis,rect);
  api = iptgetapi(hEllipse);
  api.setColor('y');
  api.setResizable(false);
  
  fcn = makeConstrainToRectFcn('imellipse',rect(1)+[0 rect(3)],...
                               rect(2)+[0 rect(4)]);
  setPositionConstraintFcn(hEllipse,fcn);
  
  tmp = getVertices(hEllipse);
%tmp = api.getVertices();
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

% mask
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
%[m,n,unused] = size(cdata); 
%mask = poly2mask(c,r,m,n); 

% masked data
roi =  cdata(mask(:));

% data within mask
ixy = find(mask>0);

% indices within mask
[ix iy] = ind2sub(size(cdata),ixy);

% mean and variance
st.mean = mean(roi(:));
st.var  = var(roi(:));

end

function inspect_cnr_test()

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

st = inspect_cnr()
close(fh)

end
