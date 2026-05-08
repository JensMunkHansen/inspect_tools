import numpy as np
import re

# Interpolation libraries
import scipy

import PIL
from PIL import Image

from scipy.ndimage import zoom
from scipy.interpolate import RectBivariateSpline
from cv2 import resize

from dicts import dotdict


def imresize(arr, size, interp='bilinear'):
  """Local replacement for the removed scipy.misc.imresize.

  Mimics the historical behaviour: byte-scale floating-point input to
  uint8 (as scipy.misc.toimage did), then resample with PIL. ``size`` is
  the destination shape ``(h, w)``; PIL ``resize`` takes ``(w, h)``.
  """
  interp_map = {'nearest':  Image.NEAREST,
                'bilinear': Image.BILINEAR,
                'bicubic':  Image.BICUBIC,
                'lanczos':  Image.LANCZOS}
  a = np.asarray(arr)
  if a.dtype != np.uint8:
    amin = float(a.min())
    amax = float(a.max())
    if amax > amin:
      a = (a.astype(np.float64) - amin) * (255.0 / (amax - amin))
    else:
      a = a.astype(np.float64) - amin
    a = np.clip(a, 0, 255).astype(np.uint8)
  im = Image.fromarray(a)
  out = im.resize((int(size[1]), int(size[0])), resample=interp_map[interp])
  return np.array(out)

# TODO: Simplify when reducing data

def find_max(*args, **kwargs):
  """
  Find location of maximum in an image. Usage

  st = find_max(cdata, (ytop, ybot), (xleft, xright), mask)

  The 2nd and 3rd arguments are limits and the last argument is a
  mask indicating where to search. If the last argument is left out,
  search is carried out everytwhere. The values ytop, ybot, xleft,
  xright are coordinates of samples within the image.

  If multiple identical maxima are found, the first is returned. Data are
  searched row-major order. When interpolation is used, the location of
  the maximum may be in-between pixels.
  """

  opt = dotdict({
      'engine'    : 'resize', 
      'order'     : 3,          # Spline order - 0,1,3,5
      'nover'     : 1,          # Amount of oversampling
      'talk'      : False,
  })

  if type(args[0]) == str:
    return find_max_test()

  opt.update(**kwargs)

  # Strip-off packages string for engine options
  opt.engine = re.findall('[A-z]+',opt.engine)[-1]

  # Data arguments
  cdata           = args[0]
  (ytop, ybot)    = args[1]
  (xleft, xright) = args[2]
  mask            = args[3]

  (ny, nx) = cdata.shape

  assert (nx > opt.order) and (ny > opt.order), "Image too small for the given order"

  imresize_interp_arg = {0 : 'nearest', 
                         1 : 'bilinear',
                         3 : 'bicubic',
                         5 : 'bicubic' }[opt.order]

  pil_interp_arg = {0 : PIL.Image.NEAREST, 
                    1 : PIL.Image.BILINEAR,
                    3 : PIL.Image.BICUBIC,
                    5 : None}[opt.order]
  
  # Indices of included samples
  if mask is not None:
    (iy, ix) = np.where(mask==True)
  else:
    # Can be optimized away by checking if mask != None elsewhere
    iy, ix = np.arange(ny), np.arange(nx)
    ix, iy = np.meshgrid(ix,iy)
    ix = ix.flatten()
    iy = iy.flatten()

  # Only needed when mask != None
  ixmin = ix.min()
  ixmax = ix.max()
  iymin = iy.min()
  iymax = iy.max()
  xs    = np.linspace(xleft,xright,nx)
  ys    = np.linspace(ytop, ybot,ny)    # flipped, data start from top
  xs,ys = np.meshgrid(xs,ys)

  # Reduce cdata (only needed when mask != None)
  cdata = cdata[iymin:iymax+1,ixmin:ixmax+1]

  # We insert extra points when oversampling
  nshape = opt.nover*np.array(cdata.shape)-(opt.nover-1)

  # Output structure 
  st = dotdict({'imax' : None, # interpolated maxmimum
                'x'    : None, # x location
                'y'    : None, # y location
                'max'  : None} # maximum value
               ) 

  # Consider using a rect which contain the ROI like for RectBivariateSpline
  if opt.engine in ['PIL', 'imresize', 'zoom', 'resize']:

    if opt.nover > 1:
      if opt.engine == 'imresize':
        # SciPy misc
        ucdata = imresize(cdata,nshape,
                          interp=imresize_interp_arg)
      elif opt.engine == 'PIL':
        ucdata = \
          np.array(Image.fromarray(cdata).resize(size=(nshape[0],
                                                       nshape[1]),
                                                 resample=pil_interp_arg))
      elif opt.engine == 'zoom':
        # NDimage
        ucdata = \
            zoom(cdata,
                 nshape.astype(np.float64) / np.array(cdata.shape).astype(np.float64),
                 order=opt.order)
      else:
        # OpenCV
        if (opt.talk):
          print('Destination shape [%d, %d], current shape [%d, %d]' % \
                (nshape[0],nshape[1],cdata.shape[0],cdata.shape[1]))
        ucdata = resize(cdata,(int(nshape[1]),int(nshape[0])))
    else:
      ucdata = cdata

    imax = ucdata.argmax()

    # imresize uses uint8 so no interpolated maximum
    if (opt.engine != 'imresize'):
      st.imax = ucdata.max()

    (subiy, subix) = np.unravel_index(imax,nshape)
  
  elif opt.engine == 'RectBivariateSpline':
    xi, yi = (np.r_[ixmin:(ixmax+1)],np.r_[iymin:(iymax+1)])

    # There must be enough of the original points for interpolation
    if not( (ixmax - ixmin + 1) > opt.order and
            (iymax - iymin + 1) > opt.order):
      raise Exception('Too few points in ROI for interpolation')

    # Cubic or Quintic spline
    fi = RectBivariateSpline(yi,xi,
                             cdata,
                             ky=opt.order,kx=opt.order)

    # Upsampled indices
    uix,uiy = np.meshgrid(np.linspace(ixmin,ixmax,nshape[1]),
                          np.linspace(iymin,iymax,nshape[0]))

    uroi = fi.ev(uiy.flatten(),uix.flatten())
    st.imax = uroi.max()

    imax = uroi.argmax()

    (subiy, subix) = np.unravel_index(imax,nshape)

  elif opt.engine == 'interp2d':
    raise Exception('Current version give segmentation fault')

  uxs = np.linspace(xs[0,ixmin],xs[0,ixmax],nshape[1])
  uys = np.linspace(ys[iymin,0], ys[iymax,0],nshape[0])

  # Check if maximum as a result of interpolation is outside mask
  if (mask is not None):
    if not((subix % opt.nover) == 0 and (subiy % opt.nover) == 0):
      # Maximum is possibly outside region of interest
      iLeft  = subix // opt.nover
      iRight = iLeft + 1
      iUp  = subiy // opt.nover
      iDown = iUp + 1
      insideROI = np.all([np.any(ix == iLeft),
                          np.any(ix == iRight),
                          np.any(iy == iUp),
                          np.any(iy == iDown)])
      if not(insideROI):
        raise Exception('Maximum found outside roi')

  st.x   = uxs[subix]
  st.y   = uys[subiy]

  st.max = np.max(cdata)
  return st
find_max.engines = ['scipy.misc.imresize',
                    'scipy.interpolate.RectBivariateSpline',
                    'scipy.ndimage.zoom',
                    'cv2.resize']
def find_max_test():
  img = np.c_[4*[np.arange(1,5)]].reshape(2,4,2).T.reshape(4,4).T

  wy, wx = [(l-1.0)/2 for l in img.shape]

  st = find_max(img,(wy,-wy),(-wx,wx),None)
  assert(st.x==0.5)
  assert(st.y==-0.5)
  assert(st.max == 4)

  img = np.c_[8*[np.arange(1,5)]].reshape(4,4,2).T.reshape(4,8).T
  img = np.fliplr(img)

  #[[2, 2, 1, 1],
  # [2, 2, 1, 1],
  # [2, 2, 1, 1],
  # [2, 2, 1, 1],
  # [4, 4, 3, 3],
  # [4, 4, 3, 3],
  # [4, 4, 3, 3],
  # [4, 4, 3, 3]]

  wy, wx = [(l-1.0)/2 for l in img.shape]

  st = find_max(img,(wy,-wy),(-wx,wx),None)
  assert(st.x==-1.5)
  assert(st.y==-0.5)

  img = 3 - np.r_[8*[np.r_[np.arange(3,0,-1),np.arange(4)]]]
  img = img.astype(np.float64)

  # Both imresize and zoom gives asymmetry for nearest neighbor
  opt = dotdict({'engine' : 'imresize'})
  for nover in [1,2]:
    opt.order = 0
    opt.nover = int(nover)
    st = find_max(img,(4,-4),(-3,3),None,**opt)
    if not(st.x==0.0):
      print('order: %d, nover: %d' % (opt.order, nover))
      assert(st.x==0.0)
  
  opt = dotdict({'engine' : 'scipy.ndimage.zoom'})

  # Should give zero for all orders
  for order in [1,3,5]:
    for nover in [1,2]:
      opt.order = order
      opt.nover = int(nover)
      st = find_max(img,(4,-4),(-3,3),None,**opt)
      if not(st.x==0.0):
        print('order: %d, nover: %d' % (order, nover))
        assert(st.x==0.0)

  # Note for nearest (asymmetry)
  # [0,1,2,1,0] -> [  0,   7,  77, 148, 219, 219, 148,  77,   7]
  opt = dotdict({'engine' : 'imresize'})
  opt.order = 0
  opt.nover = 4
  st = find_max(img,(4,-4),(-3,3),None,**opt)
  assert(st.x==-0.25)

  st = find_max(img,(4,-4),(-3,3),None,order=3,nover=4,engine='RectBivariateSpline')

  find_max_test_non_central()
  find_max_test_mask()

def find_max_test_non_central():
  wx = 3.0
  iwx = int(wx)
  a = np.r_[np.arange(iwx+1), np.arange(iwx-1,-1,-1)]

  wy = 7.0
  iwy = int(wy)
  b = np.r_[np.arange(iwy+1), np.arange(iwy-1,-1,-1)]

  cdata = np.dot(a.reshape((2*iwx+1,1)),b.reshape((1,2*iwy+1))).T

  # Add an extra row
  cdata1 = np.r_[cdata,np.zeros((1,int(wy)))]
  # Roll to the right
  cdata1 = np.roll(cdata1,1)

  for engine in ['imresize', 'zoom', 'resize']:
    st = find_max(cdata1,(wy+0.5,-wy-0.5),(-wx,wx),
                  np.ones(cdata1.shape),
                  engine=engine,nover=2)
    assert(st.y == 0.5)
    assert(st.x == 1.0)

def find_max_test_mask():
  wx = 5.0
  iwx = int(wx)
  a = np.r_[np.arange(iwx+1), np.arange(iwx-1,-1,-1)]

  wy = 7.0
  iwy = int(wy)
  b = np.r_[np.arange(iwy+1), np.arange(iwy-1,-1,-1)]

  cdata = np.dot(a.reshape((2*iwx+1,1)),b.reshape((1,2*iwy+1))).T
  
  mask = np.zeros(cdata.shape,dtype=np.bool)
  mask[cdata>20] = True

  cdata = np.roll(cdata,3,axis=0)
  cdata = np.roll(cdata,3,axis=1)

  for engine in ['imresize', 'zoom', 'resize']:
    st = find_max(cdata,(wy,-wy),(-wx,wx),mask,engine=engine)
    assert(st.max == 24)
    assert(st.x ==  2.0)
    assert(st.y == -2.0)
