import numpy as np

from scipy.interpolate import interp1d

from dicts import dotdict

# TODO: Sort instead of mask and pick first value inside ROI
#       Extract unit test from inspect_fwhm
def find_fwhm(*args, **kwargs):
  """
  st = find_fwhm(cdata, (ytop, ybot), (xleft, xright), mask)

  The 2nd and 3rd arguments are limits and the last argument is indices
  of a mask indicating where to search. If the last argument is left
  out, search is carried out everytwhere
  """
  options = dotdict({
      'log'       : False,
      'order'     : 3,     # Spline order - 0,1,3,5
      'nover'     : 1,     # Amount of oversampling
      'talk'      : False,
  })

  # nover = 2,4,6,8 works, even is wrong

  if (type(args[0]) == str):
    return find_fwhm_test()

  cdata           = args[0]
  (ytop, ybot)    = args[1]
  (xleft, xright) = args[2]
  mask            = args[3]

  options.update(**kwargs)

  order = options.order
  nover = options.nover

  if order not in [0,1,3,5]:
    raise Exception('Interpolation order %d not supported' % order)

  # order=0 -> nearest-neighbour upsample + count-based (matlab-style, no sub-grid refinement)
  interps1 = {0 : 'nearest', 1 : 'linear', 3 : 'cubic', 5 : 'cubic' }[order]

  st = dotdict()

  (ny, nx) = cdata.shape

  xs = np.linspace(xleft,xright,nx)
  ys = np.linspace(ytop, ybot,ny) # flipped, data start from top
  xs,ys = np.meshgrid(xs,ys)

  # Indices of included samples
  if mask is not None:
    (subiy, subix) = np.where(mask==True)
  else:
    # Consider passing indices instead of a mask
    subiy, subix = np.arange(ny), np.arange(nx)
    subiy, subix = np.meshgrid(subiy,subix)
    subiy = subiy.flatten()
    subix = subix.flatten()

  imax    = cdata.argmax() # location in masked pixels (1D)

  st.max  = np.max(cdata)

  # FWHM x-direction
  subicol = np.where(subiy == subiy[imax])[0];

  # One-dimensional indices for data on this row
  rowdata = cdata[subiy[subicol],subix[subicol]]

  nrowdata = len(rowdata);

  if nrowdata < (order + 1):
    raise Exception('Too few points in ROI for interpolation')

  if (nover > 1):
    # Interpolate data
    fi = interp1d(np.r_[0:nrowdata],rowdata,kind=interps1)

    rowdata = fi(np.linspace(0,(nrowdata-1),nover*nrowdata - (nover-1)))

  if options.log:
    ifwhm_rowx = np.where(rowdata <= st['max'] + 20*np.log(0.5))[0]
  else:
    ifwhm_rowx = np.where(rowdata <= st['max']*0.5)[0]

  # Find maximum
  irow_maxx = rowdata.argmax()

  # Distances of elements outside half maximum
  dists = ifwhm_rowx - irow_maxx

  xmin = subix[subicol].min()
  xmax = subix[subicol].max()

  xvmin = xs[subiy[imax],xmin]
  xvmax = xs[subiy[imax],xmax]

  # Potential error here if max is on boundary - check result of np.where
  iUpper = np.where(dists > 0)[0]
  iLower = np.where(dists < 0)[0]

  if len(iUpper) > 0 and len(iLower) > 0:
    # We allow for asymmetric data
    fwhm_x = (xvmax-xvmin) / (nrowdata-1) * float(np.min(dists[iUpper]) - np.max(dists[iLower])) / nover

    # Linear-interpolation refinement of the half-max crossings
    # order=0 = matlab-style count-based (no refinement)
    if order > 0 and not(options.log):
      half = st['max']*0.5
      # Right side: bracket = (i_after-1) above half, i_after first below half
      i_after = ifwhm_rowx[iUpper[dists[iUpper].argmin()]]
      slope = rowdata[i_after] - rowdata[i_after-1]
      frac  = (half - rowdata[i_after-1]) / slope
      high  = (i_after - 1 + frac) - irow_maxx
      # Left side: bracket = i_before last below half, (i_before+1) above half
      i_before = ifwhm_rowx[iLower[dists[iLower].argmax()]]
      slope = rowdata[i_before+1] - rowdata[i_before]
      frac  = (half - rowdata[i_before]) / slope
      low   = (i_before + frac) - irow_maxx
      scale = (xvmax-xvmin) / (nrowdata-1)
      fwhm_x = scale * (high - low) / nover
  else:
    fwhm_x = None


  # FWHM y-direction
  subirow = np.where(subix == subix[imax])[0];

  # One-dimensional indices for data on this row
  coldata = cdata[subiy[subirow],subix[subirow]];

  ncoldata = len(coldata);

  if ncoldata < (order + 1):
    raise Exception('Too few points in ROI for interpolation')

  if (nover > 1):
    # Interpolate data
    fi = interp1d(np.r_[0:ncoldata],coldata,kind=interps1)

    coldata = fi(np.linspace(0,(ncoldata-1),nover*ncoldata - (nover-1)))

  if options.log:
    ifwhm_coly = np.where(coldata <= st['max'] + 20*np.log(0.5))[0]
  else:
    ifwhm_coly = np.where(coldata <= st['max']*0.5)[0]

  # Find maximum
  icol_maxy = coldata.argmax()

  # Distances of elements outside half maximum
  dists = ifwhm_coly - icol_maxy

  ymin = subiy[subirow].min()
  ymax = subiy[subirow].max()

  # Note reverse y-axis
  yvmin = ys[ymax,subix[imax]]
  yvmax = ys[ymin,subix[imax]]

  iUpper = np.where(dists > 0)[0]
  iLower = np.where(dists < 0)[0]

  if len(iUpper) > 0 and len(iLower) > 0:
    # We allow for asymmetric data
    fwhm_y = abs(yvmax-yvmin) / (ncoldata-1) * float(np.min(dists[iUpper]) - np.max(dists[iLower])) / nover

    # Linear-interpolation refinement (mirrors the x-branch)
    if order > 0 and not(options.log):
      half = st['max']*0.5
      i_after = ifwhm_coly[iUpper[dists[iUpper].argmin()]]
      slope = coldata[i_after] - coldata[i_after-1]
      frac  = (half - coldata[i_after-1]) / slope
      high  = (i_after - 1 + frac) - icol_maxy
      i_before = ifwhm_coly[iLower[dists[iLower].argmax()]]
      slope = coldata[i_before+1] - coldata[i_before]
      frac  = (half - coldata[i_before]) / slope
      low   = (i_before + frac) - icol_maxy
      scale = abs(yvmax-yvmin) / (ncoldata-1)
      fwhm_y = scale * (high - low) / nover
  else:
    fwhm_y = None

  st.fwhm = (fwhm_x,fwhm_y)

  # Consider avoiding this
  st.x = xs[0,subix[imax]]
  st.y = ys[subiy[imax],0]
  return st

def find_fwhm_test_square():
  # Equal x and y
  wx = 3.0
  iwx = int(wx)
  a = np.r_[np.arange(iwx+1), np.arange(iwx-1,-1,-1)]
  cdata = np.dot(a.reshape((2*iwx+1,1)),a.reshape((1,2*iwx+1)))
  st = find_fwhm(cdata,(wx,-wx),(-wx,wx),None,nover=1,order=1)
  assert(st.fwhm[0] == st.fwhm[1])
  # Triangle [0,1,2,3,2,1,0] has half-max=1.5 → crossings at x=1.5 and x=4.5 → FWHM=3
  assert(st.fwhm[0] == 3.0)

def find_fwhm_test_rectangle():
  wx = 3.0
  iwx = int(wx)
  a = np.r_[np.arange(iwx+1), np.arange(iwx-1,-1,-1)]

  wy = 7.0
  iwy = int(wy)
  b = np.r_[np.arange(iwy+1), np.arange(iwy-1,-1,-1)]

  cdata = np.dot(a.reshape((2*iwx+1,1)),b.reshape((1,2*iwy+1))).T

  st = find_fwhm(cdata,(wy,-wy),(-wx,wx),np.ones(cdata.shape),nover=1,order=1)
  # Triangle b spans 0..7..0 → half=3.5 → FWHM=7;  a spans 0..3..0 → FWHM=3
  assert(st.fwhm[1] == 7.0)
  assert(st.fwhm[0] == 3.0)

def find_fwhm_test_non_central():
  wx = 3.0
  iwx = int(wx)
  a = np.r_[np.arange(iwx+1), np.arange(iwx-1,-1,-1)]

  wy = 7.0
  iwy = int(wy)
  b = np.r_[np.arange(iwy+1), np.arange(iwy-1,-1,-1)]

  cdata = np.dot(a.reshape((2*iwx+1,1)),b.reshape((1,2*iwy+1))).T

  cdata1 = np.r_[cdata,np.zeros((1,int(wy)))]
  st = find_fwhm(cdata1,(wy+0.5,-wy-0.5),(-wx,wx),np.ones(cdata1.shape),nover=1,order=1)
  assert(st.fwhm[1] == 7.0)
  assert(st.fwhm[0] == 3.0)
  assert(st.y == 0.5)

def find_fwhm_test():
  find_fwhm_test_square()
  find_fwhm_test_rectangle()
  find_fwhm_test_non_central()

