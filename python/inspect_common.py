"""Shared infrastructure for the inspect_* interactive tools.

Public API:
    roi_mask(rect, options)         -> (cdata, mask, xss, yss)
    roi_basic_stats(cdata, mask, xss, yss) -> dotdict with mean/max/min/sum/x/y
    roi_bbox_subset(st, cdata, mask, xss, yss) -> tuple suitable for find_*
    SelectorWrapper(options, compute_fn)   - generic single-region selector
    phantom()                       - 5-Gaussian test phantom; returns expected FWHMs
"""

import numpy as np
import textwrap
import cv2

from matplotlib import pyplot as plt
from matplotlib.patches import Ellipse, Rectangle
from matplotlib.path import Path
from matplotlib.widgets import RectangleSelector, EllipseSelector

from dicts import dotdict

# In IPython, disable jedi-based completion so dotdict's runtime keys
# (exposed via __dir__) become tab-completable on instances.
try:
  from IPython.core.getipython import get_ipython
  _ip = get_ipython()
  if _ip is not None:
    _ip.Completer.use_jedi = False
except ImportError:
  pass


def roi_mask(rect, options):
  """Build the boolean mask for the selected rect on the image held by options.axes.

  ``rect`` is ``[x_corner, y_corner, width, height]`` in display coordinates.
  In ellipse mode the *visual* selection is an ellipse but the mask is the
  enclosing rectangle (matches the long-standing matlab/python convention).

  Returns:
      cdata    - 2-D image array
      mask     - boolean array of cdata.shape, True inside ROI
      xss, yss - 2-D display-coordinate grids (same shape as cdata)
  """
  ah    = options.axes
  xdata = ah.get_xlim()
  ydata = ah.get_ylim()
  cdata = ah.get_images()[0].get_array().data
  (ny, nx) = cdata.shape

  if np.any(np.array([nx, ny]) < 2):
    raise Exception('Too small an image')

  if options.show:
    if options.mode == 'box':
      art = Rectangle(rect[0:2], width=rect[2], height=rect[3])
    elif options.mode == 'ellipse':
      art = Ellipse((rect[0]+rect[2]/2.0, rect[1]+rect[3]/2.0),
                    width=rect[2], height=rect[3])
    else:
      raise Exception('Unknown mode: %s' % options.mode)
    art.set_facecolor('none'); art.set_edgecolor('y')
    ah.add_artist(art)
    plt.draw()
    plt.show()

  # Polygon corners of the bounding rect (UL, LL, LR, UR)
  r = [rect[1], rect[1]+rect[3], rect[1]+rect[3], rect[1]]
  c = [rect[0], rect[0]        , rect[0]+rect[2], rect[0]+rect[2]]

  xs = np.linspace(xdata[0],  xdata[-1], nx)
  ys = np.linspace(ydata[-1], ydata[0],  ny)   # flipped, data start from top
  xss, yss = np.meshgrid(xs, ys)

  if options.contours == 'matplotlib.path':
    rpath = Path(np.array((c, r)).T)
    points = np.array((xss.flatten(), yss.flatten())).T
    mask = np.array([rpath.contains_point(p) for p in points])
    mask = mask.reshape(cdata.shape).astype(bool)
  elif options.contours == 'opencv.drawContours':
    x_range = xdata[-1] - xdata[0]
    y_range = ydata[0]  - ydata[-1]
    dx = x_range / (nx - 1)
    dy = y_range / (ny - 1)
    r = (np.array(r) - ydata[-1]) / dy
    c = (np.array(c) - xdata[0])  / dx
    r = np.floor(r).astype(np.int32)
    c = np.floor(c).astype(np.int32)
    r = np.clip(r, 0, ny - 1)
    c = np.clip(c, 0, nx - 1)

    if options.mode == 'box':
      mask = np.zeros(cdata.shape, dtype=bool)
      mask[r.min():r.max()+1, c.min():c.max()+1] = True
    else:
      polygon = np.r_[[c], [r]].T.reshape(-1, 1, 2).astype(np.int32)
      mask = np.zeros(cdata.shape, dtype=np.int32)
      cv2.drawContours(mask, [polygon], -1, (1), thickness=cv2.FILLED)
      mask = mask.astype(bool)
  else:
    raise Exception('Unknown contours: %s' % options.contours)

  if not mask.any():
    raise Exception('Empty ROI')

  return cdata, mask, xss, yss


def roi_basic_stats(cdata, mask, xss, yss):
  """Compute mean/max/min/sum and the peak's display-coordinates."""
  (subiy, subix) = np.where(mask)
  roi = cdata[(subiy, subix)]

  st = dotdict()
  st.mean = float(np.mean(roi))
  st.max  = float(np.max(roi))
  st.min  = float(np.min(roi))
  st.sum  = float(np.sum(roi))

  imax = int(roi.argmax())
  st.x = float(xss[subiy[imax], subix[imax]])
  st.y = float(yss[subiy[imax], subix[imax]])

  # Stash for callers that need the bbox subset (find_fwhm, find_ctr, ...)
  st._subiy = subiy
  st._subix = subix
  return st


def roi_bbox_subset(st, cdata, mask, xss, yss):
  """Bounding-box subset suitable for find_fwhm / find_ctr."""
  ixmin, ixmax = int(st._subix.min()), int(st._subix.max())
  iymin, iymax = int(st._subiy.min()), int(st._subiy.max())
  return (cdata[iymin:iymax+1, ixmin:ixmax+1],
          (yss[iymin, 0], yss[iymax, 0]),
          (xss[0, ixmin], xss[0, ixmax]),
          mask[iymin:iymax+1, ixmin:ixmax+1])


class SelectorWrapper(dict):
  """Generic interactive single-region selector.

  On release, calls ``compute_fn(**self)``, merges its result back into the
  wrapper, and prints common output fields. ``compute_fn`` is the inspect_*
  entry function (which detects rect != None and runs the computation).
  """
  def __init__(self, options, compute_fn):
    self.update(options)
    self._compute_fn = compute_fn
    if self['mode'] == 'box':
      self._selector = RectangleSelector(self['axes'], self.onselect)
    elif self['mode'] == 'ellipse':
      self._selector = EllipseSelector(self['axes'], self.onselect)
    plt.connect('key_press_event', self.toggle_selector)
    plt.show()

  __hash__ = object.__hash__  # dict is unhashable; we want identity-hash # type: ignore[assignment]

  # dotdict-style attribute access for the result fields. Read-only on purpose:
  # _compute_fn / _selector are kept as real instance attrs (not dict keys).
  def __getattr__(self, key):
    try:
      return self[key]
    except KeyError:
      raise AttributeError(key)

  def __dir__(self):
    return list(super().__dir__()) + list(self.keys())

  def toggle_selector(self, event):
    return

  def onselect(self, eclick, erelease):
    try:
      width  = abs(eclick.xdata - erelease.xdata)
      height = abs(eclick.ydata - erelease.ydata)
      self['rect'] = [min(eclick.xdata, erelease.xdata),
                      min(eclick.ydata, erelease.ydata),
                      width, height]

      st = self._compute_fn(**self)
      self.update(**st)

      # Print whichever fields are present for the active tool (opt-in via talk)
      if self.get('talk'):
        for k in ('rect', 'x', 'y', 'max', 'fwhm', 'radius_cystic', 'ctr_limit'):
          if k in self:
            print('%-15s : %s' % (k, self[k]))
        for k in sorted(self):
          if k.startswith('radius') and k.endswith('dB'):
            print('%-15s : %s' % (k, self[k]))

      self._selector.set_active(False)
    except Exception:
      import traceback
      traceback.print_exc()
      raise
    return self


def phantom():
  """Standard 5-Gaussian phantom. Sigma values 5, 10, 15, 20, 25 placed at
  display coords (0,0), (xmax,-70), (-xmax,-70), (-xmax,100), (xmax,100)
  with xmax=64.5 (sub-pixel). Returns expected FWHM for sigma=25 down to 5.
  """
  img_scale = 300
  x = np.linspace(-img_scale, img_scale, 2*img_scale+1)
  y = np.linspace(-img_scale, img_scale, 2*img_scale+1)
  xs, ys = np.meshgrid(x, y)

  sigmas = 5*np.arange(1, 6)   # [5, 10, 15, 20, 25]
  xmax  = 64.5
  ymax0 = 70
  ymax1 = 100

  z  = np.exp((1./(2*sigmas[0]**2)) * (-xs**2 - 8*ys**2))
  z += np.exp((1./(2*sigmas[1]**2)) * (-(xs-xmax)**2 - (ys-ymax0)**2))
  z += np.exp((1./(2*sigmas[2]**2)) * (-(xs+xmax)**2 - (ys-ymax0)**2))
  z += np.exp((1./(2*sigmas[3]**2)) * (-(xs+xmax)**2 - (ys+ymax1)**2))
  z += np.exp((1./(2*sigmas[4]**2)) * (-(xs-xmax)**2 - (ys+ymax1)**2))

  plt.figure()
  plt.imshow(z, extent=(float(np.min(x)), float(np.max(x)),
                        float(np.min(y)), float(np.max(y))))

  expected = (2*np.sqrt(2*np.log(2))*sigmas[4],
              2*np.sqrt(2*np.log(2))*sigmas[3],
              2*np.sqrt(2*np.log(2))*sigmas[2],
              2*np.sqrt(2*np.log(2))*sigmas[1],
              2*np.sqrt(2*np.log(2))*sigmas[0])
  print(textwrap.fill(
        "By selection a region containing a peak, you should obtain a FWHM "
        "of around 2*sqrt(2*log(2))*sigma. For the 5 objects shown you "
        "should obtain: %f, %f, %f, %f, and %f respectively." % expected, 80))
  return expected
