"""Interactive entry for FWHM and basic ROI stats.

CTR / cystic resolution lives in inspect_ctr.py; common selector and ROI
plumbing in inspect_common.py.
"""

from typing import overload, Union

import numpy as np

from matplotlib import pyplot as plt
plt.ion()

from dicts import dotdict
from inspect_common import (roi_mask, roi_basic_stats, roi_bbox_subset,
                            SelectorWrapper, phantom)
from find_max  import find_max
from find_fwhm import find_fwhm


@overload
def inspect_fwhm(*, rect: None = ..., **kwargs) -> SelectorWrapper: ...
@overload
def inspect_fwhm(*, rect: list, **kwargs) -> dotdict: ...
def inspect_fwhm(*, rect=None, **kwargs) -> Union[SelectorWrapper, dotdict]:
  """
  inspect_fwhm(rect=R, fwhm=True/False, mode='box'|'ellipse', nover=N, order=K)

  Without ``rect`` (rect=None) returns an interactive SelectorWrapper which
  spawns a RectangleSelector or EllipseSelector on the current axes.

  Result struct (dotdict) contains:
      rect                          - the selected rect (for re-running)
      mean                          - ROI mean
      x, y                          - peak location in display coords
      fwhm                          - (fwhm_x, fwhm_y), if fwhm=True
      nover, order                  - oversampling/spline order used
                                      (needed to interpret the result)
  """
  options = dotdict({
      'log'      : False,
      'fwhm'     : False,
      'rect'     : rect,
      'mode'     : 'box',
      'show'     : True,
      'talk'     : False,
      'contours' : 'opencv.drawContours',
      'engine'   : 'RectBivariateSpline',
      'order'    : 3,    # spline order: 0,1,3,5
      'nover'    : 1,    # oversampling factor used in find_max / find_fwhm
      'axes'     : None,
  })
  options.update(kwargs)
  options['rect'] = rect  # explicit positional kwarg always wins

  if options['mode'] == 'ellipse' and options['contours'] == 'matplotlib.path':
    raise Exception('Ellipses not supported using matplotlib.path')

  if options['axes'] is None:
    options['axes'] = plt.gca()

  if options['order'] not in [0, 1, 3, 5]:
    raise Exception('Interpolation order %d not supported' % options['order'])

  if options['rect'] is None:
    return SelectorWrapper(options, inspect_fwhm)

  cdata, mask, xss, yss = roi_mask(options['rect'], options)
  st = roi_basic_stats(cdata, mask, xss, yss)

  nover = options['nover']
  order = options['order']
  fwhm_xy = None
  if nover > 1 or options['fwhm']:
    roidata = roi_bbox_subset(st, cdata, mask, xss, yss)
    if nover > 1:
      st1 = find_max(*roidata, nover=nover, order=order,
                     engine=options['engine'])
      assert st1 is not None
      st['x'] = st1['x']
      st['y'] = st1['y']
    if options['fwhm']:
      st1 = find_fwhm(*roidata, nover=nover, order=order,
                      log=options['log'])
      assert st1 is not None
      fwhm_xy = st1['fwhm']

  # Lean result: drop bbox bookkeeping (_subiy/_subix) and per-pixel
  # summary stats (sum, min, max). Keep rect for re-runs/automation, and
  # nover/order so the caller can interpret the precision of the result.
  out = dotdict()
  out['rect']  = options['rect']
  out['mean']  = st['mean']
  out['x']     = st['x']
  out['y']     = st['y']
  out['nover'] = nover
  out['order'] = order
  if fwhm_xy is not None:
    out['fwhm'] = fwhm_xy
  return out


# ----- backward-compatible alias -----
def inspect_fwhm_phantom():
  """Kept for older scripts. Prefer ``from inspect_common import phantom``."""
  return phantom()


# ----- test helpers -----

def inspect_fwhm_test():
  """Run all unit tests."""
  inspect_fwhm_test_orientation()
  inspect_fwhm_test_inclusion_of_points_mpl_path()
  inspect_fwhm_test_inclusion_of_points_opencv()
  inspect_fwhm_max_location()
  inspect_fwhm_test_non_square()
  inspect_fwhm_cubic_interpolation_test_nover_2()


def inspect_fwhm_square_image():
  img = np.c_[4*[np.arange(1,5)]].reshape(2,4,2).T.reshape(4,4).T
  fh = plt.figure()
  wy, wx = [(l-1.0)/2 for l in img.shape]
  plt.imshow(img, extent=(-wx, wx, -wy, wy))
  plt.colorbar()
  return (fh, wx, wy)


def inspect_fwhm_test_orientation():
  # The boundary-rect mask includes a mixed band of pixels via floor()
  # rounding, so we check `max` (highest value in the selected quadrant)
  # via the lower-level roi_mask/roi_basic_stats helpers.
  from inspect_common import roi_mask, roi_basic_stats
  (fh, wx, wy) = inspect_fwhm_square_image()
  options = dotdict({'show': False, 'mode': 'box',
                     'contours': 'opencv.drawContours', 'axes': plt.gca()})
  rects = [[-wx,   0, wx, wy],
           [0,     0, wx, wy],
           [-wx, -wy, wx, wy],
           [0,   -wy, wx, wy]]
  for iRect in range(len(rects)):
    cdata, mask, xss, yss = roi_mask(rects[iRect], options)
    st = roi_basic_stats(cdata, mask, xss, yss)
    assert st['max'] == float(iRect+1)
  plt.close(fh)


def inspect_fwhm_test_non_square():
  from inspect_common import roi_mask, roi_basic_stats
  img = np.c_[8*[np.arange(1,5)]].reshape(4,4,2).T.reshape(4,8).T
  fh = plt.figure()
  wy, wx = [(l-1.0)/2 for l in img.shape]
  plt.imshow(img, extent=(-wx, wx, -wy, wy))
  options = dotdict({'show': False, 'mode': 'box',
                     'contours': 'matplotlib.path', 'axes': plt.gca()})
  rects = [[-wx,   0, wx, wy],
           [0,     0, wx, wy],
           [-wx, -wy, wx, wy],
           [0,   -wy, wx, wy]]
  for iRect in range(len(rects)):
    cdata, mask, xss, yss = roi_mask(rects[iRect], options)
    st = roi_basic_stats(cdata, mask, xss, yss)
    assert st['max'] == float(iRect+1)
  plt.close(fh)


def inspect_fwhm_test_inclusion_of_points_mpl_path():
  # Pixel-count / inclusion checks now go via roi_mask directly, since the
  # inspect_fwhm public result no longer exposes 'sum'.
  from inspect_common import roi_mask
  options = dotdict({'contours': 'matplotlib.path', 'mode': 'box',
                     'show': False})
  img = np.c_[4*[np.arange(1,5)]].reshape(2,4,2).T.reshape(4,4).T
  fh = plt.figure()
  wy, wx = [(l-1.0)/2 for l in img.shape]
  plt.imshow(img, extent=(-wx, wx, -wy, wy))
  options['axes'] = plt.gca()
  rects = [[-wx,   0, wx, wy],
           [0,     0, wx, wy],
           [-wx, -wy, wx, wy],
           [0,   -wy, wx, wy]]
  for iRect in range(len(rects)):
    st = inspect_fwhm(rect=rects[iRect], **options)
    assert st.get('mean') == float(iRect+1)

  expected_sums = [(-wx,   0, wx, wy, 2.0),
                   (0,     0, wx, wy, 4.0),
                   (-wx, -wy, wx, wy, 3.0),
                   (0,   -wy, wx, wy, 4.0)]
  for x, y, w, h, expected in expected_sums:
    cdata, mask, _, _ = roi_mask([x, y, w, h], options)
    assert (cdata*mask).sum() == expected

  wx = wx + 0.5
  wy = wy + 0.5
  rects = [[-wx,   0, wx, wy],
           [0,     0, wx, wy],
           [-wx, -wy, wx, wy],
           [0,   -wy, wx, wy]]
  for iRect in range(len(rects)):
    cdata, mask, _, _ = roi_mask(rects[iRect], options)
    assert (cdata*mask).sum() == 4.0*(iRect+1)
  plt.close(fh)


def inspect_fwhm_test_inclusion_of_points_opencv():
  options = dotdict({'contours': 'opencv.drawContours'})
  img = np.c_[4*[np.arange(1,5)]].reshape(2,4,2).T.reshape(4,4).T
  fh = plt.figure()
  wy, wx = [(l-1.0)/2 for l in img.shape]
  plt.imshow(img, extent=(-wx, wx, -wy, wy))
  dx, dy = 1.0, 1.0
  rects = [[  -wx, wy-dy, dx, dy],
           [wx-dx, wy-dy, dx, dy],
           [  -wx,   -wy, dx, dy],
           [wx-dx,   -wy, dx, dy]]
  # Single-pixel rects: mean is sufficient (== max == min for one pixel).
  for iRect in range(len(rects)):
    st = inspect_fwhm(rect=rects[iRect], **options)
    assert st.get('mean') == float(iRect+1)
  plt.close(fh)


def inspect_fwhm_max_location():
  img = np.zeros((4, 4), dtype=np.float64)
  img[2, 2] = 1.0
  fh = plt.figure()
  wy, wx = [(l-1.0)/2 for l in img.shape]
  plt.imshow(img, extent=(-wx, wx, -wy, wy))
  wx = wx + 0.5
  wy = wy + 0.5
  st = inspect_fwhm(rect=[-wx, -wy, 2*wx, 2*wy])
  assert st.get('x') == 0.5
  assert st.get('y') == -0.5
  plt.close(fh)


def inspect_fwhm_cubic_interpolation_test_nover_2():
  nx = 20
  dx = 1.0
  xs = (np.arange(nx) - (nx-1.0)/2)*dx
  z = -15*xs**2 + 60*xs + 200
  imax = z.argmax()
  xmax = xs[imax]
  nover = 2
  z = z[0:nx:nover]
  img = np.c_[nx//nover * [z]]
  xlim = (float(xs[0]), float(xs[nx-nover]))
  fh = plt.figure()
  plt.imshow(img, extent=xlim + xlim)
  dx = nover * dx
  st = inspect_fwhm(rect=[xlim[0]-dx/2, xlim[0]-dx/2, (xlim[1]-xlim[0])+dx,
                          (xlim[1]-xlim[0])+dx], nover=nover, engine='PIL')
  if st.get('x') != xmax:
    print("st.x: %f, xmax: %f" % (st.x, xmax))
  assert st.get('x') == xmax
  plt.close(fh)


# ----- demo helpers -----

def inspect_fwhm_rect():
  inspect_fwhm_phantom()
  return inspect_fwhm(rect=None, fwhm=True, nover=10, order=1, mode='box', engine='zoom')


def inspect_fwhm_fwhm():
  inspect_fwhm_phantom()
  return inspect_fwhm(rect=None, fwhm=True, order=3, nover=2)


def inspect_fwhm_ellipse():
  inspect_fwhm_phantom()
  return inspect_fwhm(rect=None, fwhm=True, mode='ellipse', nover=20, order=3)


def inspect_fwhm_test_fwhm():
  results = inspect_fwhm_phantom()
  m = inspect_fwhm(rect=[25, 50, 100, 100], fwhm=True, order=3, nover=2)
  assert m.fwhm[0] == np.ceil(results[0])
  m = inspect_fwhm(rect=[-120, 50, 100, 100], fwhm=True, order=3, nover=2)
  assert m.fwhm[0] == np.ceil(results[1])
  m = inspect_fwhm(rect=[-120, -120, 100, 100], fwhm=True, order=3, nover=2)
  assert m.fwhm[0] == np.ceil(results[2])
  m = inspect_fwhm(rect=[25, -100, 100, 100], fwhm=True, order=3, nover=2)
  assert m.fwhm[0] == np.ceil(results[3])
  m = inspect_fwhm(rect=[-25, -25, 50, 50], fwhm=True, order=3, nover=2)
  assert m.fwhm[0] == np.ceil(results[4])


if __name__ == "__main__":
  import argparse

  demos = {
      'rect'    : inspect_fwhm_rect,
      'fwhm'    : inspect_fwhm_fwhm,
      'ellipse' : inspect_fwhm_ellipse,
  }

  parser = argparse.ArgumentParser(description=__doc__)
  group = parser.add_mutually_exclusive_group()
  group.add_argument('--test', action='store_true',
                     help='run unit tests (default)')
  group.add_argument('--demo', choices=sorted(demos), nargs='?', const='fwhm',
                     help='run an interactive demo (default: fwhm)')
  args = parser.parse_args()

  if args.demo:
    # Keep a reference so the SelectorWrapper (and its RectangleSelector)
    # is not garbage-collected before the user interacts with it.
    result = demos[args.demo]()
    plt.show(block=True)
  else:
    inspect_fwhm_test()
