"""Interactive entry for Speckle Information Density (SID).

Mirrors inspect_ctr.py but defers to find_speckle.py for the auto-covariance
based correlation length estimation. Works on either linear-amplitude
envelope data (log=False) or 20*log10 envelope (log=True).

For the underlying model (Rayleigh envelope SNR = 1.91, N_eff = (snr0/1.91)**2,
correlation length S = sigma * sqrt(2 pi) ~ 1.0645 * FWHM, and
SID = N_eff / (Sx * Sy)), see the module docstring of ``find_speckle.py``.

Result struct fields produced by ``inspect_sid``:

    mean, max, min, sum, x, y     basic ROI stats (peak in display coords)
    snr0                           mean / std of the (linear) ROI envelope
    Neff                           (snr0 / 1.91)**2 -- effective looks
    Sx, Sy                         correlation lengths (display units)
    SID                            Neff / (Sx * Sy)
    Cx, Cy, lags_x, lags_y         accumulated, normalised auto-covariances
"""

from typing import overload, Union

import numpy as np

from matplotlib import pyplot as plt
plt.ion()

from dicts import dotdict
from inspect_common import (roi_mask, roi_basic_stats, roi_bbox_subset,
                            SelectorWrapper)
from find_speckle import find_speckle, speckle_phantom


@overload
def inspect_sid(*, rect: None = ..., **kwargs) -> SelectorWrapper: ...
@overload
def inspect_sid(*, rect: list, **kwargs) -> dotdict: ...
def inspect_sid(*, rect=None, **kwargs) -> Union[SelectorWrapper, dotdict]:
  """
  inspect_sid(rect=R, log=False/True, mode='box'|'ellipse',
              nover=4, fit='log-linear'|'ls', show=True, axes=None)

  Without ``rect`` (rect=None) returns an interactive SelectorWrapper.

  Result struct (dotdict) contains:
      rect                          - the selected rect (for re-running)
      x, y                          - peak location in display coords
      mean, var                     - first-order ROI stats (linear amp.)
      snr0                          - mean / sqrt(var)
      Neff                          - (snr0 / 1.91)^2
      Sx, Sy                        - correlation lengths (display units)
      SID                           - Neff / (Sx * Sy)
      nover, fit, log               - upsampling factor, fit method, and
                                      whether the data was treated as dB
                                      (needed to interpret the precision of
                                      Sx, Sy, SID and to catch the forgot-
                                      log-compression foot-gun)
  """
  options = dotdict({
      'log'        : False,
      'rect'       : rect,
      'mode'       : 'box',
      'show'       : True,
      'talk'       : False,
      'contours'   : 'opencv.drawContours',
      'nover'      : 4,
      'fit'        : 'log-linear',
      'axes'       : None,
  })
  options.update(kwargs)
  options['rect'] = rect

  if options['mode'] == 'ellipse' and options['contours'] == 'matplotlib.path':
    raise Exception('Ellipses not supported using matplotlib.path')

  if options['axes'] is None:
    options['axes'] = plt.gca()

  if options['rect'] is None:
    return SelectorWrapper(options, inspect_sid)

  cdata, mask, xss, yss = roi_mask(options['rect'], options)
  st = roi_basic_stats(cdata, mask, xss, yss)

  roidata = roi_bbox_subset(st, cdata, mask, xss, yss)
  spk = find_speckle(*roidata,
                     log=options['log'],
                     nover=options['nover'],
                     fit=options['fit'])
  assert spk is not None

  # Lean result: drop bbox bookkeeping (_subiy/_subix), curves (Cx, Cy,
  # lags_x, lags_y) and per-pixel summary stats (sum, min, max). Keep rect
  # for re-runs/automation, and nover/fit so the caller can interpret the
  # precision of the correlation lengths.
  out = dotdict()
  out['rect']  = options['rect']
  out['x']     = st['x']
  out['y']     = st['y']
  out['mean']  = st['mean']
  out['var']   = spk['var']
  out['snr0']  = spk['snr0']
  out['Neff']  = spk['Neff']
  out['Sx']    = spk['Sx']
  out['Sy']    = spk['Sy']
  out['SID']   = spk['SID']
  out['nover'] = options['nover']
  out['fit']   = options['fit']
  out['log']   = options['log']
  return out


def speckle_phantom_show(sigma_x=3.0, sigma_y=3.0, ny=300, nx=300, log=True,
                         seed=0):
  """Build the scatterers+PSF speckle phantom and display it."""
  img = speckle_phantom(ny, nx, sigma_x=sigma_x, sigma_y=sigma_y,
                        seed=seed, log=log)
  plt.figure()
  if log:
    vmin = -60
    plt.imshow(img, vmin=vmin, vmax=0, cmap='gray',
               extent=(0, nx-1, ny-1, 0))
    plt.title('Speckle phantom (dB), σ=(%g, %g)' % (sigma_x, sigma_y))
  else:
    plt.imshow(img, cmap='gray', extent=(0, nx-1, ny-1, 0))
    plt.title('Speckle phantom (envelope), σ=(%g, %g)' % (sigma_x, sigma_y))
  plt.colorbar()
  return img


def inspect_sid_test():
  """Smoke test: build a log-compressed speckle phantom, run inspect_sid on
  a generous interior box, and check the SID/Sx/Sy come out sensible."""
  sigma = (3.0, 4.0)
  img = speckle_phantom_show(sigma_x=sigma[0], sigma_y=sigma[1],
                             ny=300, nx=300, log=True, seed=1)
  pad = 30
  ny, nx = img.shape
  rect = [pad, pad, nx-2*pad, ny-2*pad]
  m = inspect_sid(rect=rect, log=True, show=False)
  assert m['Sx'] > 0 and m['Sy'] > 0
  assert m['SID'] > 0
  assert abs(m['snr0'] - np.sqrt(np.pi/(4-np.pi)))/m['snr0'] < 0.05
  for axis, expected in zip(('Sx', 'Sy'), sigma):
    val = m[axis]
    assert 0.4*expected < val < 4.0*expected, (
        '%s=%.3f vs expected ~%.3f' % (axis, val, expected))
  plt.close('all')
  return m


# ----- interactive demo helpers -----

def _expected_S(sigma_psf):
  """Analytical correlation length for a Gaussian-PSF speckle phantom:
  S = sqrt(2*pi) * sigma_PSF. See find_speckle.py module docstring."""
  return float(np.sqrt(2*np.pi) * sigma_psf)


def inspect_sid_rect():
  sx, sy = 4.0, 4.0
  speckle_phantom_show(sigma_x=sx, sigma_y=sy, log=True, seed=2)
  print("Select a homogeneous region with the mouse.")
  print("Expected Sx ~ Sy ~ %.2f  (sqrt(2*pi) * sigma_PSF, sigma_PSF=%g)"
        % (_expected_S(sx), sx))
  print("Expected snr0 ~ 1.913  (Rayleigh, single-look) -> Neff ~ 1")
  return inspect_sid(rect=None, log=True, mode='box')


def inspect_sid_ellipse():
  sx, sy = 3.0, 5.0
  speckle_phantom_show(sigma_x=sx, sigma_y=sy, log=True, seed=3)
  print("Select an elliptical region.")
  print("Expected Sx ~ %.2f, Sy ~ %.2f  (sqrt(2*pi) * sigma_PSF)"
        % (_expected_S(sx), _expected_S(sy)))
  print("Expected snr0 ~ 1.913  (Rayleigh, single-look) -> Neff ~ 1")
  return inspect_sid(rect=None, log=True, mode='ellipse')


def inspect_sid_demo(sigma_x=3.0, sigma_y=4.0):
  """One-shot non-interactive demo: build the phantom, run inspect_sid on
  a generous interior box, print the results."""
  img = speckle_phantom_show(sigma_x=sigma_x, sigma_y=sigma_y,
                             ny=300, nx=300, log=True, seed=7)
  pad = 30
  ny, nx = img.shape
  rect = [pad, pad, nx-2*pad, ny-2*pad]
  m = inspect_sid(rect=rect, log=True)
  print('snr0 = %.3f, Neff = %.3f' % (m['snr0'], m['Neff']))
  print('Sx   = %.3f (expected ~%.2f = sqrt(2*pi)*%g)'
        % (m['Sx'], _expected_S(sigma_x), sigma_x))
  print('Sy   = %.3f (expected ~%.2f = sqrt(2*pi)*%g)'
        % (m['Sy'], _expected_S(sigma_y), sigma_y))
  print('SID  = %.5f  (= Neff/(Sx*Sy) = %.5f)'
        % (m['SID'], m['Neff']/(m['Sx']*m['Sy'])))
  plt.show()
  return m


if __name__ == "__main__":
  import argparse

  demos = {
      'rect'    : inspect_sid_rect,
      'ellipse' : inspect_sid_ellipse,
      'auto'    : inspect_sid_demo,
  }

  parser = argparse.ArgumentParser(description=__doc__)
  group = parser.add_mutually_exclusive_group()
  group.add_argument('--test', action='store_true',
                     help='run smoke test (default)')
  group.add_argument('--demo', choices=sorted(demos), nargs='?', const='rect',
                     help='run an interactive demo (default: rect)')
  args = parser.parse_args()

  if args.demo:
    result = demos[args.demo]()
    plt.show(block=True)
  else:
    inspect_sid_test()
    print('inspect_sid: PASS')
