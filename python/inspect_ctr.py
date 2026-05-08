"""Interactive entry for clutter-to-total-energy ratio (CTR) and cystic
resolution. Mirrors the structure of inspect_fwhm.py but calls find_ctr
for the heavy lifting.
"""

from typing import overload, Union

import numpy as np

from matplotlib import pyplot as plt
plt.ion()

from dicts import dotdict
from inspect_common import (roi_mask, roi_basic_stats, roi_bbox_subset,
                            SelectorWrapper, phantom)
from find_ctr import find_ctr


@overload
def inspect_ctr(*, rect: None = ..., **kwargs) -> SelectorWrapper: ...
@overload
def inspect_ctr(*, rect: list, **kwargs) -> dotdict: ...
def inspect_ctr(*, rect=None, **kwargs) -> Union[SelectorWrapper, dotdict]:
  """
  inspect_ctr(rect=R, ctr=True, ctr_limit=20, mode='box'|'ellipse',
              log=False, contours='opencv.drawContours', show=True, axes=None)

  Without ``rect`` (rect=None) returns an interactive SelectorWrapper.

  Result struct contains:
      mean, max, min, sum, x, y         - basic ROI stats
      ctr_limit                         - threshold (dB)
      radius_cystic, radius{N}dB        - cystic resolution radius
      cystic_radii, cystic_ratio        - exact cumulative ratio (one step per pixel)
      radius, ct                        - 100-point summary (matlab-compatible)
  """
  options = dotdict({
      'log'        : False,
      'rect'       : rect,
      'mode'       : 'box',
      'show'       : True,
      'contours'   : 'opencv.drawContours',
      'ctr'        : True,    # full CT(r) curve
      'ctr_limit'  : 20,      # dB threshold for cystic resolution
      'axes'       : None,
  })
  options.update(kwargs)
  options.rect = rect  # explicit positional kwarg always wins

  if options.mode == 'ellipse' and options.contours == 'matplotlib.path':
    raise Exception('Ellipses not supported using matplotlib.path')

  if options.axes is None:
    options.axes = plt.gca()

  if options.rect is None:
    return SelectorWrapper(options, inspect_ctr)

  cdata, mask, xss, yss = roi_mask(options.rect, options)
  st = roi_basic_stats(cdata, mask, xss, yss)

  roidata = roi_bbox_subset(st, cdata, mask, xss, yss)
  cyst = find_ctr(*roidata, peak=(st.x, st.y),
                  ctr_limit=options.ctr_limit, ctr=options.ctr,
                  log=options.log)
  assert cyst is not None
  for k in cyst:
    st[k] = cyst[k]
  return st


def plot_ctr_ratio(m, sigma=None, ax=None, title=None):
  """Plot 10*log10(1 - E(r)/E_total) vs radius from an inspect_ctr result.
  Pass ``sigma`` to overlay the analytical curve for an unbounded 2-D
  Gaussian, where 1 - ratio = exp(-r^2/sigma^2)  ->  -10*r^2/(sigma^2 ln 10) dB.
  """
  if 'cystic_radii' not in m or 'cystic_ratio' not in m:
    raise ValueError('Result has no CTR data')

  if ax is None:
    _, ax = plt.subplots(figsize=(7, 5))

  ratio = np.asarray(m['cystic_ratio'])
  with np.errstate(divide='ignore'):
    y_num = 10.0 * np.log10(np.maximum(1.0 - ratio, 1e-300))
  ax.plot(m['cystic_radii'], y_num, 'b-', linewidth=1.0,
          label='numerical  10·log10(1 - E(r)/E_total)')

  if sigma is not None:
    rmax = float(m['cystic_radii'][-1])
    r_an = np.linspace(0.0, rmax, 500)
    y_an = -10.0 * r_an**2 / (sigma**2 * np.log(10.0))
    ax.plot(r_an, y_an, 'r--', linewidth=1.6,
            label=r'analytical:  $-\frac{10}{\ln 10}\cdot r^2/\sigma^2$,  $\sigma=%g$' % sigma)

  L = int(round(m.get('ctr_limit', 20)))
  if 'radius%ddB' % L in m:
    rL = m['radius%ddB' % L]
    ax.axhline(-L, color='k', linestyle=':', alpha=0.4)
    ax.axvline(rL, color='red', linestyle=':', alpha=0.5,
               label='r%ddB ≈ %.2f' % (L, rL))

  ax.set_xlabel('radius from peak (display units)')
  ax.set_ylabel('10·log10(1 - E(r)/E_total)  [dB]')
  ax.set_title(title or '1 - encircled energy ratio (dB)')
  ax.set_ylim(-2.5*L, 2.0)
  ax.set_xlim(0, m['cystic_radii'][-1])
  ax.grid(True, alpha=0.3)
  ax.legend(loc='upper right', fontsize=9)
  return ax


def inspect_ctr_demo(sigma=10):
  """One-shot demo on the standard phantom. Picks the peak with the chosen
  sigma, runs CTR with a reasonable rect, and overlays numerical+analytical."""
  phantom()
  peak_displays = {5: (0, 0), 10: (64.5, -70), 15: (-64.5, -70),
                   20: (-64.5, 100), 25: (64.5, 100)}
  if sigma not in peak_displays:
    raise ValueError('sigma must be one of %s' % list(peak_displays))
  cx, cy = peak_displays[sigma]
  half = max(5.0*sigma, 50.0)
  rect = [cx-half, cy-half, 2*half, 2*half]

  m = inspect_ctr(rect=rect, ctr=True, ctr_limit=20)

  fig, ax = plt.subplots(figsize=(8, 5))
  plot_ctr_ratio(m, sigma=sigma, ax=ax,
                 title='Encircled energy — σ=%d peak' % sigma)
  plt.tight_layout()
  plt.show()
  return m


def inspect_ctr_test():
  """Smoke test: build the phantom, run CTR on the σ=25 peak, check fields."""
  phantom()
  rect = [15, 50, 100, 100]
  m = inspect_ctr(rect=rect, ctr=True, ctr_limit=20, show=False)
  for key in ('radius20dB', 'radius_cystic', 'cystic_radii', 'cystic_ratio',
              'radius', 'ct'):
    assert key in m, 'missing key: %s' % key
  # Cystic radius should be positive and inside the rect
  assert 0 < m['radius20dB'] <= 100
  return m


# ----- interactive demo helpers -----

def _print_expected_ctr20():
  """For each phantom peak, print the analytical CTR_20 radius
  r = sigma * sqrt(L * ln(10) / 10)   with L = 20 dB.
  """
  factor = np.sqrt(20.0 * np.log(10.0) / 10.0)
  print("Expected CTR_20 radii (analytical, unbounded 2-D Gaussian):")
  for sigma in (5, 10, 15, 20, 25):
    print("  sigma=%2d  -> r20 = %.3f" % (sigma, sigma * factor))


def inspect_ctr_rect():
  phantom()
  _print_expected_ctr20()
  return inspect_ctr(rect=None, ctr=True, ctr_limit=20, mode='box')


def inspect_ctr_ellipse():
  phantom()
  _print_expected_ctr20()
  return inspect_ctr(rect=None, ctr=True, ctr_limit=20, mode='ellipse')


if __name__ == "__main__":
  import argparse

  demos = {
      'rect'    : inspect_ctr_rect,
      'ellipse' : inspect_ctr_ellipse,
      'sigma10' : lambda: inspect_ctr_demo(sigma=10),
  }

  parser = argparse.ArgumentParser(description=__doc__)
  group = parser.add_mutually_exclusive_group()
  group.add_argument('--test', action='store_true',
                     help='run smoke test (default)')
  group.add_argument('--demo', choices=sorted(demos), nargs='?', const='rect',
                     help='run an interactive demo (default: rect)')
  args = parser.parse_args()

  if args.demo:
    # Keep a reference so the SelectorWrapper (and its RectangleSelector)
    # is not garbage-collected before the user interacts with it.
    result = demos[args.demo]()
    plt.show(block=True)
  else:
    inspect_ctr_test()
    print('inspect_ctr: PASS')
