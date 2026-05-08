import numpy as np

from dicts import dotdict


def find_ctr(*args, **kwargs):
  """
  st = find_ctr(cdata, (ytop, ybot), (xleft, xright), mask, peak=(x, y))

  Cumulative encircled energy and cystic resolution for a 2-D peak.

  Pixels inside ``mask`` are converted to energy (cdata**2 if log=False,
  10**(cdata/10) if log=True), sorted by Euclidean distance from ``peak``
  in display coordinates, and cumulatively summed. The cystic radius is
  the smallest distance whose cumulative ratio reaches
  (1 - 10**(-ctr_limit/10)).

  Keyword options:
      ctr_limit  threshold in dB (default 20  ->  99% of energy)
      ctr        bool, if True also fill st.radius / st.ct (100-point summary)
      log        bool, treat cdata as dB (default False -> amplitude)
      peak       (x, y) peak in display coords; if None, max of masked roi

  Returns dotdict with:
      radius_cystic    - the cystic radius
      radius{N}dB      - alias e.g. radius20dB for the same value
      ctr_limit        - threshold used
      cystic_radii     - sorted distances, one per masked pixel
      cystic_ratio     - cumulative E(r)/E_total at those distances
      radius           - 100-point radii (only if ctr=True)
      ct               - 10*log10(1 - ratio) in dB (only if ctr=True)
  """
  options = dotdict({
      'ctr_limit' : 20,
      'ctr'       : False,
      'log'       : False,
      'peak'      : None,
  })

  if len(args) == 1 and isinstance(args[0], str) and args[0] == 'test':
    return find_ctr_test()

  cdata           = args[0]
  (ytop, ybot)    = args[1]
  (xleft, xright) = args[2]
  mask            = args[3]

  options.update(**kwargs)

  (ny, nx) = cdata.shape
  xs = np.linspace(xleft, xright, nx)
  ys = np.linspace(ytop,  ybot,  ny)
  xss, yss = np.meshgrid(xs, ys)

  m = mask.astype(bool) if mask is not None else np.ones(cdata.shape, dtype=bool)

  # Peak: caller-provided, otherwise max of masked region
  if options.peak is None:
    masked_vals = cdata[m]
    if masked_vals.size == 0:
      raise Exception('Empty mask')
    masked_imax = int(masked_vals.argmax())
    (subiy, subix) = np.where(m)
    peak_x = float(xs[subix[masked_imax]])
    peak_y = float(ys[subiy[masked_imax]])
  else:
    peak_x, peak_y = options.peak

  energy = np.power(10.0, cdata/10.0) if options.log else np.square(cdata)

  e = energy[m]
  d = np.sqrt((xss[m] - peak_x)**2 + (yss[m] - peak_y)**2)

  order    = np.argsort(d)
  sorted_d = d[order]
  cum      = np.cumsum(e[order])
  total    = float(cum[-1])

  ctr_limit   = float(options.ctr_limit)
  target_frac = 1.0 - 10.0**(-ctr_limit/10.0)
  target      = target_frac * total

  idx = int(np.searchsorted(cum, target, side='left'))
  if idx >= len(sorted_d):
    radius_cystic = float(sorted_d[-1])
  else:
    prev_cum = float(cum[idx-1])      if idx > 0 else 0.0
    next_cum = float(cum[idx])
    prev_d   = float(sorted_d[idx-1]) if idx > 0 else 0.0
    next_d   = float(sorted_d[idx])
    frac = (target - prev_cum)/(next_cum - prev_cum) if next_cum > prev_cum else 0.0
    radius_cystic = prev_d + frac*(next_d - prev_d)

  st = dotdict()
  st.ctr_limit     = ctr_limit
  st.radius_cystic = radius_cystic
  setattr(st, 'radius%ddB' % int(round(ctr_limit)), radius_cystic)
  st.cystic_radii  = sorted_d
  st.cystic_ratio  = cum / total

  if options.ctr:
    rmax  = float(sorted_d[-1])
    radii = np.linspace(rmax/100.0, rmax, 100)
    j     = np.searchsorted(sorted_d, radii, side='right') - 1
    j     = np.clip(j, 0, len(cum)-1)
    ratio = cum[j] / total
    with np.errstate(divide='ignore', invalid='ignore'):
      ct = np.where(ratio < 1.0,
                    10.0*np.log10(np.maximum(1.0 - ratio, 1e-300)),
                    -np.inf)
    st.radius = radii
    st.ct     = ct

  return st


def find_ctr_test():
  """Synthetic 2-D Gaussian; verifies the cystic radius matches sigma*sqrt(ln 2/4/10)."""
  N = 401
  ext = 50.0
  xs = np.linspace(-ext, ext, N)
  ys = np.linspace(-ext, ext, N)
  xss, yss = np.meshgrid(xs, ys)
  sigma = 5.0
  cdata = np.exp(-(xss**2 + yss**2) / (2*sigma**2))
  mask = np.ones_like(cdata, dtype=bool)

  # ratio of energies (cdata**2): ratio(r) = 1 - exp(-r^2/sigma^2)
  for limit, target in [(3, 0.5), (10, 0.9)]:
    st = find_ctr(cdata, (ext, -ext), (-ext, ext), mask,
                     peak=(0.0, 0.0), ctr_limit=limit)
    expected = sigma * np.sqrt(np.log(1.0/(1.0 - target)))
    err = abs(st.radius_cystic - expected)
    assert err < 0.2, ('cystic limit=%d expected ~%.3f got %.3f'
                        % (limit, expected, st.radius_cystic))
  return None


if __name__ == '__main__':
  find_ctr('test')
  print('find_ctr: PASS')
