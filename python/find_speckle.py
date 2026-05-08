"""Auto-covariance based correlation length and Speckle Information Density.

Python port of matlab/inspect_snr.m. Given an ROI of envelope-detected
ultrasound speckle, this module estimates the per-axis correlation lengths
Sx, Sy and combines them with the first-order ROI statistics to produce the
Speckle Information Density (SID).


Model
-----
For fully-developed speckle the complex RF signal is a circular Gaussian
random process; its envelope (modulus) is Rayleigh distributed with
parameter sigma:

    mean = sigma * sqrt(pi/2)
    std  = sigma * sqrt((4 - pi)/2)

so the *theoretical* envelope SNR of one independent Rayleigh sample is

    1.91 = sqrt(pi / (4 - pi))    (more precisely 1.91306...)

When N independent looks are combined (frequency / spatial compounding,
persistence, smoothing) the mean is unchanged but the std drops as
1/sqrt(N). The measured ROI SNR therefore scales as

    snr0 = mean(ROI) / std(ROI)  ~  1.91 * sqrt(N_eff)

which inverts to

    N_eff = (snr0 / 1.91)**2     -- effective number of independent looks


Correlation length and its relation to FWHM
-------------------------------------------
Each row (column) of the ROI is cubic-spline upsampled, its 'coeff'-
normalised auto-covariance is accumulated across rows (columns), and the
central lobe is fit to a Gaussian C(x) = A * exp(-(x - mu)**2 / (2 sigma**2))
with peak normalised to ~1. The correlation length is the *area under the
unit-peak lobe* -- the equivalent rectangular width of perfectly correlated
samples:

    S = integral C(x) dx = A * sigma * sqrt(2*pi)

For a Gaussian lobe this is closely related to the FWHM:

    FWHM = 2 * sqrt(2 ln 2) * sigma  ~  2.355 * sigma
    S    = sigma * sqrt(2 * pi)      ~  2.507 * sigma
    S / FWHM = sqrt(pi / (4 ln 2))   ~  1.0645

So S and FWHM are numerically within ~6%. They differ in meaning:
FWHM is a level-crossing width, while S is the area under the normalised
lobe -- the natural denominator for "independent samples per unit area".


Speckle Information Density
---------------------------
Combining the two:

    SID = N_eff / (Sx * Sy)

This has units of *independent samples per unit area*. For a raw single-
look image of fully-developed speckle, snr0 ~ 1.91, N_eff ~ 1, and
SID ~ 1/(Sx * Sy) -- the inverse area of one speckle cell. After
compounding/persistence the speckle cell size (Sx, Sy) is unchanged but
N_eff grows, and SID rises to reflect the extra independent looks the
system has packed into each cell.


Implementation outline
----------------------
  1. cubic-spline upsample each row/column by ``nover``,
  2. compute 'coeff'-normalised auto-covariance per row/column,
  3. zero-pad to a common length and sum across rows (columns),
  4. cut out the central lobe via ``cx_cutoff`` / ``cy_cutoff``,
  5. fit a Gaussian (log-linear via polyfit, or non-linear LS),
  6. S = A * sigma * sqrt(2*pi); Neff = (snr0/1.91)**2;  SID = Neff/(Sx*Sy).
"""

import numpy as np

from scipy.interpolate import CubicSpline
from scipy.optimize    import minimize

from dicts import dotdict


_RAYLEIGH_SNR = np.sqrt(np.pi / (4.0 - np.pi))   # 1.9130583...


def _spline_upsample(x, nover):
  """Match matlab interp1(0:nover:nover*(n-1), x, 0:1:nover*(n-1), 'spline')."""
  n = len(x)
  if n < 2 or nover <= 1:
    return np.asarray(x, dtype=float)
  t      = np.arange(n, dtype=float)
  t_fine = np.arange(nover*(n-1) + 1, dtype=float) / nover
  return CubicSpline(t, x)(t_fine)


def _autocov_coeff(x):
  """Auto-covariance with matlab's 'coeff' normalisation (peak == 1).

  c[k] = sum_n (x[n+k]-mean)*(x[n]-mean)  scaled so max(c) == 1.
  Returns array of length 2*len(x)-1, centred at the zero lag.
  """
  xc = x - x.mean()
  c  = np.correlate(xc, xc, mode='full')
  m  = c.max()
  if m > 0:
    c = c / m
  return c


def _accumulate_axis(values_per_line, lengths_per_line, nover, max_line_len):
  """Sum zero-padded auto-covariances of equal centred length.

  ``max_line_len`` is the longest *original* line length in samples. The
  oversampled line has nover*(L-1)+1 points, its xcov has 2*N-1 points.
  We pad each xcov with zeros so they all share length 2*nover*(max_line_len-1)-1
  (matches the matlab `ncx`/`ncy` formula: 2*nover*(1+max-min)-1 with min=0).
  """
  ncx = 2*nover*(max_line_len - 1) + 2*nover - 1   # 2*nover*max_line_len - 1
  # NB: matlab uses 2*nover*(1 + (max-min)) - 1 with (max-min)+1 == max_line_len,
  # giving 2*nover*max_line_len - 1, the same as above.
  H = np.zeros(ncx, dtype=float)
  for vals, L in zip(values_per_line, lengths_per_line):
    if L < 2:
      continue
    up = _spline_upsample(vals, nover)
    c  = _autocov_coeff(up)
    pad_left = (ncx - len(c)) // 2
    pad_right = ncx - len(c) - pad_left
    H += np.r_[np.zeros(pad_left), c, np.zeros(pad_right)]
  if H.max() > 0:
    H = H / H.max()
  return H


def _gauss_loglinear_fit(x, y):
  """Fit y ~= A*exp(-(x-mu)^2/(2 sigma^2)) by quadratic polyfit on log(y)."""
  m = y > 0
  if m.sum() < 3:
    raise ValueError('Too few positive samples for log-linear Gaussian fit')
  p = np.polyfit(x[m], np.log(y[m]), 2)
  a2, a1, a0 = p
  if a2 >= 0:
    raise ValueError('Concave-up parabola in log-domain: not a Gaussian peak')
  sigma = np.sqrt(-1.0 / (2.0*a2))
  mu    = a1 * sigma**2
  A     = np.exp(a0 + mu**2 / (2.0*sigma**2))
  return A, mu, sigma


def _gauss_ls_fit(x, y):
  v  = np.maximum(y, 0.0)
  s  = v.sum()
  if s <= 0:
    raise ValueError('All-zero curve in LS Gaussian fit')
  mu0    = (v * x).sum() / s
  sigma0 = np.sqrt((v * (x - mu0)**2).sum() / s)
  A0     = float(np.max(y))
  def loss(p):
    mu, sigma, A = p
    if sigma <= 0:
      return 1e12
    return float(np.sum((A*np.exp(-0.5*((x-mu)/sigma)**2) - y)**2))
  res = minimize(loss, x0=[mu0, sigma0, A0], method='Nelder-Mead',
                 options={'xatol': 1e-4, 'fatol': 1e-6})
  mu, sigma, A = res.x
  return float(A), float(mu), float(abs(sigma))


def _central_lobe(curve):
  """Indices [i_start, i_end] (inclusive) of the central positive lobe.

  Locates the first zero-crossing on each side of the (positive) peak.
  No tuning parameters: the central lobe is by construction the only
  contiguous run of strictly-positive samples surrounding the maximum.
  """
  n  = len(curve)
  cx = int(np.argmax(curve))       # peak (== centre when curve is symmetric)

  # Right side: walk outward, stop at the first non-positive sample.
  right = curve[cx:]
  neg_r = np.where(right <= 0)[0]
  i_end = (cx + int(neg_r[0]) - 1) if neg_r.size else (n - 1)

  # Left side: walk outward, stop at the last non-positive sample before cx.
  left = curve[:cx+1]
  neg_l = np.where(left <= 0)[0]
  i_start = (int(neg_l[-1]) + 1) if neg_l.size else 0

  if i_end <= i_start + 1:
    raise ValueError('Central positive lobe too narrow for a Gaussian fit')
  return i_start, i_end


def find_speckle(*args, **kwargs):
  """
  st = find_speckle(cdata, (ytop, ybot), (xleft, xright), mask)

  Estimate correlation lengths Sx, Sy and Speckle Information Density of the
  envelope-detected speckle inside ``mask``. ``cdata`` is the bounding-box
  subset (as produced by ``roi_bbox_subset``) and the bounds give the
  display-coordinate extent of that subset.

  Keyword options:
      log       treat cdata as 20*log10 amplitude (default False)
      nover     spline upsampling factor along each line (default 4)
      fit       'log-linear' (default) or 'ls'

  The central lobe of the auto-covariance is isolated by first-zero-
  crossing detection on either side of the peak -- no manual cutoffs.

  Returns dotdict with keys:
      mean, var          first-order ROI stats (linear amplitude)
      snr0               mean / sqrt(var)
      Neff               (snr0 / 1.91)^2  (effective independent samples)
      Sx, Sy             correlation lengths in display units
      SID                Neff / (Sx * Sy)
      Cx, Cy             accumulated and normalised auto-covariance curves
      lags_x, lags_y     lag axes (display units) for Cx, Cy
  """
  options = dotdict({
      'log'       : False,
      'nover'     : 4,
      'fit'       : 'log-linear',
  })

  if len(args) == 1 and isinstance(args[0], str) and args[0] == 'test':
    return find_speckle_test()

  cdata           = np.asarray(args[0])
  (ytop, ybot)    = args[1]
  (xleft, xright) = args[2]
  mask            = args[3]

  options.update(**kwargs)

  if options['fit'] not in ('log-linear', 'ls'):
    raise ValueError("fit must be 'log-linear' or 'ls'")

  if mask is None:
    mask = np.ones(cdata.shape, dtype=bool)
  else:
    mask = mask.astype(bool)

  # log -> linear amplitude (matches matlab inspect_snr_do)
  data = np.power(10.0, cdata / 20.0) if options['log'] else cdata

  ny, nx = data.shape
  if nx < 2 or ny < 2:
    raise ValueError('ROI bounding box too small')

  dx = (xright - xleft) / (nx - 1) / options['nover']
  dy = abs(ybot - ytop) / (ny - 1) / options['nover']

  # First-order stats over the masked region
  roi   = data[mask]
  st = dotdict()
  st['mean'] = float(roi.mean())
  st['var']  = float(roi.var(ddof=0))
  st['snr0'] = st['mean'] / np.sqrt(st['var']) if st['var'] > 0 else float('inf')
  st['Neff'] = (st['snr0'] / _RAYLEIGH_SNR) ** 2

  # Per-row data (axis = x). Then per-column (axis = y).
  subiy, subix = np.where(mask)
  rows = np.unique(subiy)
  cols = np.unique(subix)

  rows_data = []
  rows_len  = []
  max_row   = 0
  for r in rows:
    cs = subix[subiy == r]
    cs.sort()
    vals = data[r, cs]
    rows_data.append(vals)
    rows_len.append(len(cs))
    if len(cs) > max_row:
      max_row = len(cs)
  if max_row < 2:
    raise ValueError('No row of length >= 2 in mask')

  cols_data = []
  cols_len  = []
  max_col   = 0
  for c in cols:
    rs = subiy[subix == c]
    rs.sort()
    vals = data[rs, c]
    cols_data.append(vals)
    cols_len.append(len(rs))
    if len(rs) > max_col:
      max_col = len(rs)
  if max_col < 2:
    raise ValueError('No column of length >= 2 in mask')

  H = _accumulate_axis(rows_data, rows_len, options['nover'], max_row)
  V = _accumulate_axis(cols_data, cols_len, options['nover'], max_col)

  lags_x = (np.arange(len(H)) - (len(H)-1)/2.0) * dx
  lags_y = (np.arange(len(V)) - (len(V)-1)/2.0) * dy

  fit = _gauss_loglinear_fit if options['fit'] == 'log-linear' else _gauss_ls_fit

  i0, i1 = _central_lobe(H)
  Ax, _, sx = fit(lags_x[i0:i1+1], H[i0:i1+1])
  st['Sx'] = Ax * sx * np.sqrt(2*np.pi)

  i0, i1 = _central_lobe(V)
  Ay, _, sy = fit(lags_y[i0:i1+1], V[i0:i1+1])
  st['Sy'] = Ay * sy * np.sqrt(2*np.pi)

  st['Cx'] = H
  st['Cy'] = V
  st['lags_x'] = lags_x
  st['lags_y'] = lags_y
  st['SID'] = (st['Neff'] / (st['Sx'] * st['Sy'])
               if (st['Sx'] > 0 and st['Sy'] > 0) else float('nan'))
  return st


# ----- test helpers -----

def speckle_phantom(ny=256, nx=256, sigma_x=3.0, sigma_y=3.0,
                    n_scatterers=None, scatterers_per_cell=20,
                    seed=0, log=False):
  """Random point scatterers convolved with a Gaussian PSF, then envelope-
  detected. Models fully-developed B-mode speckle.

  The scatterer field is complex (Re, Im ~ N(0,1)) so the convolution sum
  is also a complex Gaussian random process; its modulus is Rayleigh
  distributed and its linear-amplitude auto-covariance is a Gaussian whose
  per-axis 1/e width matches the PSF (sigma_x, sigma_y).

  ``scatterers_per_cell`` (default 20) controls density: total scatterers
  is set to ``scatterers_per_cell * ny*nx / (sigma_x*sigma_y)`` so that
  every PSF-sized resolution cell holds, on average, that many scatterers
  -- well above the ~10 needed for fully-developed speckle.

  Returns:
      img  - 2-D float array. If log=False the (linear) envelope; if log=True
             the 20*log10 of envelope normalised to its peak (dB, <= 0).
  """
  if n_scatterers is None:
    cell_area = sigma_x * sigma_y
    n_scatterers = int(round(scatterers_per_cell * ny * nx / cell_area))
  rng    = np.random.default_rng(seed)
  # Continuous (float) positions; bilinear splat onto the grid before convolution
  pos_y  = rng.uniform(0.0, ny, n_scatterers)
  pos_x  = rng.uniform(0.0, nx, n_scatterers)
  amp_re = rng.standard_normal(n_scatterers)
  amp_im = rng.standard_normal(n_scatterers)

  iy = np.floor(pos_y).astype(np.int64)
  ix = np.floor(pos_x).astype(np.int64)
  fy = pos_y - iy
  fx = pos_x - ix
  iyp = (iy + 1) % ny
  ixp = (ix + 1) % nx
  w00 = (1.0 - fy)*(1.0 - fx)
  w01 = (1.0 - fy)*fx
  w10 = fy*(1.0 - fx)
  w11 = fy*fx

  field_re = np.zeros((ny, nx))
  field_im = np.zeros((ny, nx))
  for rr, cc, w in ((iy, ix, w00), (iy, ixp, w01),
                    (iyp, ix, w10), (iyp, ixp, w11)):
    np.add.at(field_re, (rr, cc), amp_re*w)
    np.add.at(field_im, (rr, cc), amp_im*w)

  # Separable Gaussian PSF
  from scipy.ndimage import convolve1d
  def gkernel(sigma):
    k = int(np.ceil(4*sigma))
    t = np.arange(-k, k+1)
    g = np.exp(-0.5*(t/sigma)**2)
    return g / g.sum()
  gx = gkernel(sigma_x)
  gy = gkernel(sigma_y)

  rf_re = convolve1d(convolve1d(field_re, gy, axis=0, mode='wrap'),
                     gx, axis=1, mode='wrap')
  rf_im = convolve1d(convolve1d(field_im, gy, axis=0, mode='wrap'),
                     gx, axis=1, mode='wrap')

  env = np.sqrt(rf_re**2 + rf_im**2)        # envelope detection
  if not log:
    return env
  peak = env.max()
  return 20.0 * np.log10(np.maximum(env, peak*1e-6) / peak)


def _check_speckle_estimates(st, sigma_x, sigma_y, tol_snr=0.05,
                             tol_S=0.05, tol_sid=1e-9):
  """Assertions shared between the linear and log-compressed test paths.

  Verifies the documented criteria:

    snr0 ~ 1.913 (Rayleigh model -- fully developed single-look speckle)
    Neff = (snr0/1.91)**2 ~ 1
    Sx ~ sqrt(2*pi) * sigma_PSF_x  (and same for y)
       -- this is the analytical correlation length for a Gaussian-PSF
          envelope autocovariance with peak normalised to ~1
    SID = Neff / (Sx * Sy)         (definition; checked exactly)
  """
  # 1. Rayleigh SNR
  assert abs(st['snr0'] - _RAYLEIGH_SNR) / _RAYLEIGH_SNR < tol_snr, (
      'snr0 %.4f far from Rayleigh %.4f' % (st['snr0'], _RAYLEIGH_SNR))
  # 2. Neff ~ 1 (follows from 1, but check directly)
  assert abs(st['Neff'] - 1.0) < 2*tol_snr, 'Neff %.4f not near 1' % st['Neff']
  # 3. Correlation length matches sqrt(2*pi) * sigma_PSF within tol_S
  expected_Sx = np.sqrt(2*np.pi) * sigma_x
  expected_Sy = np.sqrt(2*np.pi) * sigma_y
  err_x = abs(st['Sx'] - expected_Sx) / expected_Sx
  err_y = abs(st['Sy'] - expected_Sy) / expected_Sy
  assert err_x < tol_S, ('Sx %.3f vs expected %.3f (sqrt(2 pi)*sigma_x)'
                         % (st['Sx'], expected_Sx))
  assert err_y < tol_S, ('Sy %.3f vs expected %.3f (sqrt(2 pi)*sigma_y)'
                         % (st['Sy'], expected_Sy))
  # 4. SID = Neff / (Sx * Sy) by definition
  ref = st['Neff'] / (st['Sx'] * st['Sy'])
  assert abs(st['SID'] - ref) < tol_sid, (
      'SID %g != Neff/(Sx*Sy) %g' % (st['SID'], ref))


def find_speckle_test_linear():
  """Random scatterers + Gaussian PSF -> envelope (linear amplitude)."""
  ny, nx = 256, 256
  sx, sy = 3.0, 4.0
  img = speckle_phantom(ny, nx, sigma_x=sx, sigma_y=sy, seed=1, log=False)
  pad = 30
  sub = img[pad:-pad, pad:-pad]
  h, w = sub.shape
  mask = np.ones_like(sub, dtype=bool)
  st = find_speckle(sub, (h-1, 0.0), (0.0, w-1), mask, nover=4, log=False)
  _check_speckle_estimates(st, sx, sy)
  return st


def find_speckle_test_log():
  """Same phantom in 20*log10 envelope; tool inverts it via log=True."""
  ny, nx = 256, 256
  sx, sy = 3.0, 4.0
  img = speckle_phantom(ny, nx, sigma_x=sx, sigma_y=sy, seed=1, log=True)
  pad = 30
  sub = img[pad:-pad, pad:-pad]
  h, w = sub.shape
  mask = np.ones_like(sub, dtype=bool)
  st = find_speckle(sub, (h-1, 0.0), (0.0, w-1), mask, nover=4, log=True)
  _check_speckle_estimates(st, sx, sy)
  return st


def find_speckle_test():
  find_speckle_test_linear()
  find_speckle_test_log()


if __name__ == '__main__':
  find_speckle('test')
  print('find_speckle: PASS')
