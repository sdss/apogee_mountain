"""SNRHMAG_MODEL.PY - Physically motivated fit of S/N versus H magnitude.

The old quicklook fit is a straight line in log10(S/N) vs. H.  That breaks
down for faint stars, where read noise and sky background make S/N fall
faster than the bright-star relation predicts.  This module fits

    S/N = F / sqrt(F + B),   F = F0 * 10**(-0.4*(H-H0))

which has a slope of -0.2 dex/mag for bright stars (photon noise) and
-0.4 dex/mag for faint ones (background/read-noise limited).
"""

import numpy as np

H0 = 12.0                 # reference magnitude of the parameterization
HT_PRIOR = 13.5           # prior on Ht, the mag where star and background variances are equal
HT_SIGMA = 0.5
LOGS0_DEFAULT = 1.5
LOGS0_BOUNDS = (0.0, 5.0)
HT_BOUNDS = (10.0, 17.0)
MIN_STARS = 5
SCATTER = 0.1             # assumed per-star scatter in log10(S/N), dex
F_SCALE = 1.0             # soft_l1 transition, in units of SCATTER
HRANGE = (10.0, 15.5)     # range over which the quadratic approximation is valid

# Precomputed quadratic for the default model (LOGS0_DEFAULT, HT_PRIOR) over HRANGE
DEFAULT_COEF = np.array([-0.01779260, 0.18003999, 1.85675392], dtype=np.float64)


def logsnr_model(hmag, logS0, Ht):
    """Evaluate log10(S/N) of the physical model.

    Parameters
    ----------
    hmag : float or array-like
        H magnitudes.
    logS0 : float
        log10(S/N) normalization; log10(sqrt(F0)) at H=H0.
    Ht : float
        Magnitude where stellar and background noise variances are equal.

    Returns
    -------
    logsnr : float or ndarray
        log10(S/N) at hmag.
    """
    hmag = np.asarray(hmag, dtype=np.float64)
    ln10 = np.log(10.0)
    logx = -0.4*(hmag-H0)
    logbeta = -0.4*(Ht-H0)
    # log10(10**logx + 10**logbeta), computed stably
    logsum = np.logaddexp(logx*ln10, logbeta*ln10) / ln10
    return logS0 + logx - 0.5*logsum


def physical_snrhmag_model(hmag, snr, return_status=False):
    """
    Fit a physically motivated S/N versus H-magnitude relation.

    Physical model:
        S/N = F / sqrt(F+B),  F = F0 * 10**(-0.4*(H-H0))

    With x = 10**(-0.4*(H-H0)), beta = 10**(-0.4*(Ht-H0)), S0 = sqrt(F0):
        log10(S/N) = logS0 - 0.4*(H-H0) - 0.5*log10(x+beta)

    H0 = 12 is the reference magnitude.  Ht is the magnitude where
    stellar and background noise variances are equal.  Limiting slopes
    are -0.2 dex/mag (bright) and -0.4 dex/mag (faint).

    The fit uses a robust (soft_l1) loss so that a minority of bad
    fibers (mis-assigned targets, low-throughput fibers) do not bias it,
    plus a Gaussian prior on Ht so it stays well defined when the stars
    do not reach the faint regime.

    The physical model is then approximated with
        log10(S/N) = a*H**2 + b*H + c
    valid over H=10 to 15.5 only.  Use logsnr_model(H, *params) to
    evaluate the model exactly.

    Failure handling:
        1. Full two-parameter physical fit          -> status "OK"
        2. Fixed-Ht fit with median normalization   -> status "FIXED_HT"
        3. Default calibrated model                 -> status "DEFAULT"

    Parameters
    ----------
    hmag : array-like
        H magnitudes.
    snr : array-like
        Spectral signal-to-noise ratios.
    return_status : bool
        Return an additional diagnostic status string.

    Returns
    -------
    coef : ndarray, shape (3,)
        Polynomial coefficients [a,b,c] for np.polyval().
    params : ndarray, shape (2,)
        Physical parameters [logS0,Ht].
    status : str, optional
        "OK", "FIXED_HT", or "DEFAULT".

    Example
    -------

    .. code-block:: python

        coef, params, status = physical_snrhmag_model(cat['hmag'], cat['snr'], return_status=True)
        snr11 = 10**logsnr_model(11.0, *params)

    """

    params = np.array([LOGS0_DEFAULT, HT_PRIOR], dtype=np.float64)
    coef = DEFAULT_COEF.copy()
    status = "DEFAULT"

    def output():
        if return_status:
            return coef, params, status
        return coef, params

    try:
        H = np.asarray(hmag, dtype=np.float64).ravel()
        sn = np.asarray(snr, dtype=np.float64).ravel()
        if H.size != sn.size:
            return output()

        good = np.isfinite(H) & np.isfinite(sn) & (sn > 0)
        H = H[good]
        sn = sn[good]
        if H.size == 0:
            return output()

        y = np.log10(sn)

        # Fallback: with Ht fixed the model is linear in logS0
        offset = logsnr_model(H, 0.0, HT_PRIOR)
        logS0_fixed = np.clip(np.median(y-offset), *LOGS0_BOUNDS)
        candidate = np.array([logS0_fixed, HT_PRIOR], dtype=np.float64)
        candidate_status = "FIXED_HT"

        # Full fit only with enough stars spanning a useful magnitude range
        if H.size >= MIN_STARS and np.ptp(H) >= 1.0:
            try:
                from scipy.optimize import least_squares

                def residuals(p):
                    r_data = (logsnr_model(H, *p)-y) / SCATTER
                    r_prior = (p[1]-HT_PRIOR) / HT_SIGMA
                    return np.r_[r_data, r_prior]

                result = least_squares(
                    residuals,
                    x0=candidate,
                    bounds=([LOGS0_BOUNDS[0], HT_BOUNDS[0]],
                            [LOGS0_BOUNDS[1], HT_BOUNDS[1]]),
                    loss="soft_l1", f_scale=F_SCALE,
                    max_nfev=100, ftol=1e-8, xtol=1e-8, gtol=1e-8
                )

                if (result.success and
                        np.all(np.isfinite(result.x)) and
                        np.all(np.isfinite(result.fun)) and
                        np.all(result.active_mask == 0)):
                    candidate = result.x.copy()
                    candidate_status = "OK"

            except Exception:
                # Numerical or optimizer failure: keep fixed-Ht solution
                pass

        # Approximate the physical model with a quadratic
        hgrid = np.linspace(HRANGE[0], HRANGE[1], 500)
        ygrid = logsnr_model(hgrid, *candidate)
        poly = np.polynomial.Polynomial.fit(hgrid, ygrid, 2, domain=list(HRANGE))
        newcoef = poly.convert().coef[::-1]

        if not np.all(np.isfinite(newcoef)):
            return output()
        maxerr = np.max(np.abs(np.polyval(newcoef, hgrid)-ygrid))
        if not np.isfinite(maxerr) or maxerr > 0.05:
            return output()
        # Quadratic must decrease monotonically over the valid range
        slopes = 2*newcoef[0]*np.array(HRANGE) + newcoef[1]
        if not np.all(slopes < 0):
            return output()

        coef = newcoef
        params = candidate
        status = candidate_status

    except Exception:
        # Unexpected input or numerical failure: return safe defaults
        pass

    return output()
