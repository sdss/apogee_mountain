import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from apogee_mountain import snrhmag_model
from apogee_mountain.snrhmag_model import logsnr_model, physical_snrhmag_model
from apogee_mountain import apquick

DATADIR = os.path.join(os.path.dirname(__file__), 'data')


def synth(n=250, logS0=1.6, Ht=13.2, noise=0.05, hrange=(7, 14), seed=1):
    rng = np.random.default_rng(seed)
    H = rng.uniform(*hrange, n)
    y = logsnr_model(H, logS0, Ht) + rng.normal(0, noise, n)
    return H, y


def make_cat(hmag, snr, nsky=0):
    n = len(hmag) + nsky
    dtype = [('hmag', float), ('objtype', 'U30'), ('flux', float), ('snr', float)]
    cat = np.zeros(n, dtype=dtype)
    cat['hmag'][:len(hmag)] = hmag
    cat['snr'][:len(hmag)] = snr
    cat['flux'][:len(hmag)] = 10**(-0.4*(np.asarray(hmag)-20))
    cat['objtype'][:len(hmag)] = 'STAR'
    cat['objtype'][len(hmag):] = 'SKY'
    cat['hmag'][len(hmag):] = 99.
    cat['snr'][len(hmag):] = 1.
    cat['flux'][len(hmag):] = 1.
    return cat


def old_linear_snr_fid(cat, hfid):
    """The pre-existing snrhmag() logic, to check it is unchanged."""
    gd = (cat['objtype'] != 'SKY') & (cat['hmag'] >= 10) & (cat['hmag'] <= 11.5) & (cat['snr'] > 0)
    coef = np.polyfit(cat['hmag'][gd], np.log10(cat['snr'][gd]), 1)
    return 10**np.polyval(coef, hfid), coef


def test_model_limiting_slopes():
    # bright slope -0.2, faint slope -0.4 dex/mag
    b = logsnr_model(5.0, 1.5, 13.5) - logsnr_model(4.0, 1.5, 13.5)
    f = logsnr_model(21.0, 1.5, 13.5) - logsnr_model(20.0, 1.5, 13.5)
    assert b == pytest.approx(-0.2, abs=0.005)
    assert f == pytest.approx(-0.4, abs=0.005)


def test_recovers_synthetic_parameters():
    H, y = synth()
    coef, params, status = physical_snrhmag_model(H, 10**y, return_status=True)
    assert status == 'OK'
    assert params[0] == pytest.approx(1.6, abs=0.03)
    assert params[1] == pytest.approx(13.2, abs=0.3)
    # faint-end S/N much better than the old linear 10-11.5 fit extrapolated
    gd = (H >= 10) & (H <= 11.5)
    lin = np.polyfit(H[gd], y[gd], 1)
    true13 = 10**logsnr_model(13.0, 1.6, 13.2)
    assert abs(10**logsnr_model(13.0, *params)/true13-1) < 0.05
    assert abs(10**np.polyval(lin, 13.0)/true13-1) > 0.05


def test_quadratic_approximates_model():
    H, y = synth()
    coef, params = physical_snrhmag_model(H, 10**y)
    hgrid = np.linspace(10, 15.5, 100)
    assert np.max(np.abs(np.polyval(coef, hgrid)-logsnr_model(hgrid, *params))) < 0.05


def test_robust_to_outliers():
    H, y = synth(seed=2)
    rng = np.random.default_rng(3)
    nbad = 25
    y[:nbad] -= rng.uniform(0.3, 1.0, nbad)  # 10% bad fibers, all low
    coef, params, status = physical_snrhmag_model(H, 10**y, return_status=True)
    assert status == 'OK'
    true11 = 10**logsnr_model(11.0, 1.6, 13.2)
    assert abs(10**logsnr_model(11.0, *params)/true11-1) < 0.07


def test_bright_only_stays_near_prior():
    # all stars bright: Ht poorly constrained, prior keeps it sensible
    H, y = synth(hrange=(7, 10.5))
    coef, params, status = physical_snrhmag_model(H, 10**y, return_status=True)
    assert status in ('OK', 'FIXED_HT')
    assert snrhmag_model.HT_BOUNDS[0] < params[1] < snrhmag_model.HT_BOUNDS[1]
    assert 10**logsnr_model(9.0, *params) == pytest.approx(10**logsnr_model(9.0, 1.6, 13.2), rel=0.05)


@pytest.mark.parametrize('hmag,snr,expected', [
    ([], [], 'DEFAULT'),
    ([np.nan]*10, np.ones(10), 'DEFAULT'),
    ([11, 12], [10, 5, 3], 'DEFAULT'),           # size mismatch
    ([11.0, 11.2], [50, 45], 'FIXED_HT'),        # too few stars
    (np.full(10, 11.0), np.full(10, 40.), 'FIXED_HT'),  # no magnitude range
])
def test_fallbacks(hmag, snr, expected):
    coef, params, status = physical_snrhmag_model(hmag, snr, return_status=True)
    assert status == expected
    assert coef.shape == (3,) and params.shape == (2,)
    assert np.all(np.isfinite(coef)) and np.all(np.isfinite(params))


def test_two_return_values_by_default():
    out = physical_snrhmag_model([11, 12], [50, 30])
    assert len(out) == 2


def test_snrhmag_backward_compatible_synthetic():
    H, y = synth()
    cat = make_cat(H, 10**y, nsky=35)
    coefstr = apquick.snrhmag(cat, 30, 47, hfid=11.0)
    # existing fields keep their shapes and values
    assert coefstr['logsnr_hmag_coef'].shape == (1, 2)
    assert coefstr['logsnr_hmag_coef_all'].shape == (1, 2)
    snr_fid_old, coef_old = old_linear_snr_fid(cat, 11.0)
    assert coefstr['snr_fid'][0] == pytest.approx(snr_fid_old)
    assert np.allclose(coefstr['logsnr_hmag_coef'][0], coef_old)
    # new fields
    assert coefstr['logsnr_hmag_coef_phys'].shape == (1, 3)
    assert coefstr['snrhmag_status'][0] == 'OK'
    assert coefstr['snr_fid_phys'][0] == pytest.approx(10**logsnr_model(11.0, 1.6, 13.2), rel=0.05)
    assert coefstr['snr_predict_phys'][0] == pytest.approx(coefstr['snr_fid_phys'][0]*np.sqrt(47/30))
    # H range of the config's (non-sky) targets
    assert coefstr['hmag_min'][0] == pytest.approx(H.min())
    assert coefstr['hmag_max'][0] == pytest.approx(H.max())


def test_snrhmag_no_stars():
    cat = make_cat([], [], nsky=35)
    coefstr = apquick.snrhmag(cat, 30, 47, hfid=11.0)
    assert coefstr['snrhmag_status'][0] == 'DEFAULT'
    assert np.isnan(coefstr['snr_fid_phys'][0])
    assert np.isnan(coefstr['hmag_min'][0]) and np.isnan(coefstr['hmag_max'][0])


def test_snrhmag_real_apq_and_fits_roundtrip(tmp_path):
    cat = Table.read(os.path.join(DATADIR, 'apq-38100011-046_cat.fits'))
    cat = np.array(cat)
    hfid = 12.2   # what this 2021 plate-era file used
    coefstr = apquick.snrhmag(cat, 46, 46, hfid=hfid)
    assert coefstr['snrhmag_status'][0] == 'OK'
    # linear snr_fid is unchanged by this work
    assert coefstr['snr_fid'][0] == pytest.approx(old_linear_snr_fid(cat, hfid)[0])
    # the (older-code) linear value stored in the original apq file was 17.69
    assert coefstr['snr_fid_phys'][0] == pytest.approx(17.69, rel=0.05)
    assert 12.5 < coefstr['snrhmag_params'][0][1] < 14.5
    # the apq HDU1 still writes and reads back
    outfile = str(tmp_path/'coefstr.fits')
    fits.table_to_hdu(Table(coefstr)).writeto(outfile)
    back = fits.getdata(outfile, 1)
    assert back['logsnr_hmag_coef'].shape == (1, 2)
    assert back['logsnr_hmag_coef_phys'].shape == (1, 3)
    assert back['snrhmag_status'][0] == 'OK'
    assert 4 < back['hmag_min'][0] < back['hmag_max'][0] < 20


def test_skysub_removes_continuum_keeps_lines():
    nfib, ncol = 300, 2048
    x = np.arange(ncol)
    skycont = 50 + 0.01*x                       # smooth sky continuum
    lines = np.zeros(ncol)
    lines[::150] = 400.                          # narrow sky lines
    star = np.zeros((nfib, 1)) + 100.
    flux = star + skycont + lines
    err = np.ones((nfib, ncol))
    fibermap = np.zeros(nfib, dtype=[('fiberId', int), ('spectrographId', int), ('category', 'U20')])
    fibermap['fiberId'] = np.arange(1, nfib+1)
    fibermap['spectrographId'] = 2
    fibermap['category'] = 'science'
    skyfib = np.arange(10, nfib, 10)
    fibermap['category'][skyfib] = 'sky_apogee'
    flux[300-fibermap['fiberId'][skyfib], :] -= 100.   # sky fibers have no star
    spec = apquick.SpecFrame(flux, err, None, '00000000')
    orig = spec.flux.copy()
    sub = apquick.skysub(spec, {'FIBERMAP': fibermap})
    # input not modified
    assert np.array_equal(spec.flux, orig)
    # continuum removed: star fibers back to ~100 between lines, sky fibers ~0
    between = (x % 150) > 5
    sci = 300-fibermap['fiberId'][fibermap['category'] == 'science']
    assert np.median(sub.flux[sci][:, between]) == pytest.approx(100., abs=1.)
    assert np.median(sub.flux[300-fibermap['fiberId'][skyfib]][:, between]) == pytest.approx(0., abs=1.)
    # lines kept
    assert np.median(sub.flux[sci][:, ::150]) == pytest.approx(500., abs=5.)
