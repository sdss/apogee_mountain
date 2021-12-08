import pdb
import os
import sys
import numpy as np
from astropy.io import fits, ascii
from astropy.table import Table
try:
    from pydl.pydlutils import yanny
    from sdss.utilities import yanny
except:
    from apogee_drp.utils import yanny

apqBase = '/data/apogee/quickred/'
configBase = '???/' # /home/sdss5/software/sdsscore/main/apo/summary_files/0000XX/
outputBase = 'eddiefiles/'
gain = 1.9

"""  do module load apogeeql before running this script  """


""" Routine for making files needed by Eddie Schlafly for SDSS-V commissioning """
def makeEddieFiles(expid=None, nfiber=300, overwrite=False, apqPath=None, configPath=None):

    # Make sure exposure ID is an integer
    if type(expid) != int:
        try:
            expid = int(expid)
        except:
            sys.exit('The expid should be an integer. Try again.')

    # Output file name
    if os.path.exists(outputBase) is False: os.makedirs(outputBase)
    outfile = outputBase + 'EddieFileAPOGEE-' + str(expid) + '.fits'
    if os.path.exists(outfile):
        if overwrite is False:
            print('Output file ' + os.path.basename(outfile) + ' already exists.')
            sys.exit('Set "overwrite=True" to remake the file.')

    # Construct MJD from exposure ID
    mjd = '{:05d}'.format(int((expid - expid % 10000 ) / 10000) + 55562)

    # Verify existence of apq file corresponding to exposure ID
    if apqPath is None: apqPath = apqBase + str(mjd) + '/' + 'apq-' + str(expid) + '.fits'
    if os.path.exists(apqPath) == False: sys.exit('Problem: could not find ' + apqPath)

    # Read the apq file and sort it by fiberid
    apq = fits.getdata(apqPath, 2)
    apqhdr = fits.getheader(apqPath)
    apq = apq[np.argsort(apq.fiberid)]

    # Make sure this is an object exposure
    exptype = apqhdr['exptype'][0]
    exptime = apqhdr['exptype'][0]
    #if exptype != 'object': sys.exit('This is not a science exposure, it is a ' + exptype + '. Stopping.')

    # Read in the configuration file, find APOGEE fibers, and sort by fiberid
    """ This part probably won't work yet
    if configPath is None:
        configID = apqhdr['configuration_id']
        configPath = configBase + 'confSummary-' + str(configID) + '.par'
    """
    if os.path.exists(configPath) == False: sys.exit('Problem: could not find ' + configPath)
    conf = yanny.yanny(configPath, np=True)
    fibermap = conf['FIBERMAP']
    #apogee, = np.where(conf['FIBERMAP']['spectrographId'] == 2)
    apogee, = np.where(np.array(fibermap['fiberType']) == 'APOGEE')
    if len(apogee) < 1:
        sys.exit('Problem: no APOGEE fibers in ' + configPath)

    fiberId = np.array(fibermap['fiberId'])[apogee]
    gd, = np.where(fiberId > 0)
    fiberOrd = np.argsort(fiberId[gd])
    fiberId = fiberId[gd][fiberOrd]
    xfocal = np.array(fibermap['xFocal'])[apogee][gd][fiberOrd]
    yfocal = np.array(fibermap['yFocal'])[apogee][gd][fiberOrd]
    delta_ra = np.array(fibermap['delta_ra'])[apogee][gd][fiberOrd]
    delta_dec = np.array(fibermap['delta_dec'])[apogee][gd][fiberOrd]

    nfiber = len(fiberId)

    """ the following is a temporary workaround... make sure to remove it!!! """
    apq = apq[:nfiber]
    """ """

    #pdb.set_trace()

    # Set up output structure
    dt = np.dtype([('expid',            np.int64),
                   ('exptime',          np.float64),
                   ('mjd_obs',          np.int32),
                   ('camera',           'S10'),
                   ('targetid',         'S20', nfiber),
                   ('target_ra',        np.float64, nfiber),
                   ('target_dec',       np.float64, nfiber),
                   ('fiber',            np.int32, nfiber),
                   ('objtype',          'S10', nfiber),
                   ('flux_g',           np.float64, nfiber), # will remain zeros
                   ('flux_r',           np.float64, nfiber), # will remain zeros
                   ('flux_z',           np.float64, nfiber), # will remain zeros
                   ('hmag',             np.float64, nfiber),
                   ('spectroflux',      np.float64, nfiber),
                   ('spectroflux_ivar', np.float64, nfiber),
                   ('delta_x_arcsec',   np.float64, nfiber),
                   ('delta_y_arcsec',   np.float64, nfiber),
                   ('xfocal',           np.float64, nfiber),
                   ('yfocal',           np.float64, nfiber)])

    out = np.zeros(1,dtype=dt)

    """
    NOTE!!!
    The order of apq and confSummary entries will not be the same.
    Need to match by fiberID, which is currently missing from confSummary.
    Use np.intersect1d to do the matching.

    Por exemplo:
    x = np.array([1, 1, 2, 3, 4])
    y = np.array([2, 1, 4, 6])
    xy, x_ind, y_ind = np.intersect1d(x, y, return_indices=True)
    x_ind, y_ind
        (array([0, 2, 4]), array([1, 0, 2]))
    xy, x[x_ind], y[y_ind]
        (array([1, 2, 4]), array([1, 2, 4]), array([1, 2, 4]))

    """

    # Basic exposure info
    out['expid'] =             expid

    """ the following is a temporary workaround... make sure to remove it!!! """
    try:
        out['exptime'] =       exptime
    except:
        exptime = 10
        out['exptime'] =       exptime
    """ """
    out['mjd_obs'] =           int(mjd)
    out['camera'] =            'APOGEE'

    # Info from apq file
    out['targetid'] =          apq['apogee_id']
    out['target_ra'] =         apq['ra']
    out['target_dec'] =        apq['dec']
    out['fiber'] =             fiberId
    out['objtype'] =           apq['objtype']
    out['hmag'] =              apq['hmag']
    out['spectroflux'] =       apq['flux'] * gain / exptime
    out['spectroflux_ivar'] =  1 / ((apq['err'] * gain / exptime) ** 2)

    # Info from configuration file
    out['xfocal'] =            xfocal
    out['yfocal'] =            yfocal
    out['delta_x_arcsec'] =    delta_ra
    out['delta_y_arcsec'] =    delta_dec

    # Write the fits file to disk
    Table(out).write(outfile, overwrite=True)
    print('Made ' + outfile)

    return out

