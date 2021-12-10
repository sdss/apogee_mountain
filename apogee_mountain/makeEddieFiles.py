import pdb
import os
import sys
import numpy as np
from astropy.io import fits, ascii
from astropy.table import Table
from sdss.utilities import yanny

apqBase = '/data/apogee/quickred/'
gain = 1.9

"""  do module load apogeeql before running this script  """


""" Routine for making files needed by Eddie Schlafly for SDSS-V commissioning """
def makeEddieFiles(expid=None, overwrite=False):

    # Make sure exposure ID is an integer
    if type(expid) != int:
        try:
            expid = int(expid)
        except:
            sys.exit('The expid should be an integer. Try again.')

    configBase = os.environ['SDSSCORE_DIR']+'/apo/summary_files/'

    # Construct MJD from exposure ID
    mjd = '{:05d}'.format(int((expid - expid % 10000 ) / 10000) + 55562)

    # Verify existence of apq file corresponding to exposure ID
    apqPath = apqBase + str(mjd) + '/' + 'apq-' + str(expid) + '.fits'
    if os.path.exists(apqPath) == False: sys.exit('Problem: could not find ' + apqPath)

    # Read the apq file and sort it by fiberid
    apq = fits.getdata(apqPath, 2)
    apqhdr = fits.getheader(apqPath)
    apq = apq[np.argsort(apq['fiberid'])]
    fiberid = apq['fiberid']
    nfiber = len(apq['apogee_id'])

    # Get exptype and exptime from the apq header
    exptype = apqhdr['exptype']
    exptime = apqhdr['exptime']
    configid = apqhdr['configid']
    fieldid = apqhdr['fieldid']

    # Output file name
    outfile = os.path.dirname(apqPath) + '/ditherAPOGEE-' + str(expid) + '-'+str(fieldid)+'.fits'
    if os.path.exists(outfile):
        if overwrite is False:
            print('Output file ' + os.path.basename(outfile) + ' already exists.')
            sys.exit('Set "overwrite=True" to remake the file.')

    # Set up output structure
    dt = np.dtype([('expid',            np.int64),
                   ('exptime',          np.float64),
                   ('mjd_obs',          np.int32),
                   ('camera',           'S10'),
                   ('targetid',         'S20'),
                   ('target_ra',        np.float64),
                   ('target_dec',       np.float64),
                   ('fiber',            np.int32),
                   ('objtype',          'S10'),
                   ('flux_g',           np.float64), # will remain zeros
                   ('flux_r',           np.float64), # will remain zeros
                   ('flux_z',           np.float64), # will remain zeros
                   ('hmag',             np.float64),
                   ('spectroflux',      np.float64),
                   ('spectroflux_ivar', np.float64),
                   ('delta_x_arcsec',   np.float64),
                   ('delta_y_arcsec',   np.float64),
                   ('xfocal',           np.float64),
                   ('yfocal',           np.float64)])

    out = np.zeros(nfiber,dtype=dt)
    # Basic exposure info
    out['expid'] =             expid
    out['exptime'] =           exptime
    out['mjd_obs'] =           int(mjd)
    out['camera'] =            'APOGEE'

    # Info from apq file
    out['targetid'] =          apq['apogee_id']
    out['target_ra'] =         apq['ra']
    out['target_dec'] =        apq['dec']
    out['fiber'] =             fiberid
    out['objtype'] =           apq['objtype']
    out['hmag'] =              apq['hmag']
    out['spectroflux'] =       apq['flux'] * gain / exptime
    out['spectroflux_ivar'] =  1 / ((apq['err'] * gain / exptime) ** 2)

    # If science frame, read in the configuration file, find APOGEE fibers, and sort by fiberid
    if (configid != -1) and (configid is not None) and (configid != ''):
        configgrp = '{:0>4d}XX'.format(int(configid) // 100)
        configPath = configBase + configgrp + '/confSummary-' + str(configid) + '.par'
        if os.path.exists(configPath) == False: sys.exit('Problem: could not find ' + configPath)
        conf = yanny.yanny(configPath, np=True)
        fibermap = conf['FIBERMAP']
        #apogee, = np.where(conf['FIBERMAP']['spectrographId'] == 2)
        apogee, = np.where((np.array(fibermap['fiberType']).astype(str) == 'APOGEE') & (fibermap['fiberId']>0))
        if len(apogee) < 1:
            print('Problem: no APOGEE fibers in ' + configPath)
            return
            
        fiberid = np.array(fibermap['fiberId'])[apogee]
        xfocal = np.array(fibermap['xFocal'])[apogee]
        yfocal = np.array(fibermap['yFocal'])[apogee]
        delta_ra = np.array(fibermap['delta_ra'])[apogee]
        delta_dec = np.array(fibermap['delta_dec'])[apogee]

        # Match up fiberIds
        vals, ind1, ind2 = np.intersect1d(out['fiber'],fiberid,return_indices=True)

        # Info from configuration file
        out['xfocal'][ind1] =            xfocal[ind2]
        out['yfocal'][ind1] =            yfocal[ind2]
        out['delta_x_arcsec'][ind1] =    delta_ra[ind2]
        out['delta_y_arcsec'][ind1] =    delta_dec[ind2]

    # Write the fits file to disk
    Table(out).write(outfile, overwrite=True)
    print('Made ' + outfile)

    return out

