import copy
import numpy as np
import os
import shutil
from glob import glob
import pdb
import subprocess
import yaml
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper

from dlnpyutils import utils as dln
#from apogee_drp.utils import spectra,yanny,apload,platedata,utils
#from sdss_access.path import path
from astropy.io import fits
from collections import OrderedDict
from scipy.signal import medfilt2d
#from ..utils import info
from . import config,apquick  # get loaded config values 

# This checks APOGEE exposures to make sure that they are okay

observatory = os.getenv("OBSERVATORY")
if observatory == "APO":
    prefix = 'ap'
else:
    prefix = 'as'

# bitmask
# 0 - 3D does not exist
# 1 - less than 3 reads
# 2 - wrong gangstate
# 3 - wrong shutterstate
# 4 - Wrong flux

def getmjd(frame) :
    """ Get chracter MJD from frame number """
    num = (int(frame) - int(frame)%10000 ) / 10000
    return int(num)+55562

def bitmask(mask):
    """ Return values set in mask, both integers and string values"""

    # bitmask values
    # 0 - 3D does not exist
    # 1 - less than 3 reads
    # 2 - wrong gangstate
    # 3 - wrong shutterstate
    # 4 - Wrong flux
    bitnames = ['apR files do not exist','Too few reads','Wrong gangstate','Wrong shutter state','Wrong flux']
    bits = []
    bset = []
    for i in range(5):
        if mask & 2**i > 0:
            bits.append(i)
            bset.append(bitnames[i])
    return bits,bset


def getinfo(num):
    """
    Get the info needed to check various things.

    Parameters
    ----------
    num : int
       APOGEE 8-digit exposure number.

    Returns
    -------
    expinfo : table
       Dictionary with information about an exposure.

    Usage
    -----
    
    expinfo = getinfo(40300010)

    """

    # Load info from the apRaw files

    # Get apRaw directory
    if config['apogee_mountain'].get('raw_dir') is not None:
        rawdir = config['apogee_mountain'].get('raw_dir')
    else:
        rawdir = '/data/apogee/raw/'
    mjd = getmjd(num)
    rawdir += str(mjd)+'/'   # add MJD5 subdirectory
    files = glob(rawdir+"/"+prefix+"Raw-"+str(num)+"-???.fits")
    nfiles = len(files)
    files.sort()

    dtype = np.dtype([('num',int),('nread',int),('nraw',int),('file',str,200),
                      ('exptype',np.str,20),('arctype',np.str,20),
                      ('plateid',np.str,20),('configid',np.str,50),('designid',np.str,50),
                      ('fieldid',np.str,50),('exptime',float),('dateobs',np.str,50),
                      ('gangstate',np.str,20),('shutter',np.str,20),('calshutter',np.str,20),
                      ('mjd',int),('observatory',(np.str,10)),('dithpix',float)])
    expinfo = np.zeros(1,dtype=dtype)
    expinfo['num'][0] = num
    if nfiles==0:
        return expinfo
    head = fits.getheader(files[0])
    base,ext = os.path.splitext(os.path.basename(files[0]))
    expinfo['nread'][0] = head.get('nframes')
    expinfo['nraw'][0] = len(files)
    expinfo['file'][0] = files[0]
    expinfo['exptype'][0] = head.get('exptype')
    expinfo['plateid'][0] = head.get('plateid')
    expinfo['configid'][0] = head.get('configid')
    expinfo['designid'][0] = head.get('designid')
    expinfo['fieldid'][0] = head.get('fieldid')
    expinfo['exptime'][0] = head.get('exptime')
    expinfo['dateobs'][0] = head.get('date-obs')
    mjd = int(getmjd(num))
    expinfo['mjd'] = mjd
    expinfo['observatory'] = observatory
    # Arc types
    if expinfo['exptype'][0]=='ARCLAMP':
        if head.get('lampune')==1:
            expinfo['arctype'][0] = 'UNE'
        elif head.get('lampthar')==1:
            expinfo['arctype'][0] = 'THAR'
        else:
            expinfo['arctype'][0] = 'None'
    # FPI
    if expinfo['exptype'][0]=='ARCLAMP' and expinfo['arctype'][0]=='None' and head.get('OBSCMNT')=='FPI':
        expinfo['exptype'][0] = 'FPI'
        
    # Sky flat
    if expinfo['exptype'][0]=='OBJECT' and expinfo['nread'][0]>10 and expinfo['nread'][0]<13 and head.get('OBSCMNT').lower().replace(' ','')[0:3]=='sky':
        expinfo['exptype'][0] = 'SKYFLAT'

    # Dither position
    expinfo['dithpix'][0] = head.get('dithpix')
    # Gang state
    #  gangstat wasn't working properly until MJD=59592
    if mjd>=59592:
        expinfo['gangstate'][0] = head.get('gangstat')
    # APOGEE Shutter state
    #  shutter wasn't working perly until MJD=59592
    if mjd>=59592:
        expinfo['shutter'][0] = head.get('shutter')
    # CalBox shutter status
    lampshtr = head.get('lampshtr')
    if lampshtr is not None:
        if lampshtr:
            expinfo['calshutter'][0] = 'Open'
        else:
            expinfo['calshutter'][0] = 'Closed'

    return expinfo

def getim(framenum):
    """
    Load the green detector image and perform basic Fowler sampling.

    Parameters
    ----------
    framenum : int
       8-digit frame number.

    Returns
    -------
    im : numpy array
       2048x2048 image of the green detector.

    Example
    -------

    im = getim(44350121)

    """

    # Get apRaw directory
    if config['apogee_mountain'].get('raw_dir') is not None:
        rawdir = config['apogee_mountain'].get('raw_dir')
    else:
        rawdir = '/data/apogee/raw/'
    mjd = getmjd(framenum)
    rawdir += str(mjd)+'/'   # add MJD5 subdirectory
    # Load the reads
    nfowler = 2
    bframes,eframes,nreads = apquick.loadframes(rawdir,framenum,nfowler=nfowler)
    if bframes is None:
        print('Cannot run quicklook')
        return None
    head = eframes[-1].head.copy()   # header of last read
    nframes = np.int(head['NFRAMES'])
    exptype = head.get('EXPTYPE')
    if exptype is None: exptype=''
    # Do Fowler/CDS collapse
    im = apquick.fowler(bframes,eframes)
    return im

def check_dark(im,expinfo):
    """
    Perform quality checks on a DARK exposure.

    Parameters
    ----------
    num : int
       APOGEE 8-digit exposure number.
    expinfo : table
       Information about the exposure. 

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_dark(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    #   gang state doesn't matter for dark
    # 3 - Wrong shutter state
    if expinfo['shutter'] is not None:
        # shutter must be closed for dark
        if expinfo['shutter'][0]=='Open':
            mask |= 2**3
    # 4 - Wrong flux
    med = np.median(im[:,900:1100])
    avgpeakflux = med
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check the flux
    if avgpeakflux_perread>100:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_object(im,expinfo):
    """
    Perform quality checks on a OBJECT exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_object(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    # gang state not working for LCO FPS commissioning
    if expinfo['gangstate'][0] != '' and observatory != 'LCO':
        if expinfo['gangstate'][0]=='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'] != '':
        # shutter must be open for object exposures
        if expinfo['shutter'][0]=='Closed':
            mask |= 2**3
    # 4 - Wrong flux
    # There's a bright sky line around X=1117
    sub = im[:,1117-100:1117+100]
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check skyline flux
    if avgpeakflux_perread<100:  # DLN 08/22/2022, changed from 200->100
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_domeflat(im,expinfo):
    """
    Perform quality checks on a DOMEFLAT exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_domeflat(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    # gang state not working for LCO FPS commissioning
    if expinfo['gangstate'][0] != '' and observatory != 'LCO':    
        if expinfo['gangstate'][0]=='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'][0] != '' and observatory != 'LCO':
        # shutter must be open for domeflat exposures for apo25m
        if expinfo['shutter'][0]=='Closed':
            mask |= 2**3
    # 4 - Wrong flux
    medim = np.nanmedian(im[:,900:1100],axis=1)
    remedim = dln.rebin(medim,2048//8,tot=True) # rebin in spatial axis
    avgpeakflux = np.nanmean(remedim)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check the flux
    if avgpeakflux_perread<500:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_quartzflat(im,expinfo):
    """
    Perform quality checks on a QUARTZFLAT exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_quartzflat(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    if expinfo['gangstate'][0] != '':
        if expinfo['gangstate'][0]!='Podium':
            mask |= 2**2
    # 3 - Wrong APOGEE shutter state
    if expinfo['shutter'][0] != '' and observatory != 'LCO':
        # shutter must be open for quartzflat exposures for apo25m
        if expinfo['shutter'][0]=='Closed':
            mask |= 2**3
    # cal shutter state
    if expinfo['calshutter'] != '':
        # shutter must be open for quartzflat exposures
        if expinfo['calshutter'][0]==False:
            mask |= 2**3            
    # 4 - Wrong flux
    medim = np.nanmedian(im[:,900:1100],axis=1)
    remedim = dln.rebin(medim,2048//8,tot=True) # rebin in spatial axis
    avgpeakflux = np.nanmean(remedim)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check the flux
    if avgpeakflux_perread<500:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_arclamp(im,expinfo):
    """
    Perform quality checks on a ARCLAMP exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_arclamp(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    if expinfo['gangstate'][0] != '':
        if expinfo['gangstate'][0]!='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'][0] != '' and observatory != 'LCO':
        # shutter must be open for arclamp exposures
        if expinfo['shutter'][0]=='Closed':
            mask |= 2**3
    # cal shutter state
    if expinfo['calshutter'][0] != '':
        # shutter must be open for arclamp exposures
        if expinfo['calshutter'][0]==False:
            mask |= 2**3            
    # 4 - Wrong flux
    # UNE
    #  bright line at X=1452
    arctype = expinfo['arctype'][0]
    if arctype=='UNE':
        sub = im[:,1452-100:1452+100]
        thresh = 40
    # THARNE
    #  bright line at X=1566
    elif arctype=='THAR':
        sub = im[:,1566-100:1566+100]
        thresh = 1000
    else:
        sub = im[:,900:1100]
        thresh = 10
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check the line flux
    if avgpeakflux_perread<thresh:
        mask |= 2**4
        
    return avgpeakflux_perread,mask


def check_fpi(im,expinfo):
    """
    Perform quality checks on a FPI exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_fpi(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread'][0]<3 or expinfo['nread'][0] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    if expinfo['gangstate'][0] != '':
        if expinfo['gangstate'][0]!='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'][0] != '' and observatory != 'LCO':
        # shutter must be open for FPI exposures for apo25m
        if expinfo['shutter'][0]=='Closed':
            mask |= 2**3
    # cal shutter state
    if expinfo['calshutter'][0] != '':
        # shutter must be open for fpi exposures
        if expinfo['calshutter'][0]==False:
            mask |= 2**3            
    # 4 - Wrong flux
    sub = im[:,900:1100]
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check the flux
    if avgpeakflux_perread<70:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_internalflat(im,expinfo):
    """
    Perform quality checks on a INTERNALFLAT exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_internalflat(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread']<3 or expinfo['nread'] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    if expinfo['gangstate'] != '':
        if expinfo['gangstate']!='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'] != '' and observatory != 'LCO':
        # shutter must be open good internalflat exposures
        if expinfo['shutter']=='Closed':
            mask |= 2**3
    # 4 - Wrong flux
    med = np.nanmedian(im)
    avgpeakflux_perread = med/expinfo['nread'][0]
    # Check the flux
    if avgpeakflux_perread<300:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check_skyflat(im,expinfo):
    """
    Perform quality checks on a SKYFLAT exposure.

    Parameters
    ----------
    im : numpy array
       Green detector image.
    expinfo : table
       Information about the exposure.

    Returns
    -------
    avgpeakflux_perread : float
       Average peak flux across diagnostic columns and rows (per read).
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    avgflux,mask = check_skyflat(im,expinfo)

    """

    mask = 0

    # Go over the cases
    #------------------

    # 1 - Less than 3 reads
    if expinfo['nread']<3 or expinfo['nread'] is None:
        mask |= 2**1
        return mask
    # 2 - Wrong gang state
    if expinfo['gangstate'] != '':
        if expinfo['gangstate']=='Podium':
            mask |= 2**2
    # 3 - Wrong shutter state
    if expinfo['shutter'] != '':
        # shutter must be open for skyflat exposures
        if expinfo['shutter']=='Closed':
            mask |= 2**3
    # 5 - Wrong flux
    # There's a bright sky line around X=1117
    sub = im[:,1117-100:1117+100]
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check skyline flux
    if avgpeakflux_perread<200:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check(nums,verbose=True,logger=None):
    """
    Perform quality checks on a list of exposures.

    Parameters
    ----------
    nums : list
       List of APOGEE 8-digit exposure numbers.
    verbose : bool, optional
       Verbose output to the screen.  Default is True.
    logger : logger, optional
       Logging object.

    Returns
    -------
    mask : int
       Bitmask of "bad" QA values (see bitmask()) for what
        the values mean.  A "good" exposure will have mask=0.

    Usage
    -----
    
    mask = check([40300010,40300011,40300012])

    """


    """ Check a list of exposures."""

    # Convert to list
    if hasattr(nums,'__iter__')==False or type(nums)==str:
        nums = [nums]
    if hasattr(nums,'__iter__')==True and type(nums) != str:
        nums = list(nums)
    nexp = len(nums)

    if logger is None:
        logger = dln.basiclogger()

    dt = np.dtype([('num',int),('exptype',(np.str,50)),('avgflux',float),('mask',int),('okay',bool)])
    out = np.zeros(nexp,dtype=dt)
    out['avgflux'] = np.nan
    out['mask'] = -1
    out['okay'] = False
    if verbose:
        logger.info('NUM           EXPTYPE      MASK   OKAY')
    for i in range(nexp):
        num = nums[i]
        expinfo = getinfo(num)
        if expinfo['nraw'][0]==0:
            logger.info('exposure '+str(num)+' not found')
            continue
        im = getim(num)
        out['num'][i] = num
        out['exptype'][i] = expinfo['exptype'][0]
        avgflux,mask = None,None
        # Exposure types
        exptype = expinfo['exptype'][0].lower()
        if exptype=='dark':
            avgflux,mask = check_dark(im,expinfo)
        elif exptype=='object':
            avgflux,mask = check_object(im,expinfo)
        elif exptype=='domeflat':
            avgflux,mask = check_domeflat(im,expinfo)
        elif exptype=='quartzflat':
            avgflux,mask = check_quartzflat(im,expinfo)
        elif exptype=='arclamp':
            avgflux,mask = check_arclamp(im,expinfo)
        elif exptype=='fpi':
            avgflux,mask = check_fpi(im,expinfo)
        elif exptype=='internalflat':
            avgflux,mask = check_internalflat(im,expinfo)
        elif exptype=='skyflat':
            avgflux,mask = check_skyflat(im,expinfo)
        else:
            avgflux = None
            mask = None
            logger.info('exptype: '+str(expinfo['exptype'])+' not known')
        if mask is not None:
            out['mask'][i] = mask
            out['avgflux'][i] = avgflux
            if mask == 0:
                out['okay'][i] = True
        else:
            out['mask'][i] = 1
            out['okay'][i] = False
        if verbose:
            if mask is not None:
                bits,bset = bitmask(mask)
                sbset = ', '.join(bset)
                lensbset = len(sbset)
            else:
                sbset = ''
                lensbset = 0
            fmt = '%8d  %13s  %7.2e  %5d  %6s  %-'+str(lensbset+2)+'s'
            logger.info(fmt % (out['num'][i],out['exptype'][i],out['avgflux'][i],out['mask'][i],out['okay'][i],sbset))

    return out
