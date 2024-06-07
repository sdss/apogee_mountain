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

#from . import config,apquick  # get loaded config values 
from apogee_mountain import config,apquick  # get loaded config values 
from apogee_mountain import gfit

# This checks APOGEE exposures to make sure that they are okay

observatory = os.getenv("OBSERVATORY")
# [ypos, xpos, flux] for various types of frames
if observatory == "APO":
    prefix = 'ap'
    skyline = [1091,1100,130000/45]
    tharline = [1002,902,52000/12]
    uneline = [1022,1190,6100/40]
    fpiline = [1022,1040,10450/45]
    fpi1line = [528,1027,10450/45]
    fpi2line = [1532,1030,10450/45]
    domeline = [1091,1100,4100/5*1.3*1.3]
    quartzline = [1091,1100,13000/10*1.3*1.3]
    intflatref = 765
    darkref = 1.
else:
    prefix = 'as'
    skyline = [1088,1106,130000/45*0.2]
    tharline = [999,908,52000/12*.55]
    uneline = [1019,1196,6100/40*.55]
    fpiline = [1019,1046,10450/45]
    fpi1line = [606,1033,10450/45]
    fpi2line = [1483,1036,10450/45]
    domeline = [1088,1106,4100/5*1.3*0.67*1.25]
    quartzline = [1088,1106,13000/10*1.3*4*1.25]
    intflatref = 765
    darkref = 1.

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
    expinfo['dithpix'][0] = head.get('dithpix')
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
    if expinfo['exptype'][0]=='ARCLAMP' and expinfo['arctype'][0]=='None' and 'FPI' in head.get('OBSCMNT'):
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
    #nfowler = 2
    nfowler = 1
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

def getline(sub,line,norm=1,plot=False,verbose=False) :
    """ Do gaussian fits to a line in the center of input regions
    """
    xc=line[1]
    yc=line[0]
    y0,x0=np.unravel_index(np.argmax(sub[yc-5:yc+5,xc-20:xc+20]),sub[yc-5:yc+5,xc-20:xc+20].shape)
    x0+=xc-20
    y0+=yc-5
    try : 
        # central fit
        xcoeff=gfit.gfit1d(sub[y0,:].flatten(), x0,rad=4,sig=1.5,back=0,plot=plot,verbose=verbose)
        xcoeff[0]*=np.sqrt(2*np.pi)*xcoeff[2]/line[2]/norm
        xcoeff[1]-=xc
    except :
        xcoeff=[np.nan,np.nan,np.nan,np.nan]
    try :
        ycoeff=gfit.gfit1d(sub[:,x0].flatten(), y0,rad=3,sig=1.5,back=0,plot=plot,verbose=verbose)
        ycoeff[0]*=np.sqrt(2*np.pi)*ycoeff[2]/line[2]/norm
        ycoeff[1]-=yc
    except : 
        ycoeff=[np.nan,np.nan,np.nan,np.nan]

    return xcoeff, ycoeff

def getmtpflux(num) :
    im1d = fits.open('/data/apogee/quickred/{:d}/apq-{:d}.fits'.format(getmjd(num),int(num)))
    mtpflux=[]
    for i in range(10) :
        mtpflux.append(np.median(im1d[2].data['flux'][300-(i+1)*30:300-i*30]))

    return mtpflux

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
    sub = im[:,skyline[1]-100:skyline[1]+100]
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    nread = expinfo['nread'][0]
    avgpeakflux_perread = avgpeakflux/nread
    # Check skyline flux
    if avgpeakflux_perread<100:  # DLN 08/22/2022, changed from 200->100
        mask |= 2**4

    return avgpeakflux_perread,mask,getline(im,skyline,norm=nread),getline(im,fpi1line,norm=nread),getline(im,fpi2line,norm=nread)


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
    nread = expinfo['nread'][0]
    avgpeakflux_perread = avgpeakflux/nread
    # Check the flux
    if avgpeakflux_perread<500:
        mask |= 2**4

    return avgpeakflux_perread,mask,getline(im,domeline,norm=nread)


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
    nread = expinfo['nread'][0]
    avgpeakflux_perread = avgpeakflux/nread
    # Check the flux
    if avgpeakflux_perread<500:
        mask |= 2**4

    return avgpeakflux_perread,mask,getline(im,quartzline,norm=nread)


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
        line = uneline
        sub = im[:,line[1]-100:line[1]+100]
        if observatory == 'APO' : thresh = 40
        else : thresh = 40*0.55
    # THARNE
    #  bright line at X=1566
    elif arctype=='THAR':
        line = tharline
        sub = im[:,line[1]-100:line[1]+100]
        if observatory == 'APO' : thresh = 1000
        else : thresh = 1000*0.55
    else:
        print(expinfo)
        sub = im[:,900:1100]
        thresh = 10
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    nread = expinfo['nread'][0]
    avgpeakflux_perread = avgpeakflux/nread
    # Check the line flux
    if avgpeakflux_perread<thresh:
        mask |= 2**4

    return avgpeakflux_perread,mask,getline(im,line,norm=nread)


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
    nread = expinfo['nread'][0]
    avgpeakflux_perread = avgpeakflux/nread
    # Check the flux
    if avgpeakflux_perread<70:
        mask |= 2**4

    return avgpeakflux_perread,mask,getline(im,fpiline,norm=nread)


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
    sub = im[:,skyline[1]-100:skyline[1]+100]
    smsub = medfilt2d(sub,(1,7))  # smooth in spectral axis
    resmsub = dln.rebin(smsub,(2048//8,200),tot=True) # rebin in spatial axis
    peakflux = np.nanmax(resmsub,axis=1)  # peak flux feature in spectral dim.
    avgpeakflux = np.nanmean(peakflux)
    avgpeakflux_perread = avgpeakflux/expinfo['nread'][0]
    # Check skyline flux
    if avgpeakflux_perread<200:
        mask |= 2**4

    return avgpeakflux_perread,mask


def check(nums,verbose=True,logger=None,display=None):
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

    dt = np.dtype([('num',int),('field',(np.str,40)),('design',(np.str,40)),('config',(np.str,40)),
                   ('exptype',(np.str,50)),('dithpix',float),('nread',int),
                   ('avgflux',float),('relflux',float),('mask',int),('okay',bool),
                   ('dx',float),('dy',float),('sigx',float),('sigy',float),('fpi1',float),('fpi2',float)])
    out = np.zeros(nexp,dtype=dt)
    dt = np.dtype([('num',int), ('exptype',(np.str,50)),('nread',int), 
                   ('mtp1',float),('mtp2',float),('mtp3',float),('mtp4',float),('mtp5',float),
                   ('mtp6',float),('mtp7',float),('mtp8',float),('mtp9',float),('mtp10',float)])
    outmtp = np.zeros(nexp,dtype=dt)
    out['avgflux'] = np.nan
    out['mask'] = -1
    out['okay'] = False
    if verbose:
        logger.info('NUM           EXPTYPE      MASK   OKAY')
    for i in range(nexp):
      try :
        num = nums[i]
        expinfo = getinfo(num)
        if expinfo['nraw'][0]==0:
            logger.info('exposure '+str(num)+' not found')
            continue
        out['num'][i] = num
        out['field'][i] = expinfo['fieldid'][0]
        out['design'][i] = expinfo['designid'][0]
        out['config'][i] = expinfo['configid'][0]
        if expinfo['exptype'] == 'ARCLAMP' :
            out['exptype'][i] = expinfo['exptype'][0]+'-'+expinfo['arctype'][0]
        else :
            out['exptype'][i] = expinfo['exptype'][0]
        out['dithpix'][i] = float(expinfo['dithpix'][0])
        out['nread'][i] = expinfo['nread'][0]
        avgflux,mask = None,None
        # Exposure types
        xcoeff = [np.nan,np.nan,np.nan,np.nan]
        fpi1xcoeff = [np.nan,np.nan,np.nan,np.nan]
        fpi2xcoeff = [np.nan,np.nan,np.nan,np.nan]
        ycoeff = [np.nan,np.nan,np.nan,np.nan]
        im = getim(num)
        if display is not None :
            display.tv(im)
            pdb.set_trace()
        exptype = expinfo['exptype'][0].lower()
        if exptype=='dark':
            avgflux,mask = check_dark(im,expinfo)
            relflux=avgflux/darkref
        elif exptype=='object':
            avgflux,mask,(xcoeff,ycoeff),(fpi1xcoeff,fpi1ycoeff),(fpi2xcoeff,fpi2ycoeff) = check_object(im,expinfo)
            relflux=xcoeff[0]
        elif exptype=='domeflat':
            avgflux,mask,(xcoeff,ycoeff) = check_domeflat(im,expinfo)
            xcoeff = [np.nan,np.nan,np.nan,np.nan]
            relflux=ycoeff[0]
            outmtp['num'][i] = num
            outmtp['exptype'][i] = expinfo['exptype'][0]
            outmtp['nread'][i] = expinfo['nread'][0]
            mtpflux = getmtpflux(num)
            for imtp in range(10) :
              outmtp['mtp{:d}'.format(imtp+1)][i] = mtpflux[imtp]/outmtp['nread'][i]/domeline[2]*100
        elif exptype=='quartzflat':
            avgflux,mask,(xcoeff,ycoeff) = check_quartzflat(im,expinfo)
            xcoeff = [np.nan,np.nan,np.nan,np.nan]
            relflux=ycoeff[0]
            outmtp['num'][i] = num
            outmtp['exptype'][i] = expinfo['exptype'][0]
            outmtp['nread'][i] = expinfo['nread'][0]
            mtpflux = getmtpflux(num)
            for imtp in range(10) :
              outmtp['mtp{:d}'.format(imtp+1)][i] = mtpflux[imtp]/outmtp['nread'][i]/quartzline[2]*100
        elif exptype=='arclamp':
            avgflux,mask,(xcoeff,ycoeff) = check_arclamp(im,expinfo)
            relflux=xcoeff[0]
        elif exptype=='fpi':
            avgflux,mask,(xcoeff,ycoeff) = check_fpi(im,expinfo)
            relflux=xcoeff[0]
        elif exptype=='internalflat':
            avgflux,mask = check_internalflat(im,expinfo)
            relflux=avgflux/intflatref
        elif exptype=='skyflat':
            avgflux,mask,(xcoeff,ycoeff) = check_skyflat(im,expinfo)
            relflux=xcoeff[0]
        else:
            avgflux = None
            mask = None
            relflux = None
            logger.info('exptype: '+str(expinfo['exptype'])+' not known')

        if mask is not None:
            out['mask'][i] = mask
            out['avgflux'][i] = avgflux
            out['relflux'][i] = relflux*100
            out['dx'][i] = xcoeff[1]
            out['sigx'][i] = xcoeff[2]
            out['dy'][i] = ycoeff[1]
            out['sigy'][i] = ycoeff[2]
            out['fpi1'][i] = fpi1xcoeff[0]*100
            out['fpi2'][i] = fpi2xcoeff[0]*100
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
      except:
        print('problem with exposure: ',nums[i])

    return out, outmtp
