import glob
import copy
import pdb
import os
import sys
import numpy as np
from astropy.io import fits, ascii
from astropy.table import Table
from astropy.time import Time
from sdss.utilities import yanny
from holtztools import plots
import matplotlib.pyplot as plt

apqBase = '/data/apogee/quickred/'
gain = 1.9

"""  do module load apogeeql before running this script  """


""" Routine for making files needed by Eddie Schlafly for SDSS-V commissioning """
def makeEddieFiles(expid=None, overwrite=False, dobundle=False):

    # Make sure exposure ID is an integer
    if type(expid) != int:
        try:
            expid = int(expid)
        except:
            raise ValueError('The expid should be an integer. Try again.')

    
    observatory = os.getenv('OBSERVATORY')

    configBase = os.environ['SDSSCORE_DIR']+'/'+observatory.lower()+'/summary_files/'

    # Construct MJD from exposure ID
    mjd = '{:05d}'.format(int((expid - expid % 10000 ) / 10000) + 55562)

    # Verify existence of apq file corresponding to exposure ID
    apqPath = apqBase + str(mjd) + '/' + 'apq-' + str(expid) + '.fits'
    if os.path.exists(apqPath) == False: raise ValueError('Problem: could not find ' + apqPath)

    try : os.mkdir(apqBase+str(mjd)+'/dither') 
    except OSError : pass

    apq = fits.open(apqPath)
    if apq[0].header['EXPTYPE'] != 'OBJECT' : return
    t=Time(apq[0].header['DATE-OBS'])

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
    outfile = os.path.dirname(apqPath) + '/dither/ditherAPOGEE-' + str(expid) + '-'+str(fieldid)+'.fits'
    if os.path.exists(outfile):
        if overwrite is False:
            print('Output file ' + os.path.basename(outfile) + ' already exists.')
            raise ValueError('Set "overwrite=True" to remake the file.')

    # Set up output structure
    dt = np.dtype([('expid',            np.int64),
                   ('exptime',          np.float64),
                   ('mjd_obs',          np.float64),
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
    out['mjd_obs'] =           t.mjd
    out['camera'] =            'APOGEE'

    # Info from apq file
    out['targetid'] =          apq['apogee_id']
    #out['target_ra'] =         apq['ra']
    #out['target_dec'] =        apq['dec']
    out['fiber'] =             fiberid
    out['objtype'] =           apq['objtype']
    out['hmag'] =              apq['hmag']
    out['spectroflux'] =       apq['flux'] * gain / exptime
    out['spectroflux_ivar'] =  1 / ((apq['err'] * gain / exptime) ** 2)

    # If science frame, read in the configuration file, find APOGEE fibers, and sort by fiberid
    if (configid != -1) and (configid is not None) and (configid != ''):
        configgrp = '{:0>4d}XX'.format(int(configid) // 100)
        configsgrp = '{:0>3d}XXX/'.format(int(configid) // 1000)
        configPath = configBase + configsgrp + configgrp + '/confSummary-' + str(configid) + '.par'
        if os.path.exists(configPath) == False: raise ValueError('Problem: could not find ' + configPath)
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
        #out['delta_x_arcsec'][ind1] =    delta_ra[ind2]
        #out['delta_y_arcsec'][ind1] =    delta_dec[ind2]

        # calculate ra and dec offsets and load these plus catalog positions into appropriate columns
        racat = np.array(fibermap['racat'])[apogee]
        deccat = np.array(fibermap['deccat'])[apogee]
        ra = np.array(fibermap['ra'])[apogee]
        dec = np.array(fibermap['dec'])[apogee]
        out['delta_x_arcsec'][ind1] =    (ra[ind2]-racat[ind2])*np.cos(float(conf['decCen'])*np.pi/180.)*3600.
        out['delta_y_arcsec'][ind1] =    (dec[ind2]-deccat[ind2])*3600.
        out['target_ra'][ind1] =         np.array(fibermap['racat'])[apogee]
        out['target_dec'][ind1] =        np.array(fibermap['deccat'])[apogee]

    # Write the fits file to disk
    hdulist=fits.HDUList()
    h=fits.PrimaryHDU()
    apq = fits.open(apqPath)[0].header
    for card in ['RA','DEC','ROTPOS','AZ','ALT','IPA'] :
        try: h.header[card] = apq[card]
        except KeyError: pass
    try:
        int(configid)
    except ValueError:
        configid = -1
    h.header['CONFIGID'] = int(configid)
    hdulist.append(h)
    hdulist.append(fits.BinTableHDU(out))
    hdulist.writeto(outfile,overwrite=True)
  
    #Table(out).write(outfile, overwrite=True)
    print('Made ' + outfile)

    if dobundle : bundle(int(mjd),int(fieldid))

    return out

def bundle(mjd,field,cam='APOGEE',files=None,suffix='') :
    """ Routine to bundle up the dither files for an individual field,
          including making some plots and an HTML summary
    """
    if cam == 'APOGEE' : 
        apqDir = apqBase + str(mjd) + '/' 
        if files is None : files = glob.glob(apqDir+'/dither/ditherAPOGEE-*-*'+str(field)+'*.fits')
        outfile=apqDir+'/dither/ditherAPOGEE{:05d}-{:d}.fits'.format(mjd,field)
        fp=open(apqDir+'/dither/ditherAPOGEE{:05d}-{:d}.html'.format(mjd,field),'w')
        specid=2
    else :
        apqDir = '/data/boss/sos/' + str(mjd) + '/' 
        if files is None : files = glob.glob(apqDir+'/dither/ditherBOSS-*-{:s}-{:d}.fits'.format(cam,field))
        outfile=apqDir+'/dither/ditherBOSS{:05d}-{:d}-{:s}{:s}.fits'.format(mjd,field,cam,suffix)
        fp=open(apqDir+'/dither/ditherBOSS{:05d}-{:d}-{:s}{:s}.html'.format(mjd,field,cam,suffix),'w')
        specid=1

    # output HTML file
    fp.write('<HTML><BODY>\n')
    fp.write('<TABLE BORDER=2>\n')

    # get all of the files for this field
    all=[]
    for i,f in enumerate(np.sort(files)) :
        a=fits.open(f) #[1].data
        data=a[1].data

        if i==0 :
            fiber0,ra0,dec0,decCen=config(a[0].header['CONFIGID'],specid=specid,useparent=False,useconfF=True)
        fiber,ra,dec,decCen=config(a[0].header['CONFIGID'],specid=specid,useparent=False,useconfF=False)

        vals, ind1, ind2 = np.intersect1d(data['fiber'],fiber,return_indices=True)
        data['delta_x_arcsec'][ind1] = (ra[ind2]-ra0[ind2])*np.cos(float(decCen)*np.pi/180.)*3600.
        data['delta_y_arcsec'][ind1] = (dec[ind2]-dec0[ind2])*3600.
  
        #plots for this exposure
        fig,ax=plots.multi(3,1,figsize=(12,3))
        gd=np.where(data['hmag']>0)[0]
        rad= np.sqrt(data['xfocal']**2+data['yfocal']**2)
        plots.plotc(ax[0],data['delta_x_arcsec'][gd],data['delta_y_arcsec'][gd],rad[gd],size=10,
                    xr=[-10,10],yr=[-10,10],xt='delta_x',yt='delta_y',colorbar=True,zt='radius',zr=[0,300])
        plots.plotc(ax[1],data['hmag'][gd],2.5*np.log10(data['spectroflux'][gd]),rad[gd],size=10,colorbar=True,
                    xt='mag',yt='2.5log(flux)',zt='radius',zr=[0,300])
        plots.plotc(ax[2],data['xfocal'][gd],data['yfocal'][gd],data['hmag'][gd]+2.5*np.log10(data['spectroflux'][gd]),size=10,
                    colorbar=True,xt='xfocal',yt='yfocal',zt='zeropoint')
        fig.tight_layout()
        fig.savefig(f.replace('.fits','.png'))

        # html
        f=os.path.basename(f)
        fp.write('<TR><TD>{:s}<TD><A HREF={:s}> <IMG SRC={:s} SIZE=800></a>\n'.format(
                f,f.replace('.fits','.png'),f.replace('.fits','.png')))

        plt.close()

        all.append(data)

    fp.write('</TABLE>\n')

    fp.write('<A HREF={:s}><IMG SRC={:s} WIDTH=800></A>\n'.format(
             os.path.basename(outfile.replace('.fits','_mean.png')),
             os.path.basename(outfile.replace('.fits','_mean.png'))))

    fp.write('<TABLE BORDER=2>\n')

    # bundle all of the exposure into a summary file and output
    out=Table()
    for col in all[0].columns :
        c=[]
        for exp in all :
            c.append(exp[col.name])
        out[col.name] = np.vstack(c).T
    out.write(outfile,overwrite=True)

    xmean=[]
    ymean=[]
    for star in out :
        fig,ax=plots.multi(1,1,figsize=(5,4))
        rad= np.sqrt(star['xfocal']**2+star['yfocal']**2)
        plots.plotc(ax,star['delta_x_arcsec'],star['delta_y_arcsec'],rad,zr=[0,300],size=30,xr=[-5,5],yr=[-5,5],colorbar=True,zt='Radius')
        ax.plot([0,0],[-5,5])
        ax.plot([-5,5],[0,0])
        f=outfile.replace('.fits','-{:d}.png'.format(star['fiber'][0]))
        #f=apqDir+'/dither/ditherAPOGEE{:5d}-{:d}-{:d}.png'.format(mjd,field,star['fiber'][0])
        fig.savefig(f)
        plt.close()
        fp.write('<TR><TD>{:d}<TD>{:f}<br>{:f}<TD>{:f}<TD><A HREF={:s}><IMG SRC={:s} WIDTH=200></A>\n'.
                format(star['fiber'][0],star['target_ra'][0],star['target_dec'][0],star['hmag'][0],
                       os.path.basename(f),os.path.basename(f)))
        gd=np.where((np.abs(star['delta_x_arcsec'])<5)&(np.abs(star['delta_y_arcsec'])<5))[0]
        xmean.append(star['delta_x_arcsec'][gd].mean())
        ymean.append(star['delta_y_arcsec'][gd].mean())
    fig,ax=plots.multi(2,1,figsize=(10,4))
    plots.plotc(ax[0],out['xfocal'][:,0],out['yfocal'][:,0],np.array(xmean),xr=[-400,400],yr=[-400,400],size=20,colorbar=True,zt='xmean',zr=[-4,4])
    plots.plotc(ax[1],out['xfocal'][:,0],out['yfocal'][:,0],np.array(ymean),xr=[-400,400],yr=[-400,400],size=20,colorbar=True,zt='ymean',zr=[-4,4])
    fig.tight_layout()
    fig.savefig(outfile.replace('.fits','_mean.png'))
   
    fp.write('</TABLE></BODY></HTML>\n')
    fp.close()

    return out

def config(cid,specid=2,struct='FIBERMAP',useparent=True,useconfF=False) :
    """ Get FIBERMAP structure from configuration file for specified instrument
           including getting parent_configuration if needed (for scrambled configurations)
    """
    if useconfF : confname='confSummaryF'
    else :confname='confSummary'
    if isinstance(cid,str):
        conf = yanny.yanny(cid)
    else :
        conf = yanny.yanny(os.environ['SDSSCORE_DIR']+'/apo/summary_files/{:04d}XX/{:s}-{:d}.par'.format(cid//100,confname,cid))
        if useparent :
            try :
                parent = int(conf['parent_configuration'])
                if parent > 0 :
                    conf = yanny.yanny(os.environ['SDSSCORE_DIR']+'/apo/summary_files/{:04d}XX/{:s}-{:d}.par'.format(parent//100,confname,parent))
            except :  pass

    gd =np.where((np.array(conf[struct]['spectrographId']) == specid) & (np.array(conf[struct]['fiberId']) > 0) )[0]
    return np.array(conf[struct]['fiberId'])[gd],np.array(conf[struct]['ra'])[gd],np.array(conf[struct]['dec'])[gd],conf['decCen']

