#!/usr/bin/env python

# Make thumbnail PNG of an APOGEE 2D exposure using CDR

# D. Nidever 10/25/21

import os
import numpy as np
from glob import glob
from argparse import ArgumentParser
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

observatory = os.getenv("OBSERVATORY")
if observatory == "APO":
    prefix = 'ap'
else:
    prefix = 'as'

def num2mjd(expnum):
    """ Convert exposure number to MJD."""
    num = (int(expnum) - int(expnum)%10000 ) / 10000
    return(int(num)+55562)

def thumbnail(expnum,nbin=4,outdir=None,ext='jpg'):
    """ Make a thumbnail for a single APOGEE exposure using CDR."""

    rawdir = '/data/apogee/raw/'
    archive_dir = '/data/apogee/archive/'
    quickred_dir = '/data/apogee/quickred/'

    mjd = num2mjd(expnum)
    files = glob(rawdir+str(mjd)+'/'+prefix+'Raw-%8d-???.fits' % (int(expnum)))
    nfiles = len(files)
    if nfiles==0:
        print('No apRaw files for '+str(expnum))
        return
    files = np.sort(files)

    # Load 2nd image
    im1,head1 = fits.getdata(rawdir+str(mjd)+'/'+prefix+'Raw-%8d-002.fits' % (int(expnum)),header=True)
    im1 = im1.astype(int)
    im1 = im1[:,0:3*2048]  # trim

    # Load last image
    im2,head2 = fits.getdata(files[-1],header=True)
    im2 = im2.astype(int)
    im2 = im2[:,0:3*2048]  # trim

    # CDR
    im = im2-im1

    # Rebin
    newsh = (im.shape[0]//nbin,im.shape[1]//nbin)
    shape = (newsh[0], im.shape[0] // newsh[0],
             newsh[1], im.shape[1] // newsh[1])
    smim = im.reshape(shape).mean(-1).mean(1)

    med = np.median(im)
    sig = np.median(np.abs(im-med))*1.4826

    # Make image
    if outdir is None:
        outdir = quickred_dir+str(mjd)
    figfile = outdir+'/'+prefix+'Raw-'+str(expnum)+'_thumb.'+ext
    if os.path.exists(quickred_dir+str(mjd)) is False:
        os.mkdir(quickred_dir+str(mjd))
    figsize = 8  #10
    fig, ax = plt.subplots(1,1,figsize=(figsize,0.5*figsize))
    vmin = med-5*sig
    vmax = med+5*sig
    ax1 = ax.imshow(smim,origin='lower',vmin=vmin,vmax=vmax,extent=(-3072,3072,0,2047))
    ax.plot([-1024,-1024],[0,2047],c='w',linewidth=0.5)
    ax.plot([1024,1024],[0,2047],c='w',linewidth=0.5)
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    exptype = head2.get('exptype')
    nreads = head2.get('nframes')
    title = str(expnum)+' '+exptype+' '+str(nreads)+' reads'
    plt.title(title)
    cax = fig.add_axes([ax.get_position().x1+0.01,ax.get_position().y0,0.02,ax.get_position().y1-ax.get_position().y0])
    fig.colorbar(ax1, cax=cax)
    plt.savefig(figfile,bbox_inches='tight')
    plt.close(fig)
    print('Saving figure to '+figfile)
