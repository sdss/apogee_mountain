#!/usr/bin/env python

"""APZIP.PY - APOGEE raw datacube compression software"""

from __future__ import print_function

__authors__ = 'David Nidever <dnidever@montana.edu>'
#__version__ = '20180922'  # yyyymmdd                                                                                                                                                                

import os
import numpy as np
import warnings
import time
from astropy.io import fits
from astropy.table import Table, Column
from glob import glob
from . import config  # get loaded config values                                                                                                                                                     
from . import __version__
import subprocess
import traceback
import tempfile
import shutil

from pydl.pydlutils import yanny


def zip(input,delete=True,verbose=True):
    """
    This program compresses the raw APOGEE files
    using various techniques.

    If the output compressed file already exists then
    it is automatically overwritten!

    This program is specificially designed to compress
    ONLY raw APOGEE data.  It must be in this EXACT format:
    HDU0: header but NO data
    HDU1: header, read1 image  as UNSIGNED INTEGERS (BITPIX=16 or UINT)
    HDU2: header, read2 image  as UNSIGNED INTEGERS (BITPIX=16 or UINT)
    and so on for all the reads.

    Parameters
    ----------
    input : list
       A list of input raw bundled APOGEE fits files.
    delete : boolean, optional
       Delete the original file after successfully compressing.
    verbose : boolean, optional
       Print information to the screen.  Default is True.
    
    Returns
    -------
    The files are compressed and have filenames with
    extensions of ".apz".

    Example
    -------
    zip('apR-a-00000085.fits')

    By D.Nidever  August 2010
    Translated by D.Nidever from IDL to python June 2021
    """

    t0 = time.time()

    # Get the inputs
    LOADINPUT,input,files,count=nfiles

    # More than one file input
    if nfiles>1:
        if verbose: print(str(nfiles),' files input')
        for i in range(nfiles):
            if verbose:
                print(str(i+1),'/',str(nfiles))
                print(' ')
            apzip(files[i],delete=delete,verbose=verbose)
        return


    # Does the file exist
    if os.path.exists(files) is False:
        print(files,' NOT FOUND')
        return

    # Check that "fpack" is available
    out = subprocess.run(['which','fpack'],shell=False,capture_output=True)
    if out.stdout.strip().decode()=='':
        print('FPACK not found')
        return


    # Check that the extension is ".fits"
    fdir = os.path.dirname(files)+'/'
    fil = os.path.basename(files)
    base,ext = os.path.splitext(fil)
    if ext != 'fits':
        print('Extension must be .fits')
        return

    # Test that we can read the file
    try:
        im,head = fits.getdata(files,0)
    except:
        print('Error reading ',files)
        traceback.print_exc()
        return

    # verify the validity of the checksum and datasum from the header
    # Open the file pix.fits verifying the checksum values for all HDUs
    try:
        hdul = fits.open(files, checksum=True)
        hdu1 = hdul[0]
        if hdu1._checksum_valid!=1:
            # the checksum doesn't match -> send a warning and keep going
            print('BAD checksum for file (ext=0) ',files)
            return
    except:
        print('Error validating checksum ',files)
        traceback.print_exc()
        return       

    # Temporary directory
    tempdir = fdir


    infoin = FILE_INFO(files)
    if not keyword_set(silent) then $
    print,'Compressing >>',files,'<< (',strtrim(string(infoin.size/1e6,format='(F10.2)'),2),' MB)'


    # Check format and get number of reads
    #--------------------------------------
    # Check primary header, no data allowed
    head0 = headfits(files,exten=0,errmsg=errmsg)
    if sxpar(head0,'NAXIS') ne 0 :
        error = 'Primary HDU has data in it.  This is not allowed!'
        if not keyword_set(silent) then print,error
        return

    flag = 0
    nreads = 0
    while flag==0:
        nreads++

        # Getting header
        head = headfits(files,exten=nreads,errmsg=message)

        # Checking data format
        if message eq '' :
            bitpix = sxpar(head,'BITPIX')
            if bitpix ne 16 :
                error = 'Error: BITPIX='+strtrim(bitpix,2)+'  READS must be UNSIGNED INTEGERS (BITPIX=16)'
                if not keyword_set(silent) then print,error
                return

        if message ne '' then flag=1  # there was an error, stop

    nreads--  # last one was too much

    if verbose: print('Nreads = ',str(nreads))


    # There is data to compress, Nreads>0
    #-------------------------------------
    if nreads>=1:

        # Load first read
        hdu = hdul[1]
        if hdu._checksum_valid != 1:
            # the checksum doesn't match -> send a warning and keep going
            print('BAD checksum for file (ext=0) ',files)
            return
  
        shape1 = im.shape
        npix = shape[0]
        im1 = long(im)  # The first image


        # Step I: Make dCounts temporary file
        #------------------------------------
        if verbose: print('Step I: Making dCounts temporary file')

        tid,tfile = tempfile.mkstemp(prefix="apzip",dir=tempdir)
        dcounts_tempfile = tfile

        # Initialize the dCounts temporary file
        head0 = hdul[0].header
        #head0 = headfits(files,exten=0)      # get exten=0 header
        #sxaddpar,head0,'SIMPLE','T',''
        #sxdelpar,head0,'CHECKSUM'
        #sxdelpar,head0,'DATASUM'
        #FITS_ADD_CHECKSUM, head0, /no_timestamp
        #MWRFITS,0,dcounts_tempfile,head0,/create,/no_comment  # exten=0 is blank
        outhdu = fits.open(dcounts_tempfile,checksum=True)
        
        # Loop through the reads
        #  start with 2nd read
        lastim = im1
        tot_dcounts = im1*0.0
        for i in np.arange(2,nreads+1):

            # Load the next READ
            hdu = hdul[i]
            if hdu._checksum_valid != 1:
                # the checksum doesn't match -> send a warning and keep going
                print('BAD checksum for file (ext=0) ',files)
                return

            im = hdu.im.copy()
            im = long(im)
            shape = im.shape
            head = hdu.header.copy()
            
            # Check that the image dimension is correct
            if shape ne shape1:
                print('Images dimensions of READ1 (in exten=1) and READ'+str(i)+' (in exten='+str(i)+') do NOT MATCH')
                if os.path.exists(dcounts_tempfile): os.remove(dcounts_tempfile)
                return

            # Make dCounts
            dcounts = im - lastim

            # Fix the header
            head['BITPIX'] = 32  # needs to be LONG
            head['BZERO'] = 0
            torem = ['SIMPLE','CHECKSUM','DATASUM']
            # delete SIMPLE if present, only allowed in PDU
            for name in torem:
                if head.get(name) is not None:
                    dum = head.pop(name)
            #FITS_ADD_CHECKSUM, head, dcounts, /no_timestamp

            # Write to the temporary dCounts file
            #MWRFITS,dcounts,dcounts_tempfile,head,/silent
            newhdu = fits.PrimaryHDU(dcounts,head)
            outhdu.append(newhdu)

            # Save last read
            lastim = im

            tot_dcounts += dcounts  # add to the sum of all dCounts

        # Calculate average dCounts
        avg_dcounts = np.round( tot_dcounts/(nreads-1) )  # must be an integer


        # Initialize the final (pre-compressed) file
        #--------------------------------------------
        tid2,tfile2 = tempfile.mkstemp(prefix="apzip",dir=tempdir)
        outfile_precmp = tfile2

        # Put Average dCounts in HDU0 with the original header
        head0 = headfits(files,exten=0)
        head0['BITPIX'] = 32   # needs to be LONG
        head0['NAXIS'] = avg_dcounts.ndim,'Dimensionality'  #,after='BITPIX'
        head0['NAXIS1'] = len(avg_dcounts[:,0])  #,after='NAXIS'
        head0['NAXIS2'] = len(avg_dcounts[0,:])  #,after='NAXIS1'
        head0['BZERO'] = 0    #,after='NAXIS2'
        head0['BSCALE'] = 1   #,after='BZERO'
        torem = ['CHECKSUM','DATASUM']
        for name in torem:
            if head0.get(name) is not None:
                dum = head0.pop(name)
        #FITS_ADD_CHECKSUM, head0, avg_dcounts, /no_timestamp
        #MWRFITS,avg_dcounts,outfile_precmp,head0,/create,/no_comment

        # Put first read in exten=1
        read0 = uint(im1)
        head1 = headfits(files,exten=1)
        head1['BITPIX'] = 16  # leave as UINT
        head1['BZERO'] = 32768
        # delete SIMPLE if present, only allowed in PDU        
        torem = ['SIMPLE','CHECKSUM','DATASUM']
        for name in torem:
            if head1.get(name) is not None:
                dum = head1.pop(name)
        #FITS_ADD_CHECKSUM, head1, read0, /no_timestamp
        #MWRFITS,read0,outfile_precmp,head1,/silent

        # Step II: Load in dCounts and subtract AVG dCounts
        #---------------------------------------------------
        verbose: print('Step II: Subtracting average dCounts')
        for i in np.arange(1,nreads):

            # Load dCounts image (use mrdfits to keep header intact for checksum)
            dcounts = MRDFITS(dcounts_tempfile,i,head,/silent)
            hdu = temphdu[i]

            if hdu._checksum_valid != 1:
                # the checksum doesn't match -> send a warning and keep going
                print('BAD checksum for file (ext='+str(i)+') '+dcounts_tempfile)
                return

            # Subtract the average dcounts
            resid = dcounts - avg_dcounts

            # Get the header for 2nd read of this pair
            #  read=2 for first dcounts
            head = headfits(files,exten=i+1)

            # Difference images minus Mean count rate
            head['BITPIX'] = 32  # needs to be LONG
            head['BZERO'] = 0
            # delete SIMPLE if present, only allowed in PDU        
            torem = ['SIMPLE','CHECKSUM','DATASUM']
            for name in torem:
                if head.get(name) is not None:
                    dum = head.pop(name)
            #FITS_ADD_CHECKSUM, head, resid, /no_timestamp
            #MWRFITS,resid,outfile_precmp,head,/silent


        # Delete temporary file
        if os.path.exists(dcounts_tempfile): os.remove(dcounts_tempfile)

    # No data to compress, Nreads=0
    #-------------------------------
    else:
        # Making pre-compressed temporary filename
        tid2,tfile2 = tempfile.mkstemp(prefix="apzip",dir=tempdir)
        outfile_precmp = tfile2
        shutil.filecopy(files,outfile_precmp)
        #FILE_COPY,files,outfile_precmp,/over,/allow  # just copy file


    # Step III: Compress the file with fpack
    #--------------------------------------
    if verbose: print('Step III: Compressing with fpack')
    if os.path.exists(outfile_precmp+'.fz'): os.remove(outfile_precmp+'.fz')
    out = subprocess.run(['fpack','-C',outfile_precmp],shell=False,capture_output=True)
    if out.stdout.strip().decode() != '':
        print('fpack error')
        print(out.stdout.strip().decode())
        if os.path.exists(outfile_precmp): os.remove(outfile_precmp)
        return
    
    #SPAWN,['fpack','-C',outfile_precmp],/noshell,out,errout   # -C suppresses checksum update
    #outbd = where(stregex(out,'error',/fold_case,/boolean) eq 1,noutbd)
    #if errout[0] ne '' or noutbd gt 0 :
    #    if errout[0] ne '' then error = 'fpack error '+errout
    #    if nbdout gt 0 then error=error+out
    #    if not keyword_set(silent) then print,error
    #    FILE_DELETE,outfile_precmp,/allow   # delete temporary file
    #    return


    # Make final output filename
    outdir = os.path.dirname(files)+'/'
    outbase,dum = os.path.splitext(os.path.basename(files))
    finalfile = outdir+outbase+'.apz'

    # Rename the compressed file
    if os.path.exists(finalfile) and verbose:
        print('Overwriting ',finalfile)
    if os.path.exists(finalfile): os.remove(finalfile)
    sh.move(outfile_precmp+'.fz',finalfile)

    # Delete temporary files
    if os.path.exists(outfile_precmp): os.remove(outfile_precmp)  # delete temporary file

    # Delete original file
    if delete:
        if verbose: print('Deleting Original file ',files)
        os.remove(files)

    # Final compression
    infoout = file_info(finalfile)
    if verbose:
        print('Input file size = ',str(infoin.size),' bytes')
        print('Output file size = ',str(infoout.size),' bytes')
        print('Compression ratio = ',str(float(infoin.size)/infoout.size))

    # Time elapsed
    dt = time.time()-t0
    if verbose: print(dt = ',dt,' sec')
