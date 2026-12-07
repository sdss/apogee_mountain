#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# updated 10/07/2022 John Donor

__authors__ = 'David Nidever <dnidever@montana.edu>'
__version__ = '20210608'  # yyyymmdd


import os
import traceback
import numpy as np
# import threading
from astropy.io import fits
from . import apquick,thumbnail,makeEddieFiles,qlhtml
from . import config,check  # import the loaded config

from sdssdb.peewee.sdss5db.opsdb import Quicklook, Quickred, CameraFrame

observatory = os.getenv('OBSERVATORY')
if observatory=='APO':
    prefix = 'ap'
else:
    prefix = 'as'


def getmjd(frame):
    """ Get chracter MJD from frame number """
    num = (int(frame) - int(frame) % 10000 ) / 10000
    return int(num)+55562


def physdbvalues(coefstr,model):
    """ Values from the physical S/N vs. H fit (and the config H range) for the
        database columns that the installed sdssdb model actually has.  Older
        sdssdb versions (without these columns) get an empty dictionary, so
        the rest of the write is unaffected."""
    def tofloat(x):
        return None if x is None or not np.isfinite(x) else float(x)
    cols = coefstr.colnames
    if 'snr_fid_phys' not in cols:
        return {}
    params = np.atleast_1d(coefstr['snrhmag_params'][0])
    coef = np.atleast_1d(coefstr['logsnr_hmag_coef_phys'][0])
    vals = {'snr_standard_phys': tofloat(coefstr['snr_fid_phys'][0]),
            'snr_predict_phys': tofloat(coefstr['snr_predict_phys'][0]),
            'logsnr_hmag_coef_phys': None if not np.all(np.isfinite(coef)) else [float(c) for c in coef],
            'snrhmag_logs0': tofloat(params[0]) if len(params)>0 else None,
            'snrhmag_ht': tofloat(params[1]) if len(params)>1 else None,
            'snrhmag_status': str(coefstr['snrhmag_status'][0]),
            'hmag_min': tofloat(coefstr['hmag_min'][0]) if 'hmag_min' in cols else None,
            'hmag_max': tofloat(coefstr['hmag_max'][0]) if 'hmag_max' in cols else None}
    fields = model._meta.fields
    return {k:v for k,v in vals.items() if k in fields}


def writedb(cat,coefstr,exposure_pk,tablename,dither_named='?'):
    """ Write quicklook information to the database."""

    if tablename == 'quicklook':
        try:
            # pk | snr_standard | logsnr_hmag_coef | exposure_pk | readnum | exptype | hmag_standard | snr_standard_scale | snr_predict | logsnr_hmag_coef_all | zeropt
            Quicklook.create(snr_standard=coefstr['snr_fid'][0],
                             logsnr_hmag_coef=coefstr['logsnr_hmag_coef'][0],
                             exposure_pk=exposure_pk,
                             readnum=coefstr['read'][0],
                             exptype=coefstr['exptype'][0],
                             hmag_standard=coefstr['hmag_fid'][0],
                             snr_standard_scale=coefstr['snr_fid_scale'][0],
                             snr_predict=coefstr['snr_predict'][0],
                             logsnr_hmag_coef_all=coefstr['logsnr_hmag_coef_all'][0],
                             zeropt=coefstr['zeronorm'][0],
                             **physdbvalues(coefstr,Quicklook))
        except:
            print('write quicklook exception')
            traceback.print_exc()

    elif tablename == 'quickred':
        try:
            # pk | exposure_pk | snr_standard | logsnr_hmag_coef | dither_pixpos | snr_source | hmag_standard | snr_standard_scale | logsnr_hmag_coef_all | zeropt
            qr, created = Quickred.get_or_create(exposure_pk=exposure_pk)
            qr.snr_standard = coefstr['snr_fid'][0]
            qr.logsnr_hmag_coef = coefstr['logsnr_hmag_coef'][0]
            qr.dither_pixpos = coefstr['ditherpos'][0]
            qr.dither_named = dither_named
            qr.snr_source = 'quicklook'
            qr.hmag_standard = coefstr['hmag_fid'][0]
            qr.snr_standard_scale = coefstr['snr_fid_scale'][0]
            qr.logsnr_hmag_coef_all = coefstr['logsnr_hmag_coef_all'][0]
            qr.zeropt = coefstr['zeronorm'][0]
            for k,v in physdbvalues(coefstr,Quickred).items():
                setattr(qr,k,v)

            if not created:
                print(f'Updating quickred entry for exposure_pk={exposure_pk} w/ snr {coefstr["snr_fid_scale"][0]}')
            qr.save()

            # Write S/N to camera_frame as well
            # pk | exposure_pk | camera_pk | ql_sn2 | sn2 | comment
            # camera_pk=3 is for APOGEE
            # sn2 is (S/N)**2
            cf, created = CameraFrame.get_or_create(exposure_pk=exposure_pk, camera_pk=3)
            # cf.camera_pk = 3
            cf.ql_sn2 = coefstr['snr_fid_scale'][0]**2
            cf.sn2 = coefstr['snr_fid_scale'][0]**2
            cf.comment = 'apquick'
            if not created:
                print(f'Updating camera_frame entry for exposure_pk={exposure_pk} w/ snr {coefstr["snr_fid_scale"][0]}')
            cf.save()

        except:
            print('write quickred exception')
            traceback.print_exc()

    else:
        print(tablename+' not supported')


def do_quicklook(args,plugfile):
    """ Run APOGEE quicklook on a new read."""
    # run apquick.py

    # we got a new filename for the UTR exposure (full path)
    # expecting /data-ql/MJD5/apRaw-DDDDXXXX-RRR.fits,2374,2,50
    # where MJD5 is the MJD of the day
    # where DDDD is the day number starting at 0 from Jan.1 2011
    # where XXXX is the exposure number of that day
    # RRR is the UTR read number for this exposure
    # message is UTR, absolute_filename, exposure_pk, readnum, nreadsCommanded
    cmd, actor, filename, exposure_pk, readnum, numReadsCommanded = args
    basename = os.path.basename(filename)
    mjd5 = os.path.basename(os.path.dirname(filename))
    basesubs = basename.split('-')
    framenum = basesubs[1]
    readnum2 = basesubs[2]

    hfid = 11.0   # fiducial magnitude

    try:
        head = fits.getheader(filename)
        exptype = head.get('EXPTYPE')
        # Only run quicklook on these exposure types
        if exptype in ['OBJECT','QUARTZFLAT','DOMEFLAT','ARCLAMP','ASDAF']:
            # Run quicklook on every 6th read
            if readnum % 6 ==0:
                print('Running apquick')
                # Run apquick
                frame, spec, cat, coefstr = apquick.runquick(framenum,lastread=readnum,hfid=hfid,plugfile=plugfile)
                # Write information to the database, only for OBJECT exposures
                if exptype == 'OBJECT':
                    writedb(cat,coefstr,exposure_pk,'quicklook')

                # Send SNR back to STUI

                # form the string to return to the actor
                # change the bits from 1=valid to 0=valid and 1=bad
                # The status values in STR are 0-good, 1-bad
                #validBits = ishft((wavelength_status eq 0),3)
                #validBits += ishft((sky_status eq 0),2)
                #validBits += ishft((dither_status eq 0),1)
                #validBits += (fitsheader_status eq 0)
                validBits = 0  # all good

                snr_standard = coefstr['snr_fid'][0]
                snr2_time_coef = [0.0, snr_standard**2/(readnum*10.6)]
                snr2_time_recent_coef = snr2_time_coef

                # Dummy values for now
                dither_prevexp_measured = 0.0
                dither_prevexp_header = 0.0
                avg_waverange_diff = 0.0
                expected_total_readnum = numReadsCommanded
                delta_snr2_standard = 0.0
                namedDitherPos = 'A'
                
                reply = 'utrData=%d,%d,%10.2f,%.4f,%.4f,%.4f,%.4f,0x%02x,%.2f,%.2f,%.2f,%.2f,%.2f,%d,%.2f,%s,%s' % \
                         (int(framenum), int(readnum), coefstr['snr_fid'][0], snr2_time_coef[0],
                          snr2_time_coef[1] * 10.6, snr2_time_recent_coef[0], 
                          snr2_time_recent_coef[1] * 10.6, validBits, dither_prevexp_measured,
                          dither_prevexp_header, avg_waverange_diff, 
                          expected_total_readnum * 10.6, expected_total_readnum,
                          numReadsCommanded, delta_snr2_standard, exptype,
                          namedDitherPos)
                print(reply)
                actor.write(message_code="i", message={'text': reply})
                #reply_queue.put(('utrData',coefstr['framenum'][0],coefstr['read'][0],
                #                 coefstr['hmag_fid'][0],coefstr['snr_fid'][0]))
                return coefstr
            else:
                print('Skipping apquick for read %d.  Waiting for next 6th read.' % readnum)
                return None
        else:
            print('Not running quicklook on exptype = ',exptype)
            return None

    except:
        print('do_quicklook exception')
        traceback.print_exc()
        return None


def do_quickred(args,plugfile,rawdir,dither_named, skip_webpage=False):
    """ Run APOGEE quicklook on completed exposure"""
    # run apquick.py

    # message is UTRDONE, framenum, mjd5, exposure_pk
    cmd, actor, framenum, mjd5, exposure_pk = args

    hfid = 11.0  # fiducial magnitude

    try:
        firstfile = rawdir+'%d/%sRaw-%s-001.fits' % (mjd5,prefix,framenum)
        head = fits.getheader(firstfile)
        exptype = head.get('EXPTYPE')
        # Only run quicklook on these exposure types
        if exptype in ['OBJECT','QUARTZFLAT','DOMEFLAT','ARCLAMP','ASDAF']:
            # Run apquick
            print('Running apquick on full exposure')
            frame, spec, cat, coefstr = apquick.runquick(framenum,hfid=hfid,plugfile=plugfile,ncol=2048)
            # Write to file
            mjd = getmjd(framenum)
            # Get directory from the configuration settings
            if config['apogee_mountain'].get('quickred_dir') is not None:
                outdir = config['apogee_mountain'].get('quickred_dir')
            else:
                outdir = '/data/apogee/quickred/'
            if outdir.endswith('/') is False: outdir+='/'
            outdir += str(mjd)+'/'   # add MJD
            if os.path.exists(outdir) is False: os.mkdir(outdir)
            outfile = outdir + ('apq-%8d.fits' % int(framenum))
            apquick.writeresults(outfile, frame, spec, cat, coefstr)
            # Write information to the database, only for OBJECT exposures
            head = fits.getheader(outfile)
            exptype = head.get('EXPTYPE')
            if exptype == 'OBJECT':
                writedb(cat,coefstr,exposure_pk,'quickred',dither_named=dither_named)

            # QA check
            chkinfo, outmtp = check.check(framenum)
            # add this to the apq file header
            hdu = fits.open(outfile)
            hdu[0].header['avgflux'] = (chkinfo['avgflux'][0],'average flux per read')
            hdu[0].header['qamask'] = (chkinfo['mask'][0],'QA mask value')
            hdu[0].header['qaokay'] = (chkinfo['okay'][0],'Is exposure okay?')
            hdu.writeto(outfile,overwrite=True)

            # Make thumbnail
            thumbnail.thumbnail(framenum,ext='png')

            # Send SNR back to STUI
                
            # form the string to return to the actor
            # change the bits from 1=valid to 0=valid and 1=bad
            # The status values in STR are 0-good, 1-bad
            #validBits = ishft((wavelength_status eq 0),3)
            #validBits += ishft((sky_status eq 0),2)
            #validBits += ishft((dither_status eq 0),1)
            #validBits += (fitsheader_status eq 0)
            validBits = 0  # all good
            
            readnum = coefstr['read'][0]
            numReadsCommanded = coefstr['read'][0]

            snr_standard = coefstr['snr_fid'][0]
            snr2_time_coef = [0.0, snr_standard**2/(readnum*10.6)]
            snr2_time_recent_coef = snr2_time_coef
            
            # Dummy values for now
            dither_prevexp_measured = 0.0
            dither_prevexp_header = 0.0
            avg_waverange_diff = 0.0
            expected_total_readnum = numReadsCommanded
            delta_snr2_standard = 0.0
                
            reply = 'utrData=%d,%d,%10.2f,%.4f,%.4f,%.4f,%.4f,0x%02x,%.2f,%.2f,%.2f,%.2f,%.2f,%d,%.2f,%s,%s' % \
                     (int(framenum), int(readnum), coefstr['snr_fid'][0], snr2_time_coef[0],
                      snr2_time_coef[1] * 10.6, snr2_time_recent_coef[0], 
                      snr2_time_recent_coef[1] * 10.6, validBits, dither_prevexp_measured,
                      dither_prevexp_header, avg_waverange_diff, 
                      expected_total_readnum * 10.6, expected_total_readnum,
                      numReadsCommanded, delta_snr2_standard, exptype,
                      dither_named)
            print(reply)
            actor.write(message_code="i", message={'text': reply})

            # Run script to make "Eddie" files
            makeEddieFiles.makeEddieFiles(expid=framenum,overwrite=True)

            # Make quickred plots/html page
            try:
                if not skip_webpage:
                    qlhtml.qlhtml(mjd)
            except:
                print('qlhtml exception')
                traceback.print_exc()

            return coefstr
        else:
            print('Not running quickred on exptype = ',exptype)

    except:
        print('do_quickred exception')
        traceback.print_exc()
        return None


# def main(in_queue,reply_queue):
#     """Main loop for APOGEE Quicklook thread"""

#     threadName = 'Quicklook'

#     # Get apRaw directory
#     if config['apogee_mountain'].get('raw_dir') is not None:
#         rawdir = config['apogee_mountain'].get('raw_dir')
#     else:
#         rawdir = '/data/apogee/raw/'
#     if rawdir.endswith('/') is False: rawdir+='/'

#     plugfile = None
#     dither_named = '?'

#     while True:
#         try:
#             args = in_queue.get(block=True)
#             # Get the command
#             if type(args) is tuple:
#                 msg = args[0]
#             else:
#                 msg = args
#             msg = msg.upper()

#             print('quicklookThread args: ',args)
#             #args = ('UTR',38110011,10)

#             # Go through the command options
#             if msg == 'PING':
#                 # Respond
#                 reply_queue.put('PONG')

#             elif msg == 'EXIT':
#                 print('Exiting thread %s' % threadName)
#                 reply_queue.put('Exiting thread %s' % threadName)
#                 return

#             elif msg == 'PLUGMAPINFO':
#                 cmd, plate, fscan_mjd, fscan_id, plugfile = args 

#             elif msg == 'CONFIGINFO':
#                 cmd, config_id, plugfile = args 

#             elif msg == 'DITHERPOSITION':
#                 cmd, ditherpix, dither_named = args

#             elif msg == 'UTR':
#                 coefstr = do_quicklook(args,plugfile)

#             elif msg == 'UTRDONE':
#                 coefstr = do_quickred(args,plugfile,rawdir,dither_named)

#             elif msg == 'STATUS':
#                 reply_queue.put('%s is alive' % threadName)

#             else:
#                 raise ValueError('Unknown message type %s' % msg)
#         except:
#             print('quicklookThread.main exception')
#             traceback.print_exc()
