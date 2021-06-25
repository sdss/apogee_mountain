
from __future__ import print_function

__authors__ = 'David Nidever <dnidever@montana.edu>'
__version__ = '20210608'  # yyyymmdd


import os
import traceback
import threading
from astropy.io import fits
from . import apquick
from . import config  # import the loaded config

from peewee import (Model, PostgresqlDatabase, FloatField,
                    IntegerField, TextField, AutoField)
from playhouse.postgres_ext import ArrayField


database = PostgresqlDatabase('sdss5db', user='sdss', host='10.25.1.130')
database.connect()

class Quicklook(Model):

    pk = AutoField()
    exposure_pk = IntegerField()
    snr_standard = FloatField()
    logsnr_hmag_coef = ArrayField(field_class=FloatField)
    readnum = IntegerField()
    exptype = TextField()
    hmag_standard = FloatField()
    snr_standard_scale = FloatField()
    snr_predict = FloatField()
    logsnr_hmag_coef_all = ArrayField(field_class=FloatField)
    zeropt = FloatField()

    class Meta:
        database = database
        schema = 'opsdb'
        table_name = 'quicklook'


class Quickred(Model):

    pk = AutoField()
    exposure_pk = IntegerField()
    snr_standard = FloatField()
    logsnr_hmag_coef = ArrayField(field_class=FloatField)
    dither_pixpos = FloatField()
    snr_source = TextField()
    hmag_standard = FloatField()
    snr_standard_scale = FloatField()
    snr_predict = FloatField()
    logsnr_hmag_coef_all = ArrayField(field_class=FloatField)
    zeropt = FloatField()

    class Meta:
        database = database
        schema = 'opsdb'
        table_name = 'quickred'


def getmjd(frame):
    """ Get chracter MJD from frame number """
    num = (int(frame) - int(frame) % 10000 ) / 10000
    return int(num)+55562


def writedb(cat,coefstr,exposure_pk,tablename):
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
                             zeropt=coefstr['zeronorm'][0])
        except:
            print('write quicklook exception')
            traceback.print_exc()

    elif tablename == 'quickred':
        try:
            # pk | exposure_pk | snr_standard | logsnr_hmag_coef | dither_pixpos | snr_source | hmag_standard | snr_standard_scale | logsnr_hmag_coef_all | zeropt
            Quickred.create(snr_standard=coefstr['snr_fid'][0],
                            logsnr_hmag_coef=coefstr['logsnr_hmag_coef'][0],
                            exposure_pk=exposure_pk,
                            readnum=coefstr['read'][0],
                            exptype=coefstr['exptype'][0],
                            dither_pixpos=coefstr['ditherpos'][0],
                            snr_source='quicklook',
                            hmag_standard=coefstr['hmag_fid'][0],
                            snr_standard_scale=coefstr['snr_fid_scale'][0],
                            logsnr_hmag_coef_all=coefstr['logsnr_hmag_coef_all'][0],
                            zeropt=coefstr['zeronorm'][0])
        except:
            print('write quickred exception')
            traceback.print_exc()

    else:
        print(tablename+' not supported')


def do_getconfig(cmd, configid):
    """ Grab new configuration targeting information."""
    pass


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
    cmd, filename, exposure_pk, readnum, numReadsCommanded = args
    basename = os.path.basename(filename)
    mjd5 = os.path.basename(os.path.dirname(filename))
    basesubs = basename.split('-')
    framenum = basesubs[1]
    readnum2 = basesubs[2]

    hfid = 11.0   # fiducial magnitude

    try:
        # Run quicklook
        frame, spec, cat, coefstr = apquick.runquick(framenum,lastread=readnum,hfid=hfid,plugfile=plugfile)
        # Write information to the database, only for OBJECT exposures
        head = fits.getheader(filename)
        exptype = head.get('EXPTYPE')
        if exptype == 'OBJECT':
            writedb(cat,coefstr,exposure_pk,'quicklook')
        return coefstr
    except:
        print('do_quicklook exception')
        traceback.print_exc()
        return None


def do_quickred(args,plugfile):
    """ Run APOGEE quicklook on completed exposure"""
    # run apquick.py

    # message is UTRDONE, framenum, mjd5, exposure_pk
    cmd, framenum, mjd5, exposure_pk = args

    hfid = 11.0  # fiducial magnitude

    try:
        # Run quicklook
        frame, spec, cat, coefstr = apquick.runquick(framenum,hfid=hfid,plugfile=plugfile)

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
            writedb(cat,coefstr,exposure_pk,'quickred')
        return coefstr
    except:
        print('do_quickred exception')
        traceback.print_exc()
        return None


def main(in_queue,reply_queue):
    """Main loop for APOGEE Quicklook thread"""

    threadName = 'Quicklook'

    # Get apRaw directory
    if config['apogee_mountain'].get('raw_dir') is not None:
        rawdir = config['apogee_mountain'].get('raw_dir')
    else:
        rawdir = '/data/apogee/raw/'
    if rawdir.endswith('/') is False: rawdir+='/'

    plugfile = None

    while True:
        try:
            args = in_queue.get(block=True)
            # Get the command
            if type(args) is tuple:
                msg = args[0]
            else:
                msg = args
            msg = msg.upper()

            print('quicklookThread args: ',args)
            #args = ('UTR',38110011,10)

            # Go through the command options
            if msg == 'PING':
                # Respond
                reply_queue.put('PONG')

            elif msg == 'EXIT':
                print('Exiting thread %s' % threadName)
                reply_queue.put('Exiting thread %s' % threadName)
                return

            elif msg == 'PLUGMAPINFO':
                cmd, plate, fscan_mjd, fscan_id, plugfile = args 

            elif msg == 'CONFIG':
                success = do_getconfig(args)
                #checkFailure(msg.cmd, msg.replyQueue, cmdVar,
                #             'Failed to get configuration information for %s.' % (msg.configid))

            elif msg == 'DITHERPOSITION':
                cmd, ditherpix, ditherpos = args

            elif msg == 'UTR':
                cmd, filename, exposure_pk, readnum, numReadsCommanded = args
                head = fits.getheader(filename)
                exptype = head.get('EXPTYPE')
                # Only run quicklook on these exposure types
                if exptype in ['OBJECT','QUARTZFLAT','DOMEFLAT','ARCLAMP','ASDAF']:
                    # Run quicklook on every 6th read
                    if readnum % 6 ==0:
                        print('Running apquick')
                        coefstr = do_quicklook(args,plugfile)
                        # Send SNR back to apogeeql
                        if coefstr is not None:
                            reply_queue.put(('utrData',coefstr['framenum'][0],coefstr['read'][0],
                                             coefstr['hmag_fid'][0],coefstr['snr_fid'][0]))
                    else:
                        print('Skipping apquick for read %d.  Waiting for next 6th read.' % readnum)
                else:
                    print('Not running quicklook on exptype = ',exptype)

            elif msg == 'UTRDONE':
                cmd, framenum, mjd5, exposure_pk = args
                firstfile = rawdir+'%d/apRaw-%s-001.fits' % (mjd5,framenum)
                head = fits.getheader(firstfile)
                exptype = head.get('EXPTYPE')
                # Only run quicklook on these exposure types
                if exptype in ['OBJECT','QUARTZFLAT','DOMEFLAT','ARCLAMP','ASDAF']:
                    coefstr = do_quickred(args,plugfile)
                    # Send SNR back to apogeeql
                    if coefstr is not None:
                        reply_queue.put(('utrData',coefstr['framenum'][0],coefstr['read'][0],
                                         coefstr['hmag_fid'][0],coefstr['snr_fid'][0]))
                else:
                    print('Not running quicklook on exptype = ',exptype)

            elif msg == 'STATUS':
                reply_queue.put('%s is alive' % threadName)

            else:
                raise ValueError('Unknown message type %s' % msg)
        except:
            print('quicklookThread.main exception')
            traceback.print_exc()
