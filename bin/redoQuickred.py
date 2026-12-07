#!/usr/bin/env python
from argparse import ArgumentParser
import glob
from astropy.io import fits

from sdssdb.peewee.sdss5db.opsdb import Exposure
from apogee_mountain.quicklookThread import do_quickred


def pk_from_expno(expno):
    exp = Exposure.get(Exposure.exposure_no == expno)
    return int(exp.pk), int(exp.configuration_id)

class dummyActor(object):
    def __init__(self):
        pass
    
    def write(self, *args, **kwargs):
        print(args, kwargs)

dummy = dummyActor()
rawdir = '/data/apogee/raw/'
plugdir = '/home/sdss5/software/sdsscore/main/apo/summary_files/'


def redoOne(mjd5, expno):
    frameid = expno

    exp_pk, configid = pk_from_expno(expno)

    firstfile = rawdir+'%d/%sRaw-%s-001.fits' % (mjd5,'ap',frameid)
    head = fits.getheader(firstfile)
    dithpix = head.get('DITHPIX')
    if dithpix > 13.2:
        namedDitherPos = 'B'
    else:
        namedDitherPos = 'A'

    configsgrp = '{:0>3d}XXX/'.format(int(configid) // 1000)
    configgrp = '{:0>4d}XX'.format(int(configid) // 100)
    summary_file = plugdir+'/'+configsgrp+configgrp+'/confSummary-'+str(configid)+'.par'

    print(f"Running quickred for expno={expno}, mjd5={mjd5}, exp_pk={exp_pk}, namedDitherPos={namedDitherPos}")

    args = ('UTRDONE', dummy, frameid, mjd5, exp_pk)
    do_quickred(args, summary_file, rawdir, namedDitherPos, skip_webpage=False)


def redoNight(mjd5):
    files = glob.glob(rawdir+'%d/apRaw-*.fits' % (mjd5))
    expnos = []
    for file in files:
        expno = int(file.split('-')[1])
        if expno not in expnos:
            expnos.append(expno)
    for expno in expnos:
        try:
            redoOne(mjd5, expno)
        except Exception as e:
            print(f"Error processing expno={expno}: {e}")


if __name__ == "__main__":
    parser = ArgumentParser(description='Redo apogeeql and load DB')
    parser.add_argument('--exp', type=int, default=None, help='exposure no')
    parser.add_argument('--mjd', type=int, required=True, help='mjd')
    args = parser.parse_args()

    mjd5 = args.mjd
    if args.exp is not None:
        redoOne(mjd5, args.exp)
    else:
        redoNight(mjd5)
