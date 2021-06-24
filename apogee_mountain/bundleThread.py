# Much of this code copied from
# https://github.com/sdss/sopActor/blob/main/python/sopActor/apogeeThread.py

from __future__ import print_function

__authors__ = 'David Nidever <dnidever@montana.edu>'
__version__ = '20210608'  # yyyymmdd


import os
import traceback
import Queue
import threading
from . import apqbundle

def do_bundle(args):
    """ Bundle a new exposure."""
    # run apbundle.py on this exposure
    # start it in a "no wait" job
    cmd, framenum, mjd5, exposure_pk = args
    try:
        bundle_files = apqbundle.bundle(framenum,indir=None,outdir=None,compress=True,clobber=True,outfiles=None)
        return True
    except:
        print('do_bundle exception')
        traceback.print_exc()
        return False

def main(in_queue,reply_queue):
    """Main loop for APOGEE Bundle thread"""

    threadName = 'Bundle'

    # Set up readout callback object:

    while True:
        try:
            args = in_queue.get(block=True)
            if type(args) is tuple:
                msg = args[0]
            else:
                msg = args

            print('bundleThread args: ',args)

            if msg == 'PING':
                # Respond
                reply_queue.put('PONG')
                
            elif msg == 'EXIT':
                print('Exiting thread %s' % threadName)
                reply_queue.put('Exiting thread %s' % threadName)
                return
            
            elif msg == 'BUNDLE':
                success = do_bundle(args)

            elif msg == 'STATUS':
                reply_queue.put('%s is alive' % threadName)
            else:
                raise ValueError('Unknown message type %s' % msg)
        except:
            print('bundleThread.main exception')
            traceback.print_exc()
