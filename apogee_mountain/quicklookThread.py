
from __future__ import print_function

__authors__ = 'David Nidever <dnidever@montana.edu>'
__version__ = '20210608'  # yyyymmdd


import os
import traceback
from queue import Queue
import threading
from . import apquick
from . import config  # import the loaded config


def getmjd(frame) :
    """ Get chracter MJD from frame number """
    num = (int(frame) - int(frame)%10000 ) / 10000
    return int(num)+55562


def writedb(cat,coefstr):
    """ Write quicklook information to the database."""

    # Write information to quicklook
    print('writing to quicklook table')
    
    # If it's the last read of the exposure, then write
    # to quickred and camera_frame
    if lastread:
        print('writing to quickred and camera_frame tables')

    # use sdssdb package, check peewee part
    
        
def do_getconfig(cmd, configid):
    """ Grab new configuration targeting information."""
    pass


def do_quicklook(args):
    """ Run APOGEE quicklook on a new read."""
    # run apquick.py

    # runquick Parameters
    # framenum : string
    #          The APOGEE frame number of the exposure to process.
    # observatory : string
    #            The observatory.  Either "apo" or "lco".
    # lastread : int or string
    #          The number for the last read to use.
    # hfid : float, optional
    #      The fiducial Hmag.  The default is 12.2.
    #
    # runquick Returns
    # frame : Frame object
    #       The extracted 2D image and noise model.
    # spec : SpecFrame object
    #      The extracted spectra and errors with the sky subtracted.
    # cat : numpy structured array
    #     The catalog of information on each fiber including the S/N.
    # coefstr : numpy structured array
    #        Information on the fit of log(S/N) vs. Hmag and the
    #        S/N at the fiducial Hmag.

    # "observatory" is needed for sdss_path, but I think this has been changed for certain file types

    observatory = 'apo'
    
    cmd, framenum, lastread = args
    hfid = 12.2
    
    try:
        # Run quicklook
        frame, spec, cat, coefstr = apquick.runquick(framenum,observatory,lastread,hfid=hfid)

        # Write to file
        mjd = getmjd(framenum)
        # Get directory from the configuration settings
        if config['apogee_mountain'].get('quickred_dir') is not None:
            outdir = config['apogee_mountain'].get('quickred_dir')
        else:
            outdir = '/data/apogee/quickred/'
        if outdir.endswith('/') is False: outdir+='/'
        outdir += str(mjd)   # add MJD
        outfile = outdir + ('apq-%8d_%03d.fits' % (int(framenum),int(lastread)))        
        if lastread is None:
            outfile = ('apq-%8d.fits' % int(framenum))
        else:
            outfile = ('apq-%8d_%03d.fits' % (int(framenum),int(lastread)))
        apquick.writeresults(outfile, frame, spec, cat, coefstr)
        
        # Write information to the database
        writedb(cat,coefstr)

        return coefstr
        
    except:
        print('do_quicklook exception')
        traceback.print_exc()
        return None



def main(in_queue,reply_queue):
    """Main loop for APOGEE Quicklook thread"""

    threadName = 'Quicklook'

    import pdb; pdb.set_trace()
    
    while True:
        try:
            #args = in_queue.get(block=True)
            ## Get the command
            #if type(args) is tuple:
            #    msg = args[0]
            #else:
            #    msg = args

            args = ('UTR',38110011,10)

            # Go through the command options
            if msg == 'PING':
                # Respond
                reply_queue.put('PONG')
                
            elif msg == 'EXIT':
                print('Exiting thread %s' % threadName)
                reply_queue.put('Exiting thread %s' % threadName)
                return
            
            elif msg == 'CONFIG':
                success = do_getconfig(args)
                #checkFailure(msg.cmd, msg.replyQueue, cmdVar,
                #             'Failed to get configuration information for %s.' % (msg.configid))

            elif msg == 'DITHERPOSITION':
                pass
                
            elif msg == 'UTR':
                coefstr = do_quicklook(args)
                # Send SNR back to apogeeql
                if coefstr is not None:
                    reply_queue.put(('utrData',coefstr['framenum'][0],coefstr['read'][0],
                                     coefstr['hmag_fid'][0],coefstr['snr_fid'][0]))

            elif msg == 'UTRDONE':
                coefstr = do_quickred(args)
                # Send SNR back to apogeeql
                if coefstr is not None:
                    reply_queue.put(('utrData',coefstr['framenum'][0],coefstr['read'][0],
                                     coefstr['hmag_fid'][0],coefstr['snr_fid'][0]))

            elif msg == 'STATUS':
                reply_queue.put('%s is alive' % threadName)
            else:
                raise ValueError('Unknown message type %s' % msg)
        except:
            print('quicklookThread.main exception')
            traceback.print_exc()
