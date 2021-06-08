# Much of this code copied from
# https://github.com/sdss/sopActor/blob/main/python/sopActor/apogeeThread.py


import Queue
import threading

from twisted.internet import defer, reactor

import sopActor
import sopActor.myGlobals as myGlobals
from opscore.utility.qstr import qstr
from sopActor import Msg, tback
from . import apquick


def twistedSleep(secs):
    d = defer.deferred()
    reactor.callLater(secs, d.callback, None)
    return d


def checkFailure(cmd, replyQueue, cmdVar, failmsg, finish=True):
    """
    Test whether cmdVar has failed, and if so issue failmsg as a 'warn' level text.
    Returns True if cmdVar failed, False if not.
    Send a success=True REPLY, if finish is True and we cmdVar didn't fail.
    Always send success=False if it did fail.
    """
    if cmdVar.didFail:
        cmd.error('text=%s' % qstr(failmsg))
        replyQueue.put(Msg.REPLY, cmd=cmd, success=False)
        return True
    else:
        if finish:
            replyQueue.put(Msg.REPLY, cmd=cmd, success=True)
        return False

def getmjd(frame) :
    """ Get chracter MJD from frame number """
    num = (int(frame) - int(frame)%10000 ) / 10000
    return int(num)+55562
    

#...

def writedb(cat,coefstr):
    """ Write quicklook information to the database."""
    pass

def do_getconfig(cmd, configid):
    """ Grab new configuration targeting information."""
    pass

#...

def do_quicklook(cmd, framenum, lastread, hfid=12.2):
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
    
    try:
        # Run quicklook
        frame, spec, cat, coefstr = apquick.runquick(framenum,observatory,lastread,hfid=hfid)

        # Write to file
        mjd = getmjd(framenum)
        outfile = outdir + ('apq-%8d_%03d.fits' % (int(framenum),int(lastread)))        
        if lastread is None:
            outfile = ('apq-%8d.fits' % int(framenum))
        else:
            outfile = ('apq-%8d_%03d.fits' % (int(framenum),int(lastread)))
        apquick.writeresults(outfile, frame, spec, cat, coefstr)
        
        # Write information to the database
        writedb(cat,coefstr)

        return True
        
    except:
        print('do_quicklook exception')
        return False


#...


class ApogeeQuicklookCB(object):

    def __init__(self):
        self.cmd = myGlobals.actorState.actor.bcast
        self.reset()
        myGlobals.actorState.models['apogee'].keyVarDict['utrReadState'].addCallback(
            self.listenToReads, callNow=True)

    def shutdown(self):
        # Setting doRaise=False since we don't care if the callback function
        # has ceased to exist when the thread exits (which is the only time this is called).
        myGlobals.actorState.models['apogee'].keyVarDict['utrReadState'].removeCallback(
            self.listenToReads, doRaise=False)

    def listenToReads(self, key):
        try:
            state = key[1]
            n = key[2]
        except:
            state = 'gack'
            n = 42

        if not self.cmd.isAlive():
            self.cmd = myGlobals.actorState.actor.bcast
        self.cmd.diag('text="utrReadState=%s,%s count=%s trigger=%s"' % (state, n, self.count,
                                                                         self.triggerCount))

        if self.triggerCount < 0:
            return
        if str(state) != 'Reading':
            return

        self.count += 1

        try:
            #if not self.cmd.isAlive():
            #    self.cmd = myGlobals.actorState.actor.bcast
            self.cmd.diag('text="utrReadState2=%s,%s count=%s trigger=%s"' % (state, n, self.count,
                                                                              self.triggerCount))

            if self.count == self.triggerCount:
                self.reset()
                # time.sleep(1)
                self.cb()
        except Exception, e:
            self.cmd.warn('text="failed to call callback: %s"' % (e))
            tback('cb', e)

    def reset(self):
        self.count = 0
        self.triggerCount = -1

    def waitForNthRead(self, cmd, n, q, cb=None):
        self.reset()
        self.cmd = cmd
        self.triggerCount = n
        self.q = q

        self.cb = cb if cb else self.flashLamps


def main(actor, queues):
    """Main loop for APOGEE Quicklook thread"""

    threadName = 'apogeeQuicklook'
    actorState = myGlobals.actorState
    timeout = actorState.timeout

    # Set up readout callback object:

    while True:
        try:
            msg = actorState.queues[sopActor.APOGEE].get(timeout=timeout)

            if msg.type == Msg.EXIT:
                if msg.cmd:
                    msg.cmd.inform(
                        "text=\"Exiting thread %s\"" % (threading.current_thread().name))
                return
            
            elif msg.type == Msg.CONFIG:
                cmdVar = do_getconfig(msg.cmd,msg.configid)
                checkFailure(msg.cmd, msg.replyQueue, cmdVar,
                             'Failed to get configuration information for %s.' % (msg.configid))
            
            elif msg.type == Msg.QUICKLOOK:
                cmdVar = do_quicklook(msg.cmd,msg.readid)
                checkFailure(msg.cmd, msg.replyQueue, cmdVar,
                             'Failed to run quicklook on read %s.' % (msg.readid))

            elif msg.type == Msg.STATUS:
                msg.cmd.inform('text="%s thread"' % threadName)
                msg.replyQueue.put(Msg.REPLY, cmd=msg.cmd, success=True)
            else:
                raise ValueError, ('Unknown message type %s' % msg.type)


#-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
        except Queue.Empty:
            actor.bcast.diag('text="%s alive"' % threadName)
        except Exception as e:
            sopActor.handle_bad_exception(actor, e, threadName, msg)
