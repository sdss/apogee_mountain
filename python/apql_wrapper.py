# Much of this code copied from
# https://github.com/sdss/sopActor/blob/main/python/sopActor/apogeeThread.py


import Queue
import threading

from twisted.internet import defer, reactor

import sopActor
import sopActor.myGlobals as myGlobals
from opscore.utility.qstr import qstr
from sopActor import Msg, tback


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


#...

def do_getconfig(cmd, configid):
    """ Grab new configuration targeting information."""
    pass

#...

def do_quicklook(cmd, readid):
    """ Run APOGEE quicklook on a new read."""
    # run apquick.py
    # stuff information into the database
    pass

def do_bundle(cmd, expid):
    """ Bundle a new exposure."""
    # run apbundle.py on this exposure
    # start it in a "no wait" job
    pass


#def do_dither(cmd, actorState, dither):
#    """Move the APOGEE dither position."""
#    timeLim = 30.0  # seconds
#    cmdVar = actorState.actor.cmdr.call(
#        actor='apogee',
#        forUserCmd=cmd,
#        cmdStr=('dither namedpos=%s' % dither),
#        keyVars=[],
#        timeLim=timeLim)
#    return cmdVar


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

    #def turnOffLamps(self):
    #    self.cmd.diag('text="calling ff_lamp.off"')
    #    replyQueue = sopActor.Queue('apogeeFlasher')
    #    myGlobals.actorState.queues[sopActor.FF_LAMP].put(
    #        Msg.LAMP_ON, cmd=self.cmd, on=False, replyQueue=replyQueue)
    #    self.cmd.diag('text="called ff_lamp.off"')

    #def flashLamps(self):
    #    time2flash = 4.0  # seconds
    #
    #    replyQueue = sopActor.Queue('apogeeFlasher')
    #    self.cmd.diag('text="calling ff_lamp.on"')
    #    # NOTE: calling with noWait, so we don't wait for the mcp to respond.
    #    # This prevents the problem where one lamp doesn't turn on within 4 seconds.
    #    myGlobals.actorState.queues[sopActor.FF_LAMP].put(
    #        Msg.LAMP_ON, cmd=self.cmd, on=True, replyQueue=replyQueue, noWait=True)
    #
    #    self.cmd.diag('text="called ff_lamp.on"')
    #    self.cmd.diag('text="pausing..."')
    #    reactor.callLater(time2flash, self.turnOffLamps)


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

            elif msg.type == Msg.BUNDLE:
                cmdVar = do_bundle(msg.cmd,msg.expid)
                checkFailure(msg.cmd, msg.replyQueue, cmdVar,
                             'Failed to bundle exposure %s.' % (msg.expid))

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
