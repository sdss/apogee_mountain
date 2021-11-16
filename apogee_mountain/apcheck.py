#!/usr/bin/env python

"""APCHECK.PY - Check APOGEE nightly output files """

from __future__ import print_function

__authors__ = 'Jon Holtzman, David Nidever <dnidever@montana.edu>'
#__version__ = '20180922'  # yyyymmdd

import os
import numpy as np
import warnings
import time
from astropy.io import fits
from astropy.table import Table, Column
from astropy.time import Time
from glob import glob as glb
import subprocess
import traceback
import tempfile
import shutil
from . import apqbundle
from . import apzip

#from pydl.pydlutils import yanny

# Size, number of elements
def size(a=None):
    """Returns the number of elements"""
    if a is None: return 0
    return np.array(a,ndmin=1).size

def first_el(lst):
    """ Return the first element"""
    if lst is None: return None
    if size(lst)>1: return lst[0]
    if (size(lst)==1) & (type(lst) is list): return lst[0]
    if (size(lst)==1) & (type(lst) is np.ndarray): return lst.item(0)
    return lst

def last_el(lst):
    """ Return the last element"""
    if lst is None: return None
    if size(lst)>1: return lst[-1]
    if (size(lst)==1) & (type(lst) is list): return lst[-1]
    if (size(lst)==1) & (type(lst) is np.ndarray): return lst.item(-1)
    return lst

def getmjd5(dateobs):
    """ Convert a DATE-OBS string to 5-digit MJD number."""
    t = Time(dateobs)
    mjd = t.mjd
    # The Julian day starts at NOON, while MJD starts at midnight
    # For SDSS MJD we add 0.3 days
    mjd += 0.3
    # Truncate for MJD5 number
    mjd5 = int(mjd)
    return mjd5

def frame2mjd(frame) :
    """ Get MJD from frame number """
    num = (frame - frame%10000 ) / 10000
    return int(num)+55562

def mjd2day(mjd):
    """ Calculate day number from MJD."""
    return (mjd-55562)

def readlines(filename,comment=None):
    """ Read in a file."""
    f = open(filename,'r')
    lines = f.readlines()
    f.close()
    # Strip newlines off
    lines = [l.rstrip('\n') for l in lines]
    if comment is not None:
        out = [l for l in lines if l[0]!=comment]
    return out

def writelines(filename,lines):
    """ Write lines to a file."""
    out = [o+'\n' if o.endswith('\n')==False else o for o in lines]  # must end in newline
    f = open(filename,'w')
    f.writelines(out)
    f.close()
    
def loadinput(inp):
    """
    PURPOSE:
    This program can be used to load command-line inputs.
    The input can be:
    (1) an array list of files, i.e. ['one.txt','two.txt']
    (2) a globbed list, i.e. "*.txt"
    (3) a comma separated list, i.e.  'one.txt,two.txt'
    (4) the name of a file that contains a list, i.e. "list.txt"
       This can NOT be used in combination with any of the other three options.

    INPUTS:
      input    The input list.  There are three possibilities
               (1) an array list of files
               (2) a globbed list, i.e. "*.txt"
               (3) a comma separated list, i.e.  'one.txt,two.txt'
               (4) the name of a file that contains a list, i.e. "@list.txt"
                 This can NOT be used in combination with any of the other three options.
      =comment Comment string to use when loading a list file. By default
                comment='#'
      /exist   Files must exist

    OUTPUTS:
      list     The list of files
      =count   The number of elements in list

    USAGE:
    list = loadinput('*.fits')

    By D.Nidever   April 2007

    """

    if type(inp) is not list:
        inp = [inp]

    # Check if this is a file I should read in
    if inp[0][0]=='@':
        fil = inp[0][1:]
        out = readlines(fil,comment='#')
    else:
        # Break up comma-delimited list        
        lst = []
        for l in inp:
            if l.find(','):
                l = l.split(',')
                lst += l
            else:
                lst.append(l)
        # Glob
        out = []
        for l in lst:
            if l.find('*')>-1 or l.find('?')>-1:
                gl = glob(l)
                if len(gl)>0:
                    out += gl
            else:
                out.append(l)

    # Files must exist
    if exist:
        out = [o for o in out if os.path.exists(o)]
    return out
    

def mkmjd5sum(mjd,outdir):
    # make a checksum of all of the files
    outfile = outdir+str(mjd)+'.md5sum'
    if os.path.exists(outfile):
        os.remove(outfile)
    origdir = os.path.abspath('.')
    os.chdir(outdir)
    out = subprocess.run(['md5sum','*'],capture_output=True)
    print('checksum to '+outfile)
    writelines(outfile,out)
    os.chdir(origdir)   # go back to original directory

def mkhtml(mjd,outdir):
    # make HTML log using apglist
    files = glob(outdir+'*R-a*.apz')

    if os.path.exists('/home/apogee/apcomments/'+str(mjd)+'.comments'):
        apglist(files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
                       'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX','TCAMMID',
                       'TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd,comfile='/home/apogee/apcomments/'+str(mjd)+'.comments')
    else:
        apglist(files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
                       'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX',
                       'TCAMMID','TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd)
    shutil.copy(outdir+str(mjd)+'.log.html','/home/holtz/apogee_logs/')
    shutil.copy('/home/apogee/apcomments/'+cmjd+'.comments '+outdir)
    #spawn,'cp '+outdir+cmjd+'.log.html /home/holtz/apogee_logs/'
    #spawn,'cp /home/apogee/apcomments/'+cmjd+'.comments '+outdir

    
def apcheck(mjd=None,today=None,clobber=True,nomd5=False,doall=False,copyplug=False,nolog=False,
            do1m=False,loop=False,force=False,file=None,obs='apo',apred='quickred'):
    """
     script to be run daily before transfer to SAS to:
      1. check to see if each data-ics frame has a corresponding annotated frame#
         log missing frames in missingannotated file
      2. insure that all annotated files have a corresponding compressed bundled file in
         the archive directory, and if not, attempt the bundling# log missing
         frames in missingbundled file
      3. copy the plugmap files to the archive directory, if desired
           (NOT NEEDED SINCE ACTOR IS DOING THIS NOW)
      4. make the HTML logs using image header information and user comments
           from the apcomments/MJD5.comment file
      5. do a checksum of all files in the archive directory to make .md5sum file

    INPUT:
      mjd=mjd : works on specified MJD rather than MJD at runtime
      /today  : works on MJD at runtime
      nomd5   : suppress md5sum calculations
      /doall    : checks for bundled files for ALL annotated files for the MJD,
                not just for ones more than 30 minutes old
      /clobber : force rebundling even if compressed bundled file exists
      /nolog : suppress log file creation
      /copyplug : copies plugmaps (if available) for all plates listed in
                 NAME card of any FITS header from the night
      /do1m   : works on 1m directories
      /loop   : goes into infinite loop checking for files


    OUTPUT:
      creates compressed bundled files in archive directory if they are missing
      creates MJD5.md5sum file in archive directory

    USAGE:
      apcheck,[mjd=mjd|/today],/clobber,/nomd5,/doall,/copyplug,/do1m,/loop

     apcheck,/today,/doall
       should be run, e.g. by crontab, just before the MJD rollover
     apcheck,/today,/nomd5
       can be run periodically through the night to update HTML logs on the fly. In
       this case, only want to check for bundled files for annotated files that
       have been around for a while (30 minutes), because actor may be in the process
       of bundling more recent files

    """

    #if obs eq 'apo' then apsetver,vers=apred,telescope='apo25m'
    #if obs eq 'lco' then apsetver,vers=apred,telescope='lco25m'

    telescope = obs+'25m'
    load = apload.ApLoad(apred=apred,telescope=telescope)
    
    # Use today's date with today, or specified date with mjd=
    if today:
        mjd = getmjd5()
    else:
        if mjd is None:
            raise ValueError('You must specify an MJD with MJD= or /today')
    cmjd = '%5d' % mjd

    # Output directory to go to archive
    outdir = load('R',num=mjd2day(mjd)*10000,chip='a')
    if os.path.exists(outdir)==False:
        os.mkdir(outdir)
    writelines(str(mjd)+'.dummy','')

    # Input directory for annotated frames
    icsdir = '/data-ics/%04d/' % mjd2day(mjd)
    if os.path.exists(icsdir)==False and force==False:
        mkmd5sum(mjd,outdir)

    # Input directory for annotated frames
    rawdir = load('Raw',num=mjd2day(mjd)*10000,read=0)  #/dir
    if os.path.exists(rawdir)==False:
        os.mkdir(rawdir)

    condition = 1
    while (condition):
        if loop==False: condition=0

        # check for complete list of annotated frames
        print('icsdir: ', icsdir)
        files = glob(icsdir+'*.fits')
        if len(files)==0 and force==False:
            mkmd5sum(mjd,outdir)
            return

        os.remove(outdir+str(mjd)+'.dummy')
        fraw = open(rawdir+'/missingannotated','w')
        fanot = open(outdir+'/'+str(mjd)+'.missingannotated','w')
        #openw,1,rawdir+'/missingannotated'
        #openw,2,outdir+'/'+cmjd+'.missingannotated'
        for i in range(len(files)):
            if os.path.exists(rawdir+os.path.basename(files[i]))==False:
                fraw.write(files[i])
                fanot.write(files[i])                
        fraw.close()
        fanot.close()

        # find all files with the first read if /all is specified
        # find only files older than 30 minutes otherwise
        print('rawdir: ', rawdir)
        if doall:
            files = glob(rawdir+'*-001.fits')
        elif fil is not None:
            files = glob(rawdir+'*Raw-'+fil+'-001.fits')
        else:
            # capture output
            files = subprocess.run(['find',rawdir,'-name','\*-001.fits','-mmin','+30'],capture_output=True)
            #spawn,'find '+rawdir+' -name \*-001.fits -mmin +30',files

        platenames = strarr(n_elements(files))
        fmiss1 = open(rawdir+'/missingbundled','w')
        fmiss2 = open(outdir+'/'+str(mjd)+'.missingbundled','w')
        #openw,1,rawdir+'/missingbundled'
        #openw,2,outdir+'/'+cmjd+'.missingbundled'
        for i in range(len(files)):
            if files[i]=='':
                # parse out filenumber
                name = os.path.basename(files[i])
                words = name.split('-')
                filenumber = words[1]
                # if .apz file exists, assume all is already done OK (unless /clobber specified)
                # otherwise, run quickred
                outfiles = load('R',num=filenumber,chip=['a','b','c'])
                #outfiles = apogee_filename('R',num=filenumber,chip=['a','b','c'])
                ex = [os.path.exists(o) for o in outfiles]
                if np.sum(ex) != 3 or clobber:
                    fmiss1.write(os.path.basename(files[i]))
                    fmiss2.write(os.path.basename(files[i]))                    
                if os.path.exists(outdir)==False:
                    os.mkdir(outdir)
                cubefiles = apqbundle.bundle(filenumber,indir=rawdir,outdir=outdir,compress=True,clobber=True)
                #APQBUNDLE,filenumber,indir=rawdir,outdir=outdir,error=bundle_error,/clobber
                #cubefiles = outdir+os.path.basename(outfiles).replace('.apz','.fits')
                #cubefiles = outdir+file_basename(outfiles,'.apz')+'.fits'
                #apzip.apzip(cubefiles)
                ##apzip,cubefiles
                #for c in cubfiles:
                #    if os.path.exists(c): os.remove(c)
                #FILE_DELETE,cubefiles,/verbose,/allow
            else:
                print(' done ',outfiles)


        # Get header for PLATE id of this file
        if os.path.exists(outfiles[2]):
            head = fits.getheader(outfiles[2],1)
            platenames[i] = head['NAME']
            #platenames[i]=sxpar(head,'NAME')
        endif
        endif
        endfor
        fmiss1.close()
        fmiss2.close()

        dfdata = subprocess.run(['df','/data-ics','/data-ql','/data'],capture_output=True)
        #spawn,'df /data-ics /data-ql /data',dfdata
        writelines(rawdir+'/df',dfdata)

        # With copyplug, copy over the plates used on this night
        if copyplug:
            plates = platenames[uniq(platenames,sort(platenames))]
            for iplate in range(len(plates)):
                pdate = os.path.basename(plates[iplate]).split('-')
                if len(pdate)>1:
                    date = pdate[1]
                    print('/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par')
                    if os.path.exists('/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par'):
                        shutil.copyfile('/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par',outdir)
                        os.chmod(outdir+'plPlugMapM-'+plates[iplate]+'.par',0o664)
                        #file_copy,'/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par',outdir,/overwrite
                        #file_chmod,outdir+'plPlugMapM-'+plates[iplate]+'.par',/g_write
                    if os.path.exists('/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par'):
                        shutil.copyfile('/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par',outdir)
                        os.chmod(outdir+'plPlugMapA-'+plates[iplate]+'.par',0o664)
                        #file_copy,'/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par',outdir,/overwrite
                        #file_chmod,outdir+'plPlugMapA-'+plates[iplate]+'.par',/g_write

        # Move quickred files
        reddir = '/data/apogee/quickred/'+str(mjd)+'/'
        if doall:
            shutil.movefile(outdir+'/ap?D*.fits*',reddir)
        #if keyword_set(all) then spawn,'mv '+outdir+'/ap?D*.fits* '+reddir
        
        # make HTML log using apglist
        if not keyword_set(nolog):
            mkhtml()


        if condition==1:
            time.sleep(loop)

    # Remove any files from failed bundling
    files = glob(outdir+'apzip.*')
    if len(files)>0 and files[0]!='':
        for f in files:
            os.remove(f)

            
def apglist(inp=None,fields=['DATE-OBS','NREAD','FILENAME','COMMENT'],
            outname=None,mjd=None,comfile=None):
    """

    This program lists important header parameters for APOGEE data

    Parameters
    ----------
    input     An input list of files to print information for.
               (e.g. apR-a-*.fits).
    fields    An array of fields to print.  The default is
               ['DATE-OBS','NREAD','OBJECT','FILENAME','COMMENT']
    =outname  Write the output to this file
    =mjd      Specify the MJD date for a header
    /stp      Stop at the end of the program.

    Returns
    -------
    The outputs are printed to the screen

    Example
    -------

    apglist('apR-a*.apz')
    
    By D.Nidever February 2011

    """

    # Default parameters
    if inp is None:
        inp = 'apR-a-*.fits'

    # Load the files
    files = loadinput(inp,exist=True)
    nfiles = len(files)
    if nfiles==0:
        print('No files')
        return

    # Where are we writing
    if outname is not None:
        f = open(outname[0],'w')
        fhtml = open(outname[0]+'.html')
        print('Writing output to file ',outname[0])
        fhtml.write('<HTML><BODY> <H2><CENTER> APOGEE LOG')
        daycnv,mjd+2400000.5,yy,mm,dd
        date = str(mm)+'/'+str(dd).strip()+'/'+str(yy).strip()
        if mjd is not None:
            fhtml.write(date,'(MJD='+str(mjd)+')')
        fhtml.write('</CENTER></H2><TABLE BORDER=2><TR>')

    # Get comments from a comment file if specified
    ncom = 0
    if comfile is not None:
        com = readlines(comfile)
        ncom = len(com)
        #readcol,comfile,format='(a)',com,delimiter='#'
        icom = np.zeros(ncom,int)
        comment = np.zeros(ncom,(np.str,100))
        scomment = np.zeros(ncom,(np.str,100))        
        for i in range(ncom):
            first = com[i].split()[0]
            try:
                num = int(first)
                icom[i] = np.abs(num)
                cc = com[i].strip()
                scomment[i] = cc[0]
                comment[i] = cc[cc.find(' ')+1]
            except:
                pass
                
    fields = [f.strip().upper() for f in fields]
    nfields = len(fields)
    
    # Base filename lengths
    bases = [os.path.basename(f) for f in files]
    lenbases = [len(b)+2 for b in bases]

    # Get the array of format keys and header line
    headline = string('NUM',format='(A-4)')+' '+string('FILENAME',format='(A-'+strtrim(max(lenbases)+2,2)+')')
    fhtml.write('<TD>FILENAME')
    fmtdict = {'DATE-OBS':'%-25s', 'OBJECT':'%-10s', 'NREAD':'%-6d', 'NFRAMES':'%-8d',
               'EXPTIME':'%-10.2f','ORIGNAME':'%-25s','FILENAME':'%-20s','FILTER':'%-10s',
               'FILTER1':'%-10s','EXPTYPE':'%-14s','PLATEID':'%-10s','LAMPQRTZ':'%-1d',
               'LAMPTHAR':'%-1d','LAMPUNE':'%-1d','COMMENT':'%-60s'}
    fmtarr = []
    for j in range(nfields):
        if fields[j] in fmtdict.keys():
            fmt = fmtdict[fields[j]]
        else:
            fmt = '%-10s'
        fmtarr.append(fmt)
        # Get the number of characters
        fmtlen = len(fmt)
        flen = fmt[3:fmtlen-3]
        if fields[j].find('LAMP')>-1:
            fline = fields[j][4:]
        else:
            fline = fields[j]
        if fline.find('DATE-OBS')>-1:
            fline = 'UT'
        headline += 'A-'+str(flen) % fline
        #headline += string(fline,format='(A-'+strtrim(len,2)+')')
        fhtml.write('<TD>'+fline)
        
    headlen = len(headline)
    f.write(headlen*'-')
    f.write(headline)
    f.write(headlen*'-')

    oldcomment = ''
    # Loop through the files
    for i in range(nfiles):
        fil = files[i]
        exten = os.path.basename(fil).split('.')[-1]
        if exten=='apz':
            num_exten = 1
        else:
            num_exten = 0

        head = fits.getheader(files[i],num_exten)
        head1 = fits.getheader(files[i],num_exten+1)        
        base = os.path.basename(files[i])
        line = ('%-4d %-'+str(np.max(np.array(lenbases))+2)+'s' % (i+1,base))
        #line = string(i+1,format='(I-4)')+' '+string(base,format='(A-'+strtrim(max(lenbases)+2,2)+')')
        basecomponents = base.split('-')
        apid = os.path.basename(basecomponents[2])
        if apid.endswith('.apz'):  # trim off .apz extension
            apid = apid[:-4]
        apnum = apid.astype(int)
        apnum = apnum % 1000

    # Add pre-exposure comment if provided
    kcom = -1
    if ncom>0:
        kcom, = np.where(icom==apnum)
        for kk in range(len(kcom)):
            if kcom[kk]>=0:
                if scomment[kcom[kk]]=='-':
                    fhtml.write('<TR><TD COLSPAN='+str(nfields+1)+' BGCOLOR=lightyellow>'+str(comment[kcom[kk]]))
    fhtml.write('<TR><TD>'+str(apid))

    # Loop over the fields/keywords to print out
    for j in range(nfields):
        value = head.get(fields[j])

        # Get DATE-OBS from first read
        if fields[j]=='DATE-OBS':
            value = head1.get(fields[j])
            comp = value.split('T')
            value = comp[1]
        # Get airmass from SECZ, or ARMASS if SECZ doesn't exist
        elif fields[j]=='SECZ':
            value = head1.get('ALT')
            sz = np.size(value)
            if value is not None and (sz==4 or sz==5):
                value = 1./np.cos((90-value)*3.14159/180.)
            else:
                value = head1.get('ARMASS')
                if value is None:
                    value = ''
        elif fields[j]=='OBSCMNT':
            value = head1.get(fields[j])
            if value==oldcomment:
                value = ''
            else:
                oldcomment = value

        if value is None:
            value = ''

        # Trim .fits from FILENAME
        if fields[j]=='FILENAME':
            value = os.path.basename(value)
            if value.endswith('.fits'):
                value = value[:-5]

        # sxpar has problems with the COMMENT keyword
        # because it interprets it like a HISTORY line
        if fields[j]=='COMMENT':
            ind_comment, = np.where(shead[0:9]=='COMMENT =')
            if len(ind_comment):
                txt = head[ind_comment[0]:9]
                #txt = strmid(head[ind_comment],9)
                tmp_head = [head[0:1],'COMMENT1='+txt,'END'+replicate(' ',77)]  # make temporary header
                value = sxpar(tmp_head,'COMMENT1')
            else:
                value = ''
            for kk in range(len(kcom)):
                if kcom[kk]>=0:
                    if scomment[kcom[kk]] != '+' and scomment[kcom[kk]] != '-':
                        value += comment[kcom[kk]]
        if fields[j].find('LAMP')>-1:
            value = int(value)
        svalue = str(value).strip()
        line += fmtarr[j] % svalue
        fhtml.write('<TD>'+svalue)

    f.write(line)
    # Add post-exposure comment if provided
    for kk in range(len(kcom)):
        if kcom[kk]>=0:
            if scomment[kcom[kk]] == '+':
                fhtml.write('<TR><TD COLSPAN='+str(nfields+1)+' BGCOLOR=lightyellow>'+str(comment[kcom[kk]]))
    f.write(headlen*'-')

    # Close the file
    if outname is not None:
        f.close()
        fhtml.write('</table></body></html>')
        fhtml.close()
