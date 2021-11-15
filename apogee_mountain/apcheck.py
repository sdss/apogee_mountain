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
        apglist,files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
                       'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX','TCAMMID','TLSDETB'],
                      outname=outdir+str(mjd)+'.log',mjd=mjd,comfile='/home/apogee/apcomments/'+str(mjd)+'.comments'
    else:
        apglist,files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
                       'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX',
                       'TCAMMID','TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd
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
    openw,1,outdir+cmjd+'.dummy'
    close,1

    # Input directory for annotated frames
    icsdir = '/data-ics/%04d/' % mjd2day(mjd)
    if os.path.exists(icsdir)==False and force==False:
        mkmd5sum(mjd,outdir)

    # Input directory for annotated frames
    rawdir = load('Raw',num=mjd2day(mjd)*10000,read=0,/dir)
    if os.path.exists(rawdir)==False:
        os.mkdir(rawdir)

    condition=1
    while (condition) do begin
    if not keyword_set(loop) then condition=0

    # check for complete list of annotated frames
    print('icsdir: ', icsdir)
    files = glob(icsdir+'*.fits')
    if len(files)==0 and force==False:
        mkmd5sum(mjd,outdir)

    file_delete,outdir+cmjd+'.dummy'
    openw,1,rawdir+'/missingannotated'
    openw,2,outdir+'/'+cmjd+'.missingannotated'
    for i=0,n_elements(files)-1 do begin
    if not file_test(rawdir+file_basename(files[i])) then begin
    printf,1,files[i]
    printf,2,files[i]
    endif
    endfor
    close,1
    close,2

    # find all files with the first read if /all is specified
    # find only files older than 30 minutes otherwise
    print('rawdir: ', rawdir)
    if doall:
        files = glob(rawdir+'*-001.fits')
    elif file is not None:
        file = glob(rawdir+'*Raw-'+file+'-001.fits')
    else:
        # capture output
        files = subprocess.run(['find',rawdir,'-name','\*-001.fits','-mmin','+30'])
        #spawn,'find '+rawdir+' -name \*-001.fits -mmin +30',files

    platenames = strarr(n_elements(files))
    openw,1,rawdir+'/missingbundled'
    openw,2,outdir+'/'+cmjd+'.missingbundled'
    for i=0,n_elements(files)-1 do begin
    if files[i] ne '' then begin
    # parse out filenumber
    name=file_basename(files[i])
    words=strsplit(name,'-',/extract)
    filenumber=words[1]
    # if .apz file exists, assume all is already done OK (unless /clobber specified)
    # otherwise, run quickred
    outfiles=apogee_filename('R',num=filenumber,chip=['a','b','c'])
    if file_test(outfiles[0]) eq 0 or $
    file_test(outfiles[1]) eq 0 or $
    file_test(outfiles[2]) eq 0 or $
    keyword_set(clobber) then begin
    printf,1,file_basename(files[i])
    printf,2,file_basename(files[i])
    if not file_test(outdir,/dir) then file_mkdir,outdir
    APQBUNDLE,filenumber,indir=rawdir,outdir=outdir,error=bundle_error,/clobber
    #cubefiles = outdir+'apR-'+['a','b','c']+'-'+filenumber+'.fits'
    cubefiles = outdir+file_basename(outfiles,'.apz')+'.fits'
    apzip,cubefiles
    FILE_DELETE,cubefiles,/verbose,/allow
    endif else print,' done ',outfiles

    # get header for PLATE id of this file
    if file_test(outfiles[2]) then begin
    head=headfits(outfiles[2],exten=1)
    #platelist[i]=sxpar(head,'PLATEID')
    platenames[i]=sxpar(head,'NAME')
    endif
    endif
    endfor
    close,1
    close,2

    spawn,'df /data-ics /data-ql /data',dfdata
    openw,1,rawdir+'/df'
    #openw,2,outdir+'/'+cmjd+'.df'
    printf,1,dfdata
    #printf,2,dfdata
    close,1
    #close,2

    # with /copyplug, copy over the plates used on this night
    if keyword_set(copyplug):
        plates=platenames[uniq(platenames,sort(platenames))]
        for iplate=0,n_elements(plates)-1:
            pdate=strsplit(file_basename(plates[iplate]),'-',/extract)
            if n_elements(pdate) gt 1:
                date=pdate[1]
                print,'/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par'
                if file_test('/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par'):
                    file_copy,'/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par',outdir,/overwrite
                    file_chmod,outdir+'plPlugMapM-'+plates[iplate]+'.par',/g_write
                if file_test ('/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par'):
                    file_copy,'/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par',outdir,/overwrite
                    file_chmod,outdir+'plPlugMapA-'+plates[iplate]+'.par',/g_write

    # move quickred files
    reddir='/data/apogee/quickred/'+cmjd+'/'
    if keyword_set(all) then spawn,'mv '+outdir+'/ap?D*.fits* '+reddir

    # make HTML log using apglist
    if not keyword_set(nolog):
        mkhtml()


    if condition eq 1 then wait,loop
    endwhile

    # remove any files from failed bundling
    files=file_search(outdir+'apzip.*')
    if n_elements(files) gt 0 and files[0] ne '' then file_delete,files




def apglist(inp=None,fields=['DATE-OBS','NREAD','FILENAME','COMMENT'],o
            utname=None,mjd=None,comfile=None):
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

    apglist,'apR-a*.apz'
    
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
        icom = intarr(ncom)
        comment = strarr(ncom)
        scomment = strarr(ncom)
        for i in range(ncom):
            catch,error_status
            if error_status ne 0 then i+=1
            reads,com[i],num
            if error_status eq 0:
                icom[i] = abs(num)
                c = strtrim(com[i])
                scomment[i] = strmid(c,0,1)
                comment[i] = strmid(c,strpos(c,' ')+1)
            else:
                i += 1
                catch,/cancel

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
    for j in range(nfields):
        if fields[j] in fmtdict.keys():
            fmt = fmtdict[fields[j]]
        else:
            fmt = '%-10s'
        # Get the number of characters
        fmtlen = len(fmt)
        flen = fmt[3:fmtlen-3]
        if fields[j].find('LAMP']>-1:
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

        head  = fits.getheader(files[i],num_exten)
        head1  = fits.getheader(files[i],num_exten+1)        
        base = os.path.basename(files[i])

        line = ('%4d' % i+1) + ' '+
        line = string(i+1,format='(I-4)')+' '+string(base,format='(A-'+strtrim(max(lenbases)+2,2)+')')

        basecomponents = base.split('-')
        
        apid=file_basename(basecomponents[2],'.apz')
        apnum = 0
        reads,apid,apnum
        apnum = apnum % 1000

  # Add pre-exposure comment if provided
  kcom = -1
  if ncom>0:
    kcom, = np.where(icom==apnum)
    for kk in range(len(kcom)):
        if kcom[kk]>=0:
            if scomment[kcom[kk]]=='-':
                printf,htmlunit,'<TR><TD COLSPAN=',nfields+1,' BGCOLOR=lightyellow>'+comment[kcom[kk]]
  printf,htmlunit,'<TR><TD>'+apid

  # Loop over the fields/keywords to print out
  for j in range(nfields):
    catch,error_status
    if error_status ne 0 then j=j+1
    value = sxpar(head,fields[j],count=count)

    # Get DATE-OBS from first read
    if fields[j]=='DATE-OBS':
      value = sxpar(head1,fields[j],count=count)
      comp = strsplit(value,'T',/extract)
      value = comp[1]

    # Get airmass from SECZ, or ARMASS if SECZ doesn't exist
    if fields[j]=='SECZ':
      value = sxpar(head1,'ALT',count=count)
      sz = size(value)
      if count gt 0 and (sz[1] eq 4 or sz[1] eq 5) then $
        value = 1./cos((90-value)*3.14159/180.) $
      else:
        value = sxpar(head1,'ARMASS',count=count)
        if count eq 0 then value=''

    if fields[j]=='OBSCMNT':
        value=sxpar(head1,fields[j],count=count)
      if value==oldcommene:
          value = ''
      else:
        oldcomment = value

    if count==0:
        value=''

    # Trim .fits from FILENAME
    if fields[j]=='FILENAME':
        value = os.path.basename(value,'.fits')

    # sxpar has problems with the COMMENT keyword
    # because it interprets it like a HISTORY line
    if fields[j]=='COMMENT':
        ind_comment = where(strmid(head,0,9) eq 'COMMENT =',count)
        if count>0:
            txt = strmid(head[ind_comment],9)
            tmp_head = [head[0:1],'COMMENT1='+txt,'END'+replicate(' ',77)]  # make temporary header
            value = sxpar(tmp_head,'COMMENT1')
        else:
            value = ''
        for kk in range(len(kcom)):
            if kcom[kk]>=0:
                if scomment[kcom[kk]] != '+' and scomment[kcom[kk]] != '-':
                    value += comment[kcom[kk]]
    if strpos(fields[j],'LAMP') ge 0 then value=fix(value)
    svalue = strtrim(string(value),2)
    line += string(svalue,format=fmtarr[j])
    printf,htmlunit,'<TD>'+svalue

  printf,unit,line
  # Add post-exposure comment if provided
  for kk in range(len(kcom)):
      if kcom[kk]>=0:
          if scomment[kcom[kk]] == '+':
              printf,htmlunit,'<TR><TD COLSPAN=',nfields+1,' BGCOLOR=lightyellow>'+comment[kcom[kk]]


    printf,unit,strjoin(replicate('-',headlen))

# Close the file
if n_elements(outname) gt 0 then begin
  close,unit
  free_lun,unit
  printf,htmlunit,'</table></body></html>'
  free_lun,htmlunit
