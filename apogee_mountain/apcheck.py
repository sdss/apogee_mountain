#!/usr/bin/env python

"""APCHECK.PY - Check APOGEE nightly output files """

__authors__ = 'Jon Holtzman, David Nidever <dnidever@montana.edu>'
#__version__ = '20180922'  # yyyymmdd

import os
import numpy as np
import warnings
import time
from astropy.io import fits
from astropy.table import Table, Column
from astropy.time import Time
from glob import glob
import subprocess
import traceback
import tempfile
import shutil
from . import apqbundle, apzip, apquick, makeEddieFiles, qlhtml, thumbnail

observatory = os.getenv("OBSERVATORY")
if observatory == "APO":
    prefix = 'ap'
else:
    prefix = 'as'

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

def getmjd5(dateobs=None):
    """ Convert a DATE-OBS string to 5-digit MJD number."""
    if dateobs is not None:
        t = Time(dateobs)
    else:
        t = Time.now()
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
    lines = [l.decode() for l in lines]
    out = [o+'\n' if o.endswith('\n')==False else o for o in lines]  # must end in newline
    f = open(filename,'w')
    f.writelines(out)
    f.close()
    
def loadinput(inp,exist=False):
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
    print('Making '+outfile)
    if os.path.exists(outfile):
        os.remove(outfile)
    origdir = os.path.abspath('.')
    os.chdir(outdir)
    out = subprocess.check_output('md5sum *',shell=True)
    out = out.split(b'\n')
    if out[-1]==b'':   # trim extra space
        out = out[0:-1]
    print('checksum to '+outfile)
    writelines(outfile,out)
    os.chdir(origdir)   # go back to original directory

def mkhtml(mjd,outdir):
    # make HTML log using apglist
    files = glob(outdir+'*R-a*.apz')

    #if os.path.exists('/home/apogee/apcomments/'+str(mjd)+'.comments'):
    #    apglist(files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
    #                   'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX','TCAMMID',
    #                   'TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd,comfile='/home/apogee/apcomments/'+str(mjd)+'.comments')
    #    shutil.copy('/home/apogee/apcomments/'+cmjd+'.comments '+outdir)
    #else:
    # SDSS-V FPS era
    if mjd>=59556:
        apglist(files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','CONFIGID',
                       'DESIGNID','FIELDID','SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX',
                       'TCAMMID','TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd)
    else:
        apglist(files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID',
                       'SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX',
                       'TCAMMID','TLSDETB'],outname=outdir+str(mjd)+'.log',mjd=mjd)

    shutil.copy(outdir+str(mjd)+'.log.html','/home/sdss5/apogee_logs/')

    
def apcheck(mjd=None,today=False,clobber=False,nomd5=False,doall=False,copyplug=False,nolog=False,
            loop=False,force=False,fil=None,obs='apo',apred='quickred'):
    """
      Script to be run daily before transfer to SAS to:
      1. check to see if each data-ics frame has a corresponding annotated frame;
         log missing frames in missingannotated file
      2. insure that all annotated files have a corresponding compressed bundled file in
         the archive directory, and if not, attempt the bundling; log missing
         frames in missingbundled file
      3. copy the plugmap files to the archive directory, if desired
           (NOT NEEDED SINCE ACTOR IS DOING THIS NOW)
      4. make the HTML logs using image header information and user comments
           from the apcomments/MJD5.comment file
      5. do a checksum of all files in the archive directory to make .md5sum file

    Parameters
    ----------
      mjd : int, optional
         Works on specified MJD rather than MJD at runtime
      today : boolean, optional
         Works on MJD at runtime.  Default is False.
      clobber : boolean, optional
         Force rebundling even if compressed bundled file exists.  Default is False.
      nomd5 : boolean, optional
         Suppress md5sum calculations.
      doall : boolean, optional
         Checks for bundled files for ALL annotated files for the MJD,
           not just for ones more than 30 minutes old
      copyplug : boolean, optional
         Copies plugmaps (if available) for all plates listed in
           NAME card of any FITS header from the night.  Default is False.
      nolog : boolean, optional
         Suppress log file creation.  Default is False
      loop : boolean, optional
         Goes into infinite loop checking for files.  Default is False.
      force : boolean, optional
         Force the creation of md5sum files even when there are no files.
      obs : str, optional
         Observatory ('apo' or 'lco').  Default is 'apo'.
      apred : str, optional
         The reduction version.  Default is "quickred".

    Returns
    -------
      creates compressed bundled files in archive directory if they are missing
      creates MJD5.md5sum file in archive directory

    Examples
    --------
      apcheck([mjd=mjd|,today=True],clobber=True,nomd5=True,doall=True,loop=True)

      apcheck(today=True,doall=True)
        should be run, e.g. by crontab, just before the MJD rollover
      apcheck(today=True,nomd5=True)
        can be run periodically through the night to update HTML logs on the fly. In
        this case, only want to check for bundled files for annotated files that
        have been around for a while (30 minutes), because actor may be in the process
        of bundling more recent files

    """
    telescope = obs+'25m'
    
    # Use today's date with today, or specified date with mjd=
    if today:
        mjd = getmjd5()
    else:
        if mjd is None:
            raise ValueError('You must specify an MJD with MJD= or today')
        if type(mjd) is str:
            mjd = int(mjd)
    cmjd = '%5d' % mjd

    print('Running apcheck on MJD=%d' % mjd)

    # Output directory to go to archive
    archive_dir = os.environ['APQLARCHIVE_DIR']
    if archive_dir.endswith('/')==False: archive_dir+='/'
    outdir = archive_dir+('%d/' % mjd)
    #outdir = load('R',num=mjd2day(mjd)*10000,chip='a')
    if os.path.exists(outdir)==False:
        os.mkdir(outdir)
    writelines(outdir+str(mjd)+'.dummy','')

    # Input directory for annotated frames
    icsdir = '/data-ics/%04d/' % mjd2day(mjd)
    if os.path.exists(icsdir)==False and force==False and nomd5==False:
        mkmjd5sum(mjd,outdir)
        return

    # Input directory for annotated frames
    data_dir = os.environ['APQLDATA_DIR']
    if data_dir.endswith('/')==False: data_dir+='/'
    rawdir = data_dir+('%d/' % mjd)
    #rawdir = load('Raw',num=mjd2day(mjd)*10000,read=0)  #/dir
    if os.path.exists(rawdir)==False:
        os.mkdir(rawdir)

    condition = 1
    while (condition):
        if loop==False: condition=0

        # Check for complete list of annotated frames
        print('icsdir: ', icsdir)
        files = glob(icsdir+'*.fits')
        if len(files)==0 and force==False and nomd5==False:
            # Make minimal html file
            if nolog==False:
                mkhtml(mjd,outdir)
            mkmjd5sum(mjd,outdir)
            return

        if os.path.exists(outdir+str(mjd)+'.dummy'):
            os.remove(outdir+str(mjd)+'.dummy')
        fraw = open(rawdir+'missingannotated','w')
        fanot = open(outdir+str(mjd)+'.missingannotated','w')
        for i in range(len(files)):
            if os.path.exists(rawdir+os.path.basename(files[i]))==False:
                fraw.write(files[i])
                fanot.write(files[i])                
        fraw.close()
        fanot.close()

        # Find all files with the first read if doall is specified
        # find only files older than 30 minutes otherwise
        print('rawdir: ', rawdir)
        if doall:
            files = glob(rawdir+'*-001.fits')
        elif fil is not None:
            files = glob(rawdir+'*Raw-'+fil+'-001.fits')
        else:
            # capture output
            files = str(subprocess.check_output(['find '+rawdir+' -name \*-001.fits -mmin +30'],shell=True))
            files = files.split('\n')
        nfiles = len(files)

        platenames = np.zeros(nfiles,(np.str_,100))
        fmiss1 = open(rawdir+'missingbundled','w')
        fmiss2 = open(outdir+str(mjd)+'.missingbundled','w')
        chips = ['a','b','c']
        outfiles = []
        for i in range(nfiles):
            if files[i]!='':
                # parse out filenumber
                name = os.path.basename(files[i])
                words = name.split('-')
                filenumber = words[1]
                # if .apz file exists, assume all is already done OK (unless /clobber specified)
                # otherwise, run quickred
                outfiles = [outdir+prefix+'R-'+c+'-'+filenumber+'.apz' for c in chips]
                ex = [os.path.exists(o) for o in outfiles]
                if np.sum(ex) != 3 or clobber:
                    fmiss1.write(os.path.basename(files[i]))
                    fmiss2.write(os.path.basename(files[i]))                    
                    cubefiles = apqbundle.bundle(filenumber,indir=rawdir,outdir=outdir,compress=True,clobber=True)
                else:
                    print(' done ',outfiles)
                # Run apquick if necessary
                quickfile = '/data/apogee/quickred/'+str(mjd)+'/apq-%8d.fits' % int(filenumber)
                if os.path.exists(quickfile) is False:
                    try:
                        frame, spec, cat, coefstr = apquick.runquick(filenumber,ncol=2048)                    
                        apquick.writeresults(quickfile, frame, spec, cat, coefstr)
                        makeEddieFiles.makeEddieFiles(expid=filenumber,overwrite=True)
                        thumbnail.thumbnail(int(filenumber), ext='png')
                        qlhtml.qlhtml(mjd)

                    except:
                        print('Problem in apquick')
                        traceback.print_exc()

            # Get header for PLATE id of this file
            if len(outfiles)==3:
                if os.path.exists(outfiles[2]):
                    head = fits.getheader(outfiles[2],1)
                    platenames[i] = head.get('NAME')
                    #platenames[i]=sxpar(head,'NAME')
        fmiss1.close()
        fmiss2.close()

        dfdata = subprocess.check_output(['df','/data-ics','/data'],shell=False)
        dfdata = dfdata.split(b'\n')
        writelines(rawdir+'df',dfdata)

        # With copyplug, copy over the plates used on this night
        if copyplug:
            plates = np.unique(platenames)
            plates = plates[plates!='']
            for iplate in range(len(plates)):
                pdate = os.path.basename(plates[iplate]).split('-')
                if len(pdate)>1:
                    date = pdate[1]
                    # /scan not mounted on sdss5-mwm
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
        #reddir = '/data/apogee/quickred/'+str(mjd)+'/'
        #if doall:
        #    redfiles = glob(reddir+'ap*')
        #    shutil.movefile(outdir+'/ap?D*.fits*',reddir)
        #if keyword_set(all) then spawn,'mv '+outdir+'/ap?D*.fits* '+reddir
        
        # Make HTML log using apglist
        if nolog==False:
            mkhtml(mjd,outdir)

        if condition==1:
            time.sleep(1)

    # Remove any files from failed bundling
    badfiles = glob(outdir+'apzip.*')
    if len(badfiles)>0:
        for f in badfiles:
            os.remove(f)

    # Make a checksum of all of the files
    if nomd5==False:
        mkmjd5sum(mjd,outdir)

            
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
        inp = prefix+'R-a-*.fits'

    # Load the files
    files = loadinput(inp,exist=True)
    nfiles = len(files)
    if nfiles==0:
        print('No files')
        # Write minimal html file
        if outname is not None:
            fhtml = open(outname+'.html','w')
            print('Writing output to file ',outname)
            fhtml.write('<HTML><BODY> <H2><CENTER> APOGEE LOG\n')
            if mjd is not None:
                tm = Time(mjd+2400000.5,format='jd')
                date = tm.datetime.strftime('%Y/%m/%d')
                fhtml.write(date+' (MJD='+str(mjd)+')\n')
            fhtml.write('</CENTER></H2>\n')
            fhtml.write('<p>\n')
            fhtml.write('<H2>NO EXPOSURES</H2>\n')
            fhtml.write('</body></html>\n')
            fhtml.close()
        return
    
    # Sort the files
    files = list(np.sort(files))

    # Where are we writing
    if outname is not None:
        ff = open(outname,'w')
        fhtml = open(outname+'.html','w')
        print('Writing output to file ',outname)
        fhtml.write('<HTML><BODY> <H2><CENTER> APOGEE LOG\n')
        if mjd is not None:
            tm = Time(mjd+2400000.5,format='jd')
            date = tm.datetime.strftime('%Y/%m/%d')
            fhtml.write(date+' (MJD='+str(mjd)+')\n')
        fhtml.write('</CENTER></H2><TABLE BORDER=2><TR>\n')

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
    fmt1 = '%-4s %-'+str(np.max(np.array(lenbases))+2)+'s'
    headline = fmt1 % ('NUM','FILENAME')
    if outname is not None:
        fhtml.write('<TH>FILENAME</TH>\n')
    fmtdict = {'DATE-OBS':'%-25s', 'OBJECT':'%-10s', 'NREAD':'%-6d', 'NFRAMES':'%-8d',
               'EXPTIME':'%-10.2f','ORIGNAME':'%-25s','FILENAME':'%-20s','FILTER':'%-10s',
               'FILTER1':'%-10s','EXPTYPE':'%-14s','PLATEID':'%-10s','LAMPQRTZ':'%-1d',
               'LAMPTHAR':'%-1d','LAMPUNE':'%-1d','SECZ':'%-10.7f','COMMENT':'%-60s'}
    fmtarr = []
    for j in range(nfields):
        if fields[j] in fmtdict.keys():
            fmt = fmtdict[fields[j]]
        else:
            fmt = '%-10s'
        fmtarr.append(fmt)
        # Get the number of characters
        fmtlen = len(fmt)
        if fmt.find('.')>-1:
            flen = int(fmt[2:fmt.find('.')])
        else:
            flen = int(fmt[2:fmtlen-1])
        if fields[j].find('LAMP')>-1:
            fline = fields[j][4:]
        else:
            fline = fields[j]
        if fields[j]=='CONFIGID':
            fline = 'CONFIG'
        if fields[j]=='DESIGNID':
            fline = 'DESIGN'
        if fields[j]=='FIELDID':
            fline = 'FIELD'
        if fline.find('DATE-OBS')>-1:
            fline = 'UT'
        if len(fline)>flen:
            fmt1 = '%-.'+str(flen)+'s'
        else:
            fmt1 = '%-'+str(flen)+'s'
        headline += fmt1 % fline
        if outname is not None:
            fhtml.write('<TH>'+fline+'</TH>\n')

    headlen = len(headline)
    if outname is not None:
        ff.write(headlen*'-'+'\n')
        ff.write(headline+'\n')
        ff.write(headlen*'-'+'\n')
    else:
        print(headlen*'-')
        print(headline)
        print(headlen*'-')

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
        fmt1 = '%-4d %-'+str(np.max(np.array(lenbases))+2)+'s'
        line = fmt1 % (i+1,base)
        basecomponents = base.split('-')
        apid = os.path.basename(basecomponents[2])
        if apid.endswith('.apz'):  # trim off .apz extension
            apid = apid[:-4]
        apnum = np.array(apid).astype(int)
        apnum = apnum % 1000

        # Add pre-exposure comment if provided
        kcom = []
        if outname is not None:
            if ncom>0:
                kcom, = np.where(icom==apnum)
                for kk in range(len(kcom)):
                    if kcom[kk]>=0:
                        if scomment[kcom[kk]]=='-':
                            fhtml.write('<TR><TD COLSPAN='+str(nfields+1)+' BGCOLOR=lightyellow>'+str(comment[kcom[kk]])+'\n')
            fhtml.write('<TR><TD>'+str(apid)+'</TD>\n')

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
                if value is not None and type(value) is float or type(value) is int:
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

            if fields[j]=='COMMENT':
                value = head.get('COMMENT')
                if value is None:
                    value = ''
                for kk in range(len(kcom)):
                    if kcom[kk]>=0:
                        if scomment[kcom[kk]] != '+' and scomment[kcom[kk]] != '-':
                            value += comment[kcom[kk]]
            if fields[j].find('LAMP')>-1:
                try:
                    value = int(value)
                except:
                    pass
            svalue = str(value).strip()
            try:
                if fmtarr[j].find('d')>-1:
                    svalue = int(svalue)
                elif fmtarr[j].find('f')>-1:
                    svalue = float(svalue)
                sout = fmtarr[j] % svalue
            except:
                sout = svalue
            line += sout
            if outname is not None:
                fhtml.write('<TD>'+sout+'</TD>\n')

        if outname is not None:
            ff.write(line+'\n')
        else:
            print(line)
        # Add post-exposure comment if provided
        if outname is not None:
            for kk in range(len(kcom)):
                if kcom[kk]>=0:
                    if scomment[kcom[kk]] == '+':
                        fhtml.write('<TR><TD COLSPAN='+str(nfields+1)+' BGCOLOR=lightyellow>'+str(comment[kcom[kk]])+'\n')

    ff.write(headlen*'-'+'\n')

    # Close the file
    if outname is not None:
        ff.close()
        fhtml.write('</table></body></html>\n')
        fhtml.close()
