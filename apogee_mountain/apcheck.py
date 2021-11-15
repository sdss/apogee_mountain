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
from glob import glob
import subprocess
import traceback
import tempfile
import shutil

#from pydl.pydlutils import yanny

def apcheck():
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

  USAGE:
      apcheck,[mjd=mjd|/today],/clobber,/nomd5,/all,/copyplug,/do1m,/loop

     apcheck,/today,/all
       should be run, e.g. by crontab, just before the MJD rollover
     apcheck,/today,/nomd5
       can be run periodically through the night to update HTML logs on the fly. In
       this case, only want to check for bundled files for annotated files that
       have been around for a while (30 minutes), because actor may be in the process
       of bundling more recent files

   INPUT:
      mjd=mjd : works on specified MJD rather than MJD at runtime
      /today  : works on MJD at runtime
      nomd5   : suppress md5sum calculations
      /all    : checks for bundled files for ALL annotated files for the MJD,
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

    """

pro apcheck,mjd=mjd,today=today,clobber=clobber,nomd5=nomd5,all=all,copyplug=copyplug,nolog=nolog,do1m=do1m,loop=loop,force=force,file=file,obs=obs,apred=apred

if n_elements(apred) eq 0 then apred='quickred'
if n_elements(obs) eq 0 then obs='apo'
if obs eq 'apo' then apsetver,vers=apred,telescope='apo25m'
if obs eq 'lco' then apsetver,vers=apred,telescope='lco25m'

# use today's date with /today, or specified date with mjd=
if keyword_set(today) then begin
  get_juldate,jd
  mjd=floor(jd-2400000.5+0.3)
endif else if not keyword_set(mjd) then begin
  print,'You must specify an MJD with MJD= or /today'
  return
endif
cmjd=string(format='(i5.5)',mjd)

# output directory to go to archive
outdir=apogee_filename('R',num=(mjd-55562)*10000,chip='a',/dir)
#if keyword_set(do1m) then outdir='/data/apogee/archive1m/'+cmjd+'/' else $
#outdir='/data/apogee/archive/'+cmjd+'/'
if not file_test(outdir,/dir) then file_mkdir,outdir
openw,1,outdir+cmjd+'.dummy'
close,1

# input directory for annotated frames
icsdir='/data-ics/'+string(format='(i4.4)',mjd-55562)+'/'
if not file_test(icsdir,/dir) and not keyword_set(force) then goto,md5sum

# input directory for annotated frames
rawdir=apogee_filename('Raw',num=(mjd-55562)*10000,read=0,/dir)
#if keyword_set(do1m) then rawdir='/data-ql/data/'+cmjd+'/1m/' else $
#rawdir='/data-ql/data/'+cmjd+'/'
if not file_test(rawdir,/dir) then file_mkdir,rawdir

condition=1
while (condition) do begin
if not keyword_set(loop) then condition=0

# check for complete list of annotated frames
print,'icsdir: ', icsdir
files=file_search(icsdir+'*.fits') 
if files[0] eq '' and not keyword_set(force) then goto,md5sum
file_delete,outdir+cmjd+'.dummy'
openw,1,rawdir+'/missingannotated'
openw,2,outdir+'/'+cmjd+'.missingannotated'
for i=0,n_elements(files)-1 do begin
#print,files[i]
  if not file_test(rawdir+file_basename(files[i])) then begin
    printf,1,files[i]
    printf,2,files[i]
  endif
endfor
close,1
close,2

# find all files with the first read if /all is specified
# find only files older than 30 minutes otherwise
print,'rawdir: ', rawdir
if keyword_set(all) then $
  files=file_search(rawdir+'*-001.fits') $
else if keyword_set(file) then $
  files=file_search(rawdir+'*Raw-'+file+'-001.fits') $
else $
  spawn,'find '+rawdir+' -name \*-001.fits -mmin +30',files

platenames=strarr(n_elements(files))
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
if keyword_set(copyplug) then begin
  plates=platenames[uniq(platenames,sort(platenames))]
  for iplate=0,n_elements(plates)-1 do begin
    pdate=strsplit(file_basename(plates[iplate]),'-',/extract)
    if n_elements(pdate) gt 1 then begin
      date=pdate[1]
      print,'/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par'
      if file_test('/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par') then begin
        file_copy,'/scan/'+date+'/'+'plPlugMapM-'+plates[iplate]+'.par',outdir,/overwrite
        file_chmod,outdir+'plPlugMapM-'+plates[iplate]+'.par',/g_write
      endif
      if file_test ('/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par') then begin
       file_copy,'/data-ql/plugmaps/plPlugMapA-'+plates[iplate]+'.par',outdir,/overwrite
       file_chmod,outdir+'plPlugMapA-'+plates[iplate]+'.par',/g_write
      endif
    endif
  endfor
endif

# move quickred files
reddir='/data/apogee/quickred/'+cmjd+'/'
if keyword_set(all) then spawn,'mv '+outdir+'/ap?D*.fits* '+reddir

# make HTML log using apglist
if not keyword_set(nolog) then begin
  files=file_search(outdir+'*R-a*.apz')
  if file_test('/home/apogee/apcomments/'+cmjd+'.comments') then $
  apglist,files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID','SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX','TCAMMID','TLSDETB'],outname=outdir+cmjd+'.log',mjd=mjd,comfile='/home/apogee/apcomments/'+cmjd+'.comments' $
  else $
  apglist,files,['DATE-OBS','NREAD','EXPTYPE','LAMPQRTZ','LAMPTHAR','LAMPUNE','PLATEID','SECZ','SEEING','OBSCMNT','COMMENT','COLLPIST','COLPITCH','DITHPIX','TCAMMID','TLSDETB'],outname=outdir+cmjd+'.log',mjd=mjd
  spawn,'cp '+outdir+cmjd+'.log.html /home/holtz/apogee_logs/'
  spawn,'cp /home/apogee/apcomments/'+cmjd+'.comments '+outdir
endif

if condition eq 1 then wait,loop
endwhile

# remove any files from failed bundling
files=file_search(outdir+'apzip.*')
if n_elements(files) gt 0 and files[0] ne '' then file_delete,files

# make a checksum of all of the files
md5sum:
if not keyword_set(nomd5) then begin
  file_delete,outdir+cmjd+'.md5sum',/allow_nonexistent
  #spawn,'md5sum '+outdir+'*',result
  spawn,'(cd '+outdir+'# md5sum *)',result
  print,'checksum to ',outdir+cmjd+'.md5sum'
  openw,1,outdir+cmjd+'.md5sum'
  printf,1,result
  close,1
endif
end
pro apglist,input,fields0,outname=outname,stp=stp,mjd=mjd,comfile=comfile

def apglist(inp):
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

    # Not enough inputs
    if n_elements(input) eq 0:
        print,'Syntax - apglist,input,fields,outname=outname,stp=stp,mjd=mjd'
        return


    # Default parameters
    if n_elements(input) eq 0 then input='apR-a-*.fits'

    # Load the files
    LOADINPUT,input,files,count=nfiles,/exist
    if nfiles eq 0:
        print,'No files'
        return

    # Where are we writing
    if n_elements(outname) gt 0:
        openw,unit,outname[0],/get_lun
        openw,htmlunit,outname[0]+'.html',/get_lun
        print,'Writing output to file ',outname[0]
        printf,htmlunit,'<HTML><BODY> <H2><CENTER> APOGEE LOG'
        daycnv,mjd+2400000.5,yy,mm,dd
        date=string(mm)+'/'+strtrim(string(dd),2)+'/'+strtrim(string(yy),2)
        if keyword_set(mjd) then printf,htmlunit,date,'(MJD=',mjd,')'
        printf,htmlunit,'</CENTER></H2><TABLE BORDER=2><TR>'
    else:
        unit = -1    # write to the screen

    # get comments from a comment file if specified
    ncom=0
    if n_elements(comfile) gt 0:
        readcol,comfile,format='(a)',com,delimiter='#'
        ncom=n_elements(com)
        icom=intarr(ncom)
        comment=strarr(ncom)
        scomment=strarr(ncom)
        for i=0,ncom-1:
            catch,error_status
            if error_status ne 0 then i+=1
            reads,com[i],num
            if error_status eq 0:
                icom[i]=abs(num)
                c=strtrim(com[i])
                scomment[i]=strmid(c,0,1)
                comment[i]=strmid(c,strpos(c,' ')+1)
            else:
                i+=1
                catch,/cancel
    if n_elements(fields0) eq 0:
        fields = ['DATE-OBS','NREAD','FILENAME','COMMENT']
    else:
        fields = fields0
    fields = strupcase(strtrim(fields,2))
    nfields = n_elements(fields)
    
    # Base filename lengths
    bases = file_basename(files)
    lenbases = strlen(bases)+2

    # Get the array of format keys and header line
    headline = string('NUM',format='(A-4)')+' '+string('FILENAME',format='(A-'+strtrim(max(lenbases)+2,2)+')')
    fmtarr = strarr(nfields)
    printf,htmlunit,'<TD>FILENAME'
    for j=0,nfields-1:

        # Format statement
        case fields[j] of
        'DATE-OBS': fmt='(A-25)'
        'OBJECT': fmt='(A-10)'
        'NREAD': fmt='(I-6)'
        'NFRAMES': fmt='(I-8)'
        'EXPTIME': fmt='F-10.2)'
        'ORIGNAME': fmt='(A-25)'
        'FILENAME': fmt='(A-20)'   #'(A-25)'
        'FILTER': fmt='(A-10)'
        'FILTER1': fmt='(A-10)'
        'EXPTYPE': fmt='(A-14)'
        'PLATEID': fmt='(A-10)'
        'LAMPQRTZ': fmt='(I-1)'
        'LAMPTHAR': fmt='(I-1)'
        'LAMPUNE': fmt='(I-1)'
        'COMMENT': fmt='(A-60)'
        else: fmt='(A-10)'
        endcase
        fmtarr[j] = fmt

    # Get the number of characters
    fmtlen = strlen(fmt)
    #len = strmid(fmt,2,fmtlen-3)
    len = strmid(fmt,3,fmtlen-4)
    if strpos(fields[j],'LAMP') ge 0 then f=strmid(fields[j],4) else f=fields[j]
    if strpos(f,'DATE-OBS') ge 0 then f='UT' 
    headline += string(f,format='(A-'+strtrim(len,2)+')')
    printf,htmlunit,'<TD>'+f

    headlen = strlen(headline)
    printf,unit,strjoin(replicate('-',headlen))
    #printf,unit,'  '+headline
    printf,unit,headline
    printf,unit,strjoin(replicate('-',headlen))

    oldcomment = ''
    # Loop through the files
    for i=0,nfiles-1:
        file = files[i]
        dum = strsplit(file_basename(file),'.',/extract)
        exten = first_el(dum,/last)
        if exten eq 'apz' then num_exten=1 else num_exten=0

        head = headfits(files[i],exten=num_exten)
        head1 = headfits(files[i],exten=num_exten+1)
        base = file_basename(files[i])

        line = string(i+1,format='(I-4)')+' '+string(base,format='(A-'+strtrim(max(lenbases)+2,2)+')')

        basecomponents=strsplit(base,'-',/extract)
        apid=file_basename(basecomponents[2],'.apz')
        apnum=0L
        reads,apid,apnum
        apnum=apnum mod 1000

  # add pre-exposure comment if provided
  kcom=-1
  if ncom gt 0 then begin
    kcom=where(icom eq apnum)
    for kk=0,n_elements(kcom)-1 do $
    if kcom[kk] ge 0 then if scomment[kcom[kk]] eq '-' then printf,htmlunit,'<TR><TD COLSPAN=',nfields+1,' BGCOLOR=lightyellow>'+comment[kcom[kk]]
  endif

  printf,htmlunit,'<TR><TD>'+apid

  # Loop over the fields/keywords to print out
  for j=0,nfields-1 do begin

    catch,error_status
    if error_status ne 0 then j=j+1
    value = sxpar(head,fields[j],count=count)

    # Get DATE-OBS from first read
    if fields[j] eq 'DATE-OBS' then begin
      value=sxpar(head1,fields[j],count=count)
      comp=strsplit(value,'T',/extract)
      value=comp[1]
    endif

    # get airmass from SECZ, or ARMASS if SECZ doesn't exist
    if fields[j] eq 'SECZ' then begin
      value=sxpar(head1,'ALT',count=count)
      sz=size(value)
      if count gt 0 and (sz[1] eq 4 or sz[1] eq 5) then $
        value=1./cos((90-value)*3.14159/180.) $
      else begin
        value=sxpar(head1,'ARMASS',count=count)
        if count eq 0 then value=''
      endelse
    endif

    if fields[j] eq 'OBSCMNT' then begin
      value=sxpar(head1,fields[j],count=count)
      if value eq oldcomment then value='' else oldcomment=value
    endif

    if count eq 0 then value=''

    # Trim .fits from FILENAME
    if fields[j] eq 'FILENAME' then value=file_basename(value,'.fits')

    # sxpar has problems with the COMMENT keyword
    # because it interprets it like a HISTORY line
    if fields[j] eq 'COMMENT' then begin
      ind_comment = where(strmid(head,0,9) eq 'COMMENT =',count)
      if count gt 0 then begin
        txt = strmid(head[ind_comment],9)
        tmp_head = [head[0:1],'COMMENT1='+txt,'END'+replicate(' ',77)]  # make temporary header
        value = sxpar(tmp_head,'COMMENT1')
      endif else begin
        value = ''
      endelse
      for kk=0,n_elements(kcom)-1 do $
        if kcom[kk] ge 0 then begin
          if scomment[kcom[kk]] ne '+' and scomment[kcom[kk]] ne '-' then $
            value+=comment[kcom[kk]]
      endif
    endif
    if strpos(fields[j],'LAMP') ge 0 then value=fix(value)
    svalue=strtrim(string(value),2)
    line += string(svalue,format=fmtarr[j])
    printf,htmlunit,'<TD>'+svalue
  end

  printf,unit,line
  # add post-exposure comment if provided
  for kk=0,n_elements(kcom)-1 do $
  if kcom[kk] ge 0 then if scomment[kcom[kk]] eq '+' then printf,htmlunit,'<TR><TD COLSPAN=',nfields+1,' BGCOLOR=lightyellow>'+comment[kcom[kk]]


printf,unit,strjoin(replicate('-',headlen))

# Close the file
if n_elements(outname) gt 0 then begin
  close,unit
  free_lun,unit
  printf,htmlunit,'</table></body></html>'
  free_lun,htmlunit
