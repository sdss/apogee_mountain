#!/usr/bin/env python3
'''
This script generates a cleaning .csh file when run on Utah

Detailed Description

@package icsclean
@author deleenm
@version \e \$Revision$
@date \e \$Date$

Usage: icsclean.py date_pattern

date_pattern is a standard glob file pattern of which SJDs you would like to clean

'''

# -----------------------------
# Standard library dependencies
# -----------------------------
import argparse
import glob
import os
import sys

# -------------------
# Third-party imports
# -------------------

# -----------------
# Class Definitions
# -----------------

# --------------------
# Function Definitions
# --------------------
def check_chips(exposure,date_path):
    '''
    Checks that all 3 chips are saved returns True or False and gives warning.
    '''
    success = True
    
    apath = os.path.join(date_path,'apR-a-{}.apz'.format(exposure))
    if not os.path.exists(apath):
        print("{} Does not exist!".format(apath))
        success = False
    
    bpath = os.path.join(date_path,'apR-b-{}.apz'.format(exposure))
    if not os.path.exists(bpath):
        print("{} Does not exist!".format(bpath))
        success = False
    
    cpath = os.path.join(date_path,'apR-c-{}.apz'.format(exposure))
    if not os.path.exists(cpath):
        print("{} Does not exist!".format(cpath))
        success = False
        
    return success


def get_data_dirs(date_pattern,data_path='./',verb=False):
    '''
    Returns a list of date directories based on date_pattern
    '''
    
    path = os.path.join(data_path,date_pattern)
    dir_list = glob.glob(path)
    return dir_list

def get_exposures(file_list):
    '''
    Returns a list of exposure names from a list of apz files
    '''
    
    mylist = file_list[:]
    exposure_list = list()
    
    for file in mylist:
        file = file.replace('.apz',"")
        exposure_list.append(file.split('-')[-1])
    unique_list = list(dict.fromkeys(exposure_list))   
    unique_list.sort()
    
    return unique_list

def get_dayno(date,data_path):
    '''
    Determine the Day number for a given JD
    ''' 
    date = date.replace(data_path,'')
    date = date.replace('/','')
    return(int(date)-55562)


def make_rm_file(exposure_list,date_path):
    '''
    Create a file with appropriate remove statements
    '''
    pass

   
# -------------
# Main Function
# -------------
def qlclean_main(date_pattern,data_path='./data',verb=False):
    dir_list = get_data_dirs(date_pattern,data_path=data_path,verb=verb)
    if len(dir_list) == 0:
        print("No SJD directories found!")
        sys.exit(1)
    
    
    rm_file = open('myclean-ics.csh','w')
    
    for date in dir_list:
        print(date,end="")
        path = os.path.join(date,'*.apz')
        file_list = glob.glob(path)
        
        exposure_list = get_exposures(file_list)
        if(len(exposure_list) == 0):
            print(" WARNING No exposures on this night")
            continue
        
        max_exposure = int(max(exposure_list)[4:])
        
        if max_exposure != len(exposure_list):
            print(" WARNING max exposure number: {} is not equal to number of exposures: {}!".format(
                max_exposure,len(exposure_list)),end="")
        
        dayno = get_dayno(date,data_path)
        
        rm_file.write("echo /data/{}\n".format(dayno))
        for exposure in exposure_list:
            if not check_chips(exposure,date):
                sys.exit(1)
            
            summarypath = '/summary/{}/apRaw-{}.fits'.format(dayno,exposure)
            rm_file.write("rm -f {}\n".format(summarypath))
                
            icspath = '/data/{}/apRaw-{}-???.fits'.format(dayno,exposure)
            rm_file.write("rm -f {}\n".format(icspath))
        #Finish off date print
        print()
        
    rm_file.close()

if __name__ == '__main__':
       #Check to make sure we have 1 argument
    parser = argparse.ArgumentParser(description='Creates cleaning .csh files to clean APOGEE directories in /data-ql')
    parser.add_argument('date_pattern',metavar='PATTERN',help='A file pattern of which directories you would like to clean.')
    parser.add_argument('-d', default='./data',metavar="DATA_PATH",help="Give the path to the final data files.")
    parser.add_argument('-v', action='store_true',help="Increase Verbosity.")

    
#Put this in a dictionary    
    args = vars(parser.parse_args())
    ret = qlclean_main(args['date_pattern'],data_path=args['d'],verb=args['v'],)
    sys.exit(0)
    
##
#@mainpage
 #@copydetails  qlclean
    