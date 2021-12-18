#!/usr/bin/env python3
'''
This script generates a cleaning .csh file which can be used to clean /data/apogee

Detailed Description

@package dataclean
@author deleenm
@version \e \$Revision$
@date \e \$Date$

Usage: dataclean.py date_pattern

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


def get_data_dirs(date_pattern,data_path='./archive/',verb=False):
    '''
    Returns a list of date directories based on date_pattern
    '''
    
    path = os.path.join(data_path,date_pattern)
    dir_list = glob.glob(path)
    dir_list.sort()
    return dir_list


# -------------
# Main Function
# -------------
def dataclean_main(date_pattern,data_path="./archive/",verb=False):
    dir_list = get_data_dirs(date_pattern,data_path=data_path,verb=verb)
    if len(dir_list) == 0:
        print("No SJD directories found!")
        sys.exit(1)
    
    rm_file = open('clean-data.csh','w')

    for dir_path in dir_list:
        date = dir_path.replace(data_path,'')
        print(date,end="")
        
        rm_file.write("echo {}\n".format(date))
        rm_file.write("rm -f ./archive/{}/apR-*\n".format(date))
        #Check with David Nidever on this
        #rm_file.write("rm -f ./utr_cdr/{}/apRaw*\n".format(date))
        #rm_file.write("rm -f ./quickred/{}/ap2D*\n".format(date))

        #Finish off date print
        print()
        
    rm_file.close()

if __name__ == '__main__':
    #Check to make sure we have 1 argument
    parser = argparse.ArgumentParser(description='Creates cleaning .csh files to clean APOGEE directories in /data-ql')
    parser.add_argument('date_pattern',metavar='PATTERN',help='A file pattern of which directories you would like to clean.')
    parser.add_argument('-d', default='./archive/',metavar="DATA_PATH",help="Give the path to the final data files.")
    parser.add_argument('-v', action='store_true',help="Increase Verbosity.")

    
#Put this in a dictionary    
    args = vars(parser.parse_args())
    ret = dataclean_main(args['date_pattern'],data_path=args['d'],verb=args['v'],)
    sys.exit(0)
    
##
#@mainpage
 #@copydetails  dataclean
    