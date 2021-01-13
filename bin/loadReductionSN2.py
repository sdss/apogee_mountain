#!/usr/bin/env python

#Program: loadReductionSN.py
#Author: Adam Burton

#Description:
""" A script that fills the reduction table of apogeeqldb with signal to noises from a text file.
    Theses are reduction signal to noises.

    If exposure object doesn't already exist in platedb, the script will create it, along with a 
    corresponding observation.

    Requires that you first setup the sdss_python_module product, and after that just run it
    as a python script and enter the file name when prompted. The only thing you will need to change
    is the "dir" variable in the script that contains the path to the text file that you need to load.

    At the end of the program it will ask you if all of the data looks correct and can be committed to
    the database. y for yes, n for no and it will either send the info to the database or rollback the
    changes and the database will remain unchanged.

    python loadReductionSN.py
"""

#import statements
#----------------
import sys
import socket
import numpy as np
from astropy.io import ascii

from sqlalchemy import *
'''
try:
    from hooloovookit.numpy_adaptors import *
except:
    print("Problem loading hooloovookit, did you 'setup' the product?"
    sys.exit(0)
'''


# Determine Location [LCO/APO]
if socket.getfqdn("sdss-gateway").endswith("lco.cl"):
# LCO
    from sdss.internal.database.connections.LCODatabaseAdminLocalConnection import db
else:
    from sdss.internal.database.connections.APODatabaseAdminLocalConnection import db

print("Importing PlateDB Model Classes...")
from sdss.internal.database.apo.platedb.ModelClasses import *

print("Importing ApogeeQLDB Model Classes...")
from sdss.internal.database.apo.apogeeqldb.ModelClasses import *
print("\n")

try:
    from sdss.apogee.addExposure import addExposure
except:
    print("Problem loading addExposure, did you 'setup' the product?")
    sys.exit(0)

#Loading Function
#----------------
def loadSNObjects():

    #Directory where file will reside
    dir = "./"
    print("!!! Directory specified is " + dir)
    print("!!! Hardcode a different directory if this is incorrect.")
    print("\n")

    #User input of text file name
    file_name = raw_input("Input the txt filename that you would like to load into the db: (Ex. reduction_sn.dat)   \n")

    #Open the text file
    infile = dir + file_name

    try:
        sn_file = ascii.read(infile)
        print("Reading ", infile)
    except:
        print("File ", infile, "does not exist, try again...")
        session.rollback()
        session.close()
        engine.dispose()
        sys.exit(0)

    #Read the file line by line and add the S/N values if they don't exist. Overwrite them if they do exist
    for i in range(len(sn_file)):
        exposureNo = sn_file['col1'][i]
        signalToNoise = sn_file['col2'][i]
        signalSource = ' '
        fscanId = sn_file['col3'][i]
        fscanMjd = sn_file['col4'][i]
        plateId = sn_file['col5'][i]
        mjd = sn_file['col6'][i]
        startTime = sn_file['col7'][i]
        expTime = sn_file['col8'][i]
        expFlavor = sn_file['col9'][i]
        

        print("------------------------------------------------------------")

        #Check if this exposure already exists in the Exposure table

        try:
            exposure_dbo = session.query(Exposure).filter(Exposure.exposure_no==exposureNo).one()

        except sqlalchemy.orm.exc.NoResultFound:
            #Exposure does not exist in Exposure table
            print("EXPOSURE # ", exposureNo, " NOT FOUND... CREATING")
            print("-------------------------------------------------")

            #Create new exposure object
            #currently hard-coded for APOGEE-2, but might need changing if this code 
            #is to be more generic
            surveyLabel='APOGEE-2' 
            try:
                exp_pk = addExposure(session, fscanId, fscanMjd, plateId, mjd, exposureNo, surveyLabel, startTime, expTime, expFlavor, 'loadReductionSN')
                exposure_dbo = session.query(Exposure).filter(Exposure.pk==exp_pk).one()
            except RuntimeError as e:
                print("ERROR: Failed in call addExposure for exposureNo: ",exposureNo)
                print(e)

            print("EXPOSURE # ", exposureNo)
            print("----------------------")

       #Query for the reduction database object
        if exposureNo == 36360012: import pdb; pdb.set_trace()
        try:
            reduction_dbo = session.query(Reduction).join(Exposure).filter(Exposure.pk==exposure_dbo.pk).one()
            print("REDUCTION SN FOR EXPOSURE ", exposureNo, "FOUND, UPDATING VALUES")

            reduction_dbo.snr = signalToNoise
            reduction_dbo.snr_source = signalSource

            print(exposureNo, signalToNoise, signalSource)

        #Reduction DBO does not exist, create a new one
        except sqlalchemy.orm.exc.NoResultFound:
            print("REDUCTION SN FOR EXPOSURE ", exposureNo, "NOT FOUND, ADDING TO DB")
            
            reduction_dbo = Reduction()
            session.add(reduction_dbo)

            reduction_dbo.exposure = exposure_dbo
            reduction_dbo.snr =signalToNoise
            reduction_dbo.snr_source = signalSource

            print(exposureNo, signalToNoise, signalSource)
            

#-----------------------
# Where the Work is done
#-----------------------
#Define and begin the session
session = db.Session()
engine = db.engine

if session.autocommit: session.begin(subtransactions=True)

loadSNObjects()

#Commit dispose and Close

submit_check = raw_input("Does the information look correct and can it be commited to the DB? [y/n]: ")
if "y" in submit_check.lower():
    print("Okay, sending to DB...")
    session.commit()
else:
    print("Okay, not sending to DB, rolling back session...")
    session.rollback()

session.close()
engine.dispose()



sys.exit(0)
