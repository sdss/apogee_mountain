#!/usr/bin/env python

from setuptools import setup, find_packages

setup(name='apogee_mountain',
      version='1.0.0',
      description='APOGEE mountain software',
      author='David Nidever',
      author_email='dnidever@montana.edu',
      url='https://github.com/sdss/apogee_mountain',
      packages=find_packages(exclude=["tests"]),
      scripts=['bin/loadReductionSN2.py'],
      install_requires=['numpy','astropy(>=4.0)','scipy','sdssdb','sdsstools(>=0.1.0)','pydl'])
