#!/usr/bin/env python

from setuptools import setup, find_packages

setup(name='apogee_mountain',
      version='1.0.0',
      description='APOGEE mountain software',
      author='David Nidever',
      author_email='dnidever@montana.edu',
      url='https://github.com/sdss/apogee_mountain',
      packages=find_packages(exclude=["tests"]),
      scripts=['bin/loadReductionSN2.py','bin/apcheck','bin/thumbnail','bin/apquick','bin/md5sumdir','bin/rebundle'],
      install_requires=['numpy','astropy(>=2.0)','scipy','peewee>=1.0','pydl'])
