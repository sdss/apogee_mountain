__all__ = ["apquick","apqbundle","quicklookThread","bundleThread","apcheck","bitmask","makeEddieFiles"]
__version__ = '1.0.0'

import os
import yaml

# pip package name
NAME = "apogee_mountain"

# Loads config. config name is the package name.
config_fp = open(os.path.join(os.path.dirname(__file__), 'etc/apogee_mountain.yml'))
config = yaml.load(config_fp.read(), Loader=yaml.SafeLoader)
