__all__ = ["apquick","apqbundle","quicklookThread","bundleThread"]
__version__ = '1.0.0'

from sdsstools import get_config, get_logger, get_package_version

# pip package name
NAME = "apogee_mountain"

# Loads config. config name is the package name.
config = get_config("apogee_mountain")
