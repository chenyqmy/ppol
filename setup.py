import os
import re
from numpy.distutils.core import setup

def find_version(*paths):
    fname = os.path.join(os.path.dirname(__file__), *paths)
    with open(fname) as fp:
        code = fp.read()
    match = re.search(r"^__version__ = ['\"]([^'\"]*)['\"]", code, re.M)
    if match:
        return match.group(1)
    raise RuntimeError("Unable to find version string.")


scripts = ['Scripts/' + i for i in os.listdir('Scripts/')]


setup(
    name             = 'ppol',
    version          = find_version('ppol', '__init__.py'),
    description      = 'Calculate P-wave polarizations on EQ data, using Python & ObsPy',
    author           = 'John-Robert Scholz',
    maintainer       = 'John-Robert Scholz',
    maintainer_email = 'john.robert.scholz@gmail.com',
    classifiers      = ['Development Status :: 3 - Alpha',
                       'License :: OSI Approved :: MIT License',
                       'Programming Language :: Python :: 3.6',
                       'Programming Language :: Python :: 3.7'],
    install_requires = ['obspy', 
                        'pandas', 
                        'pyyaml'],
    python_requires  =  '>=3.6',
    packages         = ['ppol'],
    scripts          = scripts,
    url              = 'https://gitlab.com/johnrobertscholz/ppol'
    )