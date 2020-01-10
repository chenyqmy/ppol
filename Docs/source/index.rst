Ppol
====


**Ppol** – short for **P**\-wave **pol**\arization – is a Python package based on ObsPy_.
Its purpose is to determine the (mis-)orientations of the horizontal components of ocean-bottom seismometers (OBS).
It is equally applicable to terrestrial seismometers. 
To retrieve the sensor orientations, ``ppol`` uses earthquake information and compares theoretical backazimuth angles with those calculated from the
earthquake P-wave arrivals contained your the waveform data (using 2-D and/or 3-D principle component analysis).
The package is also capable of fitting the resulting station orientation to seismic anisotropies and dipping discontinuities beneath the station.

| 
| Find the actual Python code at:
| https://gitlab.com/johnrobertscholz/ppol
| 

The code is based on the following, peer-reviewed paper. If you find ``ppol`` useful, please consider citing it. :)

    Scholz, John-Robert, Guilhem Barruol, Fabrice R. Fontaine, Karin Sigloch, Wayne Crawford, and Martha Deen. "Orienting Ocean-Bottom Seismometers from P-Wave and Rayleigh Wave Polarisations." Geophysical Journal International 208, no. 3 (2017): 1277–1289. https://doi.org/10.1093/gji/ggw426.


Also, if you acknowledge that people have done work before people have done work, please, too, consider citing:

    Fontaine, Fabrice R., Guilhem Barruol, Brian L. N. Kennett, Goetz H. R. Bokelmann, and Dominique Reymond. "Upper Mantle Anisotropy beneath Australia and Tahiti from P Wave Polarization: Implications for Real-Time Earthquake Location." Journal of Geophysical Research 114, no. B3 (March 20, 2009). https://doi.org/10.1029/2008JB005709.



----



Guide
^^^^^

.. toctree::
    :maxdepth: 1

    installation
    tutorial
    example
    boni


Others
^^^^^^

.. toctree::
    :maxdepth: 1  

    help
    license
    changelog
    contributing


Indices and tables
^^^^^^^^^^^^^^^^^^

.. toctree::

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`


.. _ObsPy: https://github.com/obspy/obspy/wiki