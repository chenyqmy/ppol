Ppol
====


**Ppol** is a Python package based on ObsPy_.
Its purpose is to determine the (mis-)orientations of the horizontal components of ocean-bottom seismometers (OBS).
It is equally applicable to terrestrial seismometers. 
To retrieve the sensor orientations, it uses earthquake information and compares theoretical backazimuth angles with those calculated from the
waveform data (using both 2-D and/or 3-D principle component analysis).

| 
| Find the actual python code at:
| https://gitlab.com/johnrobertscholz/ppol
| 

The code and this documentation are based on the following, peer-reviewed paper. If you find ``ppol`` useful, please consider citing. :)

    Scholz, John-Robert, Guilhem Barruol, Fabrice R. Fontaine, Karin Sigloch, Wayne Crawford, and Martha Deen. "Orienting Ocean-Bottom Seismometers from P-Wave and Rayleigh Wave Polarisations." Geophysical Journal International 208, no. 3 (2017): 1277–1289. https://doi.org/10.1093/gji/ggw426.





----



Guide
^^^^^

.. toctree::
    :maxdepth: 1

    installation
    tutorial
    example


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