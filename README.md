# Ppol (P-wave polarization)


**Ppol** is a Python package based on [ObsPy](https://github.com/obspy/obspy/wiki).
Its purpose is to determine the (mis-)orientations of the horizontal components of ocean-bottom seismometers (OBS).
It is equally applicable to terrestrial seismometers. 
To retrieve the sensor orientations, `ppol` uses earthquake information and compares theoretical backazimuth angles with those calculated from the
earthquake P-wave arrivals in the waveform data (using both 2-D and/or 3-D principle component analysis).


Installation guide and full documentation can be found at:  
https://ppol.readthedocs.io/en/latest/