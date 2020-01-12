.. _tutorial:

Tutorial
========

Once ``ppol`` is :ref:`installed <installation>`, all you have to do is:

* prepare your data
* specify your settings in the ``config.yml`` file, and 
* execute ``ppol``.


----



Data preparation
^^^^^^^^^^^^^^^^

Your waveform data should all comply with the following conditions:

* all files in question must be located within one **top directory** (how sub-directories are organised is not important)
* all files in question must be follow a consistent file naming pattern (not necessarily specific to a station, but overall consistent)
* all files in question must be readable as seismological files (e.g. MSEED, SAC, ...)
* all files in question must be 'clean' (i.e., each file must contain its correct header information)
* all files in question may be corrected to **displacement** (recommended but not necessary)

What do I mean with '*all files in question ..*'? 
I mean, not all files in the top directory have to be seismological files
and thus follow the above conditions.
Rather, only those seismological files within the top directory you plan to use (in question) have to follow the above conditions – all other files are ignored,
even non-seismological files that by chance follow the specified naming pattern.

By the way, it does not matter if the data of the respective seismometer components are each within separate files, or if the two, three or more (hydrophone etc ..) components
are within one combined file for a specific period. That is because each file in question is attempted to be read via ObsPy's *read(headonly=True)* 
function and the found header information (network, station, location, channel, starttime, and endtime) are used to assemble the right data for the measurements 
(that's precisely why your data's header information need to be 'clean').

**NOTE:**
    If you are unsure about your data's haeader information and would like to peek into them for a quick check,
    have a look at :py:func:`ppol.util.headercheck_random`.




Setup config.yml
^^^^^^^^^^^^^^^^

This file – that you downloaded along with the ``ppol`` package – allows you to specify all needed options. 
For each station, you want to have a seperate config file, as certain parameters (like filters, etc..) may 
differ for different stations (for scientific reasons).
Go ahead, open the config file and enter your settings – they should be straightforward. 
For a detailed parameter disucssion, see :ref:`config_file`.



----



**Code execution**
^^^^^^^^^^^^^^^^^^

In general, there are two ways to run ``ppol``. Either via:

* terminal command, or
* Python interpreter

For both options, you must beforehand activate the environment you specified during :ref:`installation`.


.. _terminal:

Via terminal command
~~~~~~~~~~~~~~~~~~~~

This is likely your preferred way of using the ``ppol``. Simply run::

    ppol main absolute_path/to/config_file.yml

You're done! 

This `main` mode created three different files:

* *\*results_all.txt* (containing ALL measurements done)
* *\*results_retained.txt* (containing RETAINED measurements only)
* *\*results_retained.pdf* (showing the station orientation based on the retained measurements)

Go ahead, look at these files! 

\...

Now that you've looked at these files, you may realise you would like to exclude certain measurements
from the final statistics to improve your station orientations
(which means to exclude certain measurements from the *\*results_retained.txt* and *\*results_retained.pdf* files).

Lucky you, no problem!
You must not re-calculate all individual ppol measurement via ``ppol_main``, 
it is enough to just go back to your `config.yml` and change the options in the `statistics` block to what 
you would like (e.g. change `conditions`, `culling`, `sigmas` and/or `keep`). 

\...


Now that you may have done that (if you wanted), simply re-**eval**\ualate the already made measurements by running::

    ppol eval absolute_path/to/config_file.yml absolute_path/to/results_all.txt

Sweet, you just re-calculated the whole station statistics in a few seconds!

The *\*results_all.txt* remained the very same, however, the 
*\*results_retained.txt* and *\*results_retained.pdf* files have been updated!
Play around with the `statistics` settings as long as until you are satisfied with what you get!
Once you have decided that's it, congratulations, you have found your final station orientations
– time for the next station!


**NOTE I:**
    Each time you run ``ppol main ..``, all measurements are performed according to your
    specified options in the `config.yml`, and then ``ppol eval ..`` is internally once 
    called to produce the statistics.

**NOTE II:**
    Each time you run ``ppol eval ..`` on a specific *\*results_all.txt*, the resultant
    statistics output is appended to the file you run it on.
    That means so you can compare different ``ppol eval ..`` runs (`statistics`) with each other
    – even after a long time.Nice!

**NOTE III:**
    Each time you run ``ppol eval ..`` on a specific *\*results_all.txt*, ONLY the **last**
    ``ppol eval ..`` run (`statistics`) is appended to *\*results_retained.txt*, so in one view you can see what these
    retained measurements delivered as station orientations. Nice!

**NOTE IV:**
    When you run ``ppol eval ..``, only the `statistics` block is read from the `config.yml`, meaning
    changes in all other blocks will have no effect as they would require to re-do all measurements, which you can
    do of course by re-running ``ppol main ..``.

**NOTE V:**
    When running ``ppol ..`` via terminal command, 
    it doesn't matter if you put the file names into quotation marks or not, 
    they are understood as Python strings anyway. ;)

**NOTE VI:**
    You can only run ``ppol main ..`` or ``ppol eval ..`` via terminal command,
    for access to other parts of the toolbox you must enter your Python
    interpreter and import the respective modules (see :ref:`boni`).

**NOTE VII:**
    You can access ppol's help function from terminal via
    ``ppol --help`` (or equally via ``ppol -h``).

**NOTE VIII:**
    Please do not rename the file endings of the output txt files (*\*.txt*), i.e., only rename the *station* bit of these files if you must. 
    This is because the file endings (*_all.txt* & *_retained.txt*) are hardcoded in the ``ppol`` package and are needed to create
    the correct outputs.


Via Python interpreter
~~~~~~~~~~~~~~~~~~~~~~

Open your Python interpreter (correct environment, see :ref:`installation`) and do::


    from ppol.run import ppol_main

    config_file = 'absolute_path/to/config_file.yml'
    ppol_main(config_file)


or similarly for re-evaluating the statistics::

    from ppol.run import ppol_eval

    config_file  = 'absolute_path/to/config_file.yml'
    results_file = 'absolute_path/to/results_all.txt'
    ppol_eval(config_file, results_file)

The logic of how to use these two functions is the same as described above in :ref:`via terminal command <terminal>`.