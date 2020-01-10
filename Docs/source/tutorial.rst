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

* all files in question must be located within **one directory** (how sub-directories are organised is not important)
* all files in question must be readable as standard seismological files (e.g. MSEED, SAC, ...)
* all files in question should be 'clean', meaning containing correct header information in each indivudal file
* all files in question may be corrected to **displacement** (this is recommended but not necessary)

What do I mean with 'all files in question ..'? I mean, not all files in the mother directory have to be seismological files
(and thus follow the above conditions).
Simply, all seismological files in question in that directory have to follow an (arbitrary but unambiguous & consistent) naming pattern
that will have to be specified in the `config.yml` file (meaning all files not matching this are ignored).


Setup config.yml
^^^^^^^^^^^^^^^^

This file – that you downloaded along with the ``ppol`` package – allows you to specify all needed options. 
For each station, you want to have a seperate *config_file*, as certain parameters (like filters, etc..) may 
differ for different stations (for scientific reasons).
Go ahead, open the *config_file* and enter your settings – they should be straightforward.



----



**Code execution**
^^^^^^^^^^^^^^^^^^

In general, there are two ways to run ``ppol``. Either via:

* terminal command, or
* Python interpreter

For both options, you must beforehand activate the environment you specfied during :ref:`installation`.


.. _terminal:

Via terminal command
~~~~~~~~~~~~~~~~~~~~

This is likely your prefered way of using the ``ppol``. Simply run::

    ppol main absolute_path/to/config_file.yml

You're done! 

This `main` mode created three different files:

* *\*results_all.txt* (containing ALL measurements done)
* *\*results_retained.txt* (containing RETAINED measurements only)
* *\*results_retained.pdf* (showing the accordant station orientation based on the retained measurements)

Go ahead, look at these files! 

\...

Now that you've done that, you may realise you would like to exclude certain measurements
from the final statistics (which means to exclude certain measurements from the *\*results_retained.txt* & *\*results_retained.pdf* files) 
to improve your final station orientations.


Lucky you, no problem!
You must not re-calculate all individual ppol measurement via ``ppol_main``, 
it is enough to just go back to your `config.yml` and change the options in the `statistics` block to what 
you would like (e.g. change `conditions`, `culling`, `sigmas` and/or `keep`). 
Now that you've done that (if you want), simply re-**eval**\ualate the already made measurements by running::

    ppol eval absolute_path/to/config_file.yml absolute_path/to/*results_all.txt

Sweet, you just re-calculated the whole station statistics in a few seconds! 
The *\*results_all.txt* is the very same, however, the 
*\*results_retained.txt* and *\*results_retained.pdf* files have been updated!
Play around with the `statistics` settings as long as until you are satisfied with what you get!
Once you have decided that's it, congratulations, you have found your final station orientations
– time for the next station!


**NOTE I:**
    Each time you run ``ppol eval ..`` on a specific *\*results_all.txt*, the resultant
    statistics is appended to the file you run it on, so you can compare different (in terms of the `statistics` block) runs with each other
    – even after a long(er) time.
    Nice!

**NOTE II:**
    Each time you run ``ppol eval ..`` on a specific *\*results_all.txt*, ONLY the **last**
    statistics is appended to *\*results_retained.txt*, so in one view you can see what these
    retained measurements delivered as station orientations.
    Nice!

**NOTE III:**
    When you run ``ppol eval ..``, only the `statistics` block is read from the `config.yml`, meaning
    changes in all other blocks will have no effect as they would require to re-do all measurements, which you can
    do of course by re-running ``ppol main ..`` as explained before.

**NOTE IV:**
    When running ``ppol ..`` via terminal command, 
    it doesn't matter if you put the file names into quotation marks or not, they are understood as Python strings anyway. ;)

**NOTE V:**
    Please do not rename the file endings of the output txt files (*\*.txt*), i.e., only rename the *station* parts of these files if you must. 
    This is because the file endings (*\*_all.txt* & *\*_retained.txt*) are harcoded in the ``ppol`` package and are needed to create
    the correct outputs.

**NOTE VI:**
    You can access ppol's help function from terminal by:
    ``ppol --help``, or equally by ``ppol -h``.

Via Python interpreter
~~~~~~~~~~~~~~~~~~~~~~

Open your Python interpreter (correct environment, see :ref:`installation`) and do::


    from ppol.run import ppol_main

    config_file = 'absolute_path/to/config_file.yml'
    ppol_main(config_file)


or similarly for re-evaluating the statistics::

    from ppol.run import ppol_eval

    config_file  = 'absolute_path/to/config_file.yml'
    results_file = 'absolute_path/to/*results_all.txt'
    ppol_eval(config_file, results_file)

The logic of how to use these two functions is the same as described above in :ref:`via terminal command <terminal>`.