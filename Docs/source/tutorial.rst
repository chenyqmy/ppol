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

* all files must be located within **one directory** (how sub-directories are organised is not important)
* all files must be readable as standard seismological files (e.g. MSEED, SAC, ...)
* all files should be 'clean', meaning correct header information in each single file
* all files you intend to use should be corrected to **displacement** (this is recommended but not necessary)


Setup config.yml
^^^^^^^^^^^^^^^^

This file – that you downloaded together with the ``ppol`` package – allows you to specify all needed options. 
For each station, you want to have a seperate config file, as certain parameters (like filters, etc..) can 
be different for different stations.
Go ahead, open it and enter your settings – they should be straightforward.



----



Code execution
^^^^^^^^^^^^^^

There are two ways in general you can run ``ppol``:

* via command from terminal, or
* from within your Python interpreter

For both options, you must beforehand activate the environment you specfied during :ref:`installation`.


.. _command_line:
From command line
~~~~~~~~~~~~~~~~~

This is likely your prefered way of using the ``ppol``. Simply run::

    ppol main absolute_path/to/config_file.yml

You're done! 

This `main` mode created three different files:

* *\*results_all.txt* (containing ALL measurements done)
* *\*results_retained.txt* (containing RETAINED measurements only)
* *\*results_retained.pdf* (the accordant station orientation plot based on the retained measurements)


Now that you've looked at the results carefully, you realise you would like to exclude certain measurements
from the final statisitics and thus final station orientation calculations/plots. 
No problem!
You must not re-run the whole
thing, it is simply enough to go back to your `config.yml` and change the options in the `statistics` block to what 
you would like. Now you can simply run::

    ppol eval absolute_path/to/config_file.yml absolute_path/to/*results_all.txt

Cool, you just re-calculted the whole station statistics in a few seconds. 
You play around with these settings until you are satisfied with what you see.

NOTE: 
    Each time you run `ppol eval ..` on a *specific \*results_all.txt*, the accordant
    statistics is appended to the file, so you can even compare your different settings. Nice!

NOTE: 
    When you run `ppol eval ..`, only the statistics block from the config.yml is read, meaning
    changes in all other blocks will have no effect as they would require do re-do the measurements, which you can
    of course do with `ppol main ..`.




From python interpreter
~~~~~~~~~~~~~~~~~~~~~~~

Open your python interpreter (correct environment) and do::


    from ppol.run import ppol_main

    config_file = 'absolute_path/to/config_file.yml'
    ppol_main(config_file)


or similar::

    from ppol.run import ppol_eval

    config_file  = 'absolute_path/to/config_file.yml'
    results_file = 'absolute_path/to/*results_all.txt'
    ppol_eval(config_file, results_file)

The logic of how to use these two functions is the same as described in :ref:`command_line`.