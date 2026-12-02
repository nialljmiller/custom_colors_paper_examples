*********
Blue loop
*********

A 5 |Msun| star (Z = 0.008, Y = 0.256, scaled-solar mixture) evolved through core
helium burning, including the blue loop, with Custom Colors LSST ugrizy photometry
(AB magnitudes at 10 pc, Kurucz2003all atmosphere grid) written at every step.
The run uses the MESA pre-release with Custom Colors (commit de84c60fd).

Contents
========

``inlist``, ``inlist_cepheid_blue_loop_header``, ``inlist_cepheid_blue_loop``
    Controls for the core helium burning run (5 |Msun|, termination at central
    helium mass fraction 1e-4, one history row per step).
``inlist_start``, ``inlist_start_header``
    Controls for building the starting model at the onset of core helium burning.
``standard_start.mod``
    The starting model of the run in ``LOGS/`` (model 1857, age 98.86 Myr).
``src/``, ``Makefile``, ``rn``, ``rn1``, ``re``
    Standard MESA work-directory files.
``history_columns.list``, ``profile_columns.list``
    Output column lists.
``LOGS/history.data``
    The run: models 1858 to 2205 (348 rows), with the u g r i z y columns.
``SED/<band>_SED.csv``
    SED and filter curve of the final model, written by Custom Colors.
``plot_blueloop_figs.py``
    Makes the paper figures from ``LOGS/history.data`` and ``SED/u_SED.csv``.
``plots/``
    Output of ``plot_blueloop_figs.py``.

The atmosphere grid and filters are read from
``../input_data/stellar_models/Kurucz2003all/`` and ``../input_data/filters/LSST/LSST``.

Running MESA
============

.. code-block:: bash

   export MESA_DIR=/path/to/mesa      # the MESA pre-release with Custom Colors (commit de84c60fd)
   make
   MESA_SKIP_OPTIONAL=t ./rn          # run from standard_start.mod
   # ./rn                             # first rebuild start.mod with inlist_start (overwrites standard_start.mod)

Making the figures
==================

Requires ``sed-model`` 0.4.9 (the figures in the paper were written with Matplotlib 3.11.2).

.. code-block:: bash

   python plot_blueloop_figs.py --run-dir . --grid ../input_data/stellar_models/Kurucz2003all --out-dir plots

This writes

* ``plots/fig_blueloop_cmd.pdf``: paper Figure 7 (g vs g-r track and epoch SEDs);
* ``plots/fig_blueloop_evolution.pdf``: supplement Figure S14 (ugrizy light curves and epoch SEDs);
* PNG copies of both, ``blueloop_numbers.csv`` (the numbers quoted in the text),
  ``epoch_seds.csv`` and ``validation_sedmodel_vs_history.csv`` (SED_Model magnitudes at the
  four epochs compared with the history columns).

The CMD and light curves are the MESA history magnitudes. The epoch SEDs are computed with
SED_Model ``run_forward`` at each epoch's Teff, log g, radius and surface [M/H], on the same
grid and filters, at 10 pc.

.. |Msun| replace:: M\ :sub:`☉`
