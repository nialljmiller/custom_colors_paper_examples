Starspots: spotted main-sequence tracks in LSST colors
======================================================

Twenty MESA runs, masses 0.3, 0.6, 0.7, 0.9 and 1.1 Msun and spot filling
factors fspot = 0.2, 0.4, 0.6 and 0.8 at spot temperature contrast
xspot = 0.85 (the MESA VI Figure 15 parameter space), from the pre-main sequence
to central hydrogen X = 1e-10. Spots use MESA's built-in ``do_starspots``.
Custom Colors computes LSST ugrizy AB magnitudes at 10 pc from the BT-Settl grid
``../input_data/stellar_models/bt-settl_2600-7000K_alpha0/`` at the spot-weighted Teff. Run with the
MESA pre-release with Custom Colors (commit de84c60fd).

Contents
--------

``inlist_starspots_template``
    Run inlist; ``run_grid.py`` sets ``initial_mass``, ``fspot``,
    ``log_directory`` and ``colors_results_directory`` (``LOGS_PLACEHOLDER``).
``inlist``, ``inlist_starspots_header``
    Top-level inlists; both read ``inlist_starspots``.
``run_grid.py``
    Writes ``inlist_starspots`` for each (mass, fspot) and runs ``./rn``.
``src/run_star_extras.f90``
    Adds the ``fspot`` and ``xspot`` history columns. (It also contains a
    subroutine ``starspot_gradr_factor``, which no hook calls.)
``history_master.list``, ``profile_master.list``
    Output columns used by the inlist (``history_columns.list`` and
    ``profile_columns.list`` are not used by the inlist).
``LOGS_M<mass>_f<fspot>/``
    ``history.data`` of each run and the ``inlist_starspots`` it ran with.
``plots/plot_starspots.py``
    Makes ``starspots_cmd_hr.pdf`` (paper Fig. 5).

Running MESA
------------

.. code-block:: bash

    ./mk
    python run_grid.py

Each run writes ``LOGS_M<mass>_f<fspot>/history.data`` and, with
``sed_per_model = .true.``, one g-band spectrum per model in
``LOGS_M<mass>_f<fspot>/SED/`` (about 1.4 GB for all 20 runs; not included here).
``./rn`` runs the current ``inlist_starspots`` only.

Figure
------

.. code-block:: bash

    python plots/plot_starspots.py

reads every ``LOGS_M*_f*/history.data`` in this folder (``--data-dir`` to
change), keeps the main-sequence models (center_h1 > 0.01) and writes
``plots/starspots_cmd_hr.pdf`` (Fig. 5) and a PNG preview. The same call also
writes ``starspots_cmd``, ``starspots_hr`` and ``starspots_fspot_comparison``
plots, and SED plots when ``SED/`` folders are present. Fig. 5 was made with
Matplotlib 3.10.8.

BT-Settl grid
-------------

``../input_data/stellar_models/bt-settl_2600-7000K_alpha0/`` holds ``flux_cube.bin`` and
``lookup_table.csv``: SVO BT-Settl spectra with alpha = 0, [M/H] = 0.0, +0.3,
+0.5, Teff 2600-7000 K (45 values) and log g -0.5 to 6.0 (14 values), 1,740
spectra. It is built by ``../input_data/fetch_bt_settl_spectra.py`` and
``../input_data/build_bt_settl_grid.py`` (SED_Tools); the spectrum list is
``../input_data/bt_settl_build/build_manifest.csv`` and the download record is
``../input_data/bt_settl_build/fetch_log.txt``.
