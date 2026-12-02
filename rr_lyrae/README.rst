RR Lyrae with Roman WFI filters
===============================

This folder holds the MESA RSP model of a fundamental-mode RR Lyrae star
(0.65 Msun, Teff = 6600 K, L = 50 Lsun, Z = 0.0004) with MESA Custom Colors
computing absolute AB magnitudes (10 pc) in the eight Roman WFI filters at
every step.

Contents
--------
- ``inlist_rsp_RR_Lyrae``: stage 1, builds the RSP model and runs without
  Custom Colors until the pulsation is stable; writes ``settled.mod``.
- ``inlist_rsp_RR_Lyrae_colors``: stage 2, restarts from ``settled.mod`` with
  Custom Colors on, ``history_interval = 1`` and one SED file per model, for
  100 more periods.
- ``src/``: ``run_star_extras.f90`` with the stage 1 and stage 2 stopping rules.
- ``LOGS_colors/history.data``: stage 2 history (the data behind the figures).
- ``SED/``: per-model SED files written in stage 2 (``<filter>_SED_<model>.csv``).
- ``plots/``: plotting scripts.
- ``FN_Lyr/``: the FN Lyr (KIC 6936115) Kepler light-curve fit (see its README).

The stage 1 history and the profile files are not included.

Running the model
-----------------
With ``MESA_DIR`` set::

    ./mk
    ./rn

The inlists read the Roman WFI filters and the Kurucz2003all grid from
``../input_data``.

Making the paper figures
------------------------
From this folder, with Matplotlib 3.11.2::

    python plots/plot_rsp_roman.py

writes ``fig_teff_sed.pdf``, ``fig_radius_sed.pdf`` and ``fig_lightcurves.pdf``
to ``plots/`` (it also writes diagnostic figures that the paper does not use).

With Matplotlib 3.10.8::

    python plots/plot_rsp_roman_radius_diagnostic.py --output_dir plots/diagnostics

writes ``plots/diagnostics/fig_radius_diagnostic.pdf``. Use only that file
from this run; its other outputs share names with the first script's figures.

Both scripts read ``LOGS_colors/history.data`` and ``SED/`` by default.
