Alpha Centauri A and B
======================

This folder holds the MESA ``astero`` mixing-length searches for Alpha
Centauri A and B, with Custom Colors Johnson B and V photometry as the only
constraints. It also holds a continuation of the B track at constant
mixing length and the MSG comparison on the archived tracks.

Contents
--------

``alpha_cen_a/``, ``alpha_cen_b/``
  MESA work directories for the two searches (inlists, ``src/``,
  ``Makefile``, ``rn``). ``inlist_astero_search_controls`` sets the M_V and
  B-V targets, their 0.03 mag uncertainties, the mixing-length bounds and the
  2-12 Gyr fitting interval. ``inlist_example_astero`` sets the mass,
  composition, physics and Colors controls.

``alpha_cen_*/archive/alpha_cen_*_dynamic_best/``
  Output of each search: ``LOGS/`` (history and profiles of the track run
  last), ``final.mod``, the simplex results table
  ``alpha_cen_*_simplex_results.data``, the per-sample files, the track
  photometry ``alpha_cen_*_msg_track.csv`` and the MSG comparison
  ``alpha_cen_*_colors_msg_comparison.csv``.

``alpha_cen_a/outputs/alpha_cen_a_simplex_results.data``
  The A simplex results table read by ``plot_alpha_cen_a_fit.py``.

``msg_extended_tracks/alpha_cen_b/``
  MESA work directory that continues the archived B model
  (``alpha_cen_b/archive/alpha_cen_b_dynamic_best/final.mod``) at
  alpha_MLT = 2.041796875 with no search. ``LOGS/history.data`` is its
  history.

``msg_extended_tracks/kurucz2003_colors/``
  ``sg-Kurucz2003all.h5`` (the Kurucz2003all spectra as an MSG grid),
  ``matched_passbands/`` (MSG Johnson B and V passbands built from the
  Colors response tables and Vega spectrum), ``colors_data/`` (those Colors
  Johnson B, V tables and ``vega_flam.csv``) and
  ``recompute_alpha_cen_msg_matched.py``.

Paper figures and tables
------------------------

Run these from this folder with Python 3, NumPy and Matplotlib (the paper
figures were made with Matplotlib 3.10.8).

``fig_alpha_cen_runtime_fit.pdf`` (Figure 1) and Table 2::

    python build_figure1_inputs.py
    python plot_alpha_cen_ab_main.py --root figure1_inputs --outdir plots

``build_figure1_inputs.py`` writes ``figure1_inputs/``. It links the A
search output and adds the lowest-chi2 model of
``msg_extended_tracks/alpha_cen_b/LOGS/history.data`` to the B search
results and history (see its docstring). The plot script prints the
selected alpha_MLT, age and chi2 of each star (Table 2, lower block). The
inputs in the upper block of Table 2 are in the inlists.

``alpha_recovery_landscape.pdf`` and ``alpha_recovery_constraints.pdf``
(Figures S6 and S7)::

    cd alpha_cen_a
    python plot_alpha_cen_a_fit.py

The figures are written to ``alpha_cen_a/plots/``.

``fig_alpha_cen_msg_comparison.pdf`` (Figure S8) and Table 6::

    python plot_alpha_cen_msg_comparison.py --root .

The script prints the median, RMS, minimum and maximum of MSG minus
Custom Colors in B, V and B-V for each star (Table 6) and the number of
compared models.

MSG photometry
--------------

The comparison CSVs are made in three steps. These need MSG
(``MSG_DIR``), its Python interface ``pymsg``, and ``h5py`` under
``python3``::

    (cd alpha_cen_a && python compare_alpha_cen_a_msg.py)
    (cd alpha_cen_b && python compare_alpha_cen_b_msg.py)
    python msg_extended_tracks/build_kurucz_msg_grid.py
    python msg_extended_tracks/kurucz2003_colors/recompute_alpha_cen_msg_matched.py

The first two commands write the comparison CSVs for every model of
``alpha_cen_*_msg_track.csv`` at ages of 2 Gyr and above, using MSG's CAP18
grid. ``build_kurucz_msg_grid.py`` builds ``sg-Kurucz2003all.h5`` from the
Kurucz2003all text spectra in ``$MESA_DIR/data/colors_data``. The last
command builds the matched passbands from ``colors_data/`` and writes the
MSG magnitudes from the Kurucz2003all grid into the same comparison CSVs,
for the same models.

MESA runs
---------

The searches need a MESA installation with Custom Colors (``MESA_DIR``).
In ``alpha_cen_a/`` or ``alpha_cen_b/``::

    make
    ./rn

The B continuation starts from the archived B model::

    cp alpha_cen_b/archive/alpha_cen_b_dynamic_best/final.mod msg_extended_tracks/alpha_cen_b/start.mod
    bash msg_extended_tracks/run_continuation.sh b

``run_continuation.sh`` builds the work directory with ``make``, runs it and
writes ``run.log``. The run stops at Teff = 3600 K, log g = 0.1, the
TP-AGB or 30 Gyr.
