FN Lyr Kepler light-curve fit
=============================

This folder holds the MESA RSP + Custom Colors models fit to the Kepler light
curve of FN Lyr (KIC 6936115). Synthetic Kepler-band AB magnitudes are written
at every RSP step.

Contents
--------
- ``inlist_rsp_RR_Lyrae_header``, ``inlist_rsp_RR_Lyrae``, ``src/``, ``rn``, ``mk``:
  the MESA work directory. The fitting drivers rewrite the RSP parameters in
  ``inlist_rsp_RR_Lyrae`` before each run.
- ``get_fn_lyr_kepler.py``: downloads the Kepler long-cadence light curve
  (needs ``lightkurve``) and writes ``FN_Lyr_KIC6936115_kepler_lc.csv``.
- ``bin_fn_lyr.py``: bins it in phase and writes ``FN_Lyr_KIC6936115_kepler_binned.csv``.
- ``run_fn_lyr_grid.py``: runs a parameter grid and writes one folder per run.
  The grid folders are ``fn_lyr_grid_first_pass/``, ``fn_lyr_grid/``,
  ``fn_lyr_grid_alfam/``, ``fn_lyr_grid_alfat/`` and ``fn_lyr_grid_gammar/``;
  each run folder holds the inlist used, ``summary.txt`` and
  ``history.data.gz``. As set in the script, it runs the ``RSP_gammar`` grid.
- ``optimize_fn_lyr.py``: Nelder-Mead search over Teff, L, alfam and mass;
  log in ``optimize_log.csv``, best run in ``optimize_best/``.
- ``optimize_fn_lyr_morphology.py``: search over RSP_cq, alfam, Teff and L;
  log in ``optimize_morph_log.csv``, best run in ``optimize_morph_best/``.
- ``optimize_fn_lyr_morphology_zsh.py``: search over RSP_zsh, alfam, Teff and L.
- ``LOGS/history.data``: a run made in the work directory, scored by
  ``survey_fn_lyr.py`` under the tag ``LOGS``.
- ``continuation_run/history.data.gz``: a 6650 K, L = 46.3 Lsun run continued
  from a 100-period model.
- ``survey_fn_lyr.py``: scores every ``history.data`` under the folder on
  period, amplitude and light-curve shape, and writes
  ``fn_lyr_campaign_scores.csv`` and ``fn_lyr_campaign_tradeoff.pdf``.
- ``plot_fn_lyr_fit.py``: model and Kepler light curves with residuals.
- ``teff_edge_runs/``: the reported model (Teff = 6700 K, L = 47.7 Lsun,
  M = 0.65 Msun, alfam = 0.15, alfat = 0.01, kick 40 km/s) run for 180 periods
  at Teff = 6650, 6675, 6700, 6725, 6750, 6800 and 6850 K with the other
  parameters unchanged. Each run folder holds ``LOGS/history.data.gz``; the
  6700-6850 K folders also hold their inlists, and ``src/`` is the
  run_star_extras used. The 6650 and 6675 K histories had rows repeated by
  photo restarts removed with ``dedupe_history.py``.

Making the paper figures
------------------------
First decompress the grid histories, from this folder::

    gunzip -k fn_lyr_grid*/*/history.data.gz continuation_run/history.data.gz

Then, with Matplotlib 3.10.8::

    python plot_fn_lyr_fit.py --history fn_lyr_grid_alfat/T6700_L47p7_kick40_alfam0p15_alfat0p010/history.data --obs FN_Lyr_KIC6936115_kepler_binned.csv --out figures/fig_fn_lyr_fit.pdf
    python survey_fn_lyr.py

The first command writes ``figures/fig_fn_lyr_fit.pdf``. The second writes
``fn_lyr_campaign_tradeoff.pdf`` and ``fn_lyr_campaign_scores.csv``. Leave
``teff_edge_runs/`` compressed when running ``survey_fn_lyr.py``, because the
survey scores every ``history.data`` below the folder.

Scoring the Teff edge runs
--------------------------
::

    gunzip -k teff_edge_runs/*/LOGS/history.data.gz
    python survey_fn_lyr.py --root teff_edge_runs --simplex-log none --out-csv teff_edge_scores.csv --out-fig teff_edge_tradeoff.pdf

``analyze_history`` in ``run_fn_lyr_grid.py`` gives the amplitude range over
the last ten cycles (``amp_last10_range``) for each run.
