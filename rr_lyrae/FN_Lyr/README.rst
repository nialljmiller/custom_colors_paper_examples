FN Lyr Kepler fit (Sec. 4.3)
============================

MESA work directory: ``./mk`` and ``./rn``. ``get_fn_lyr_kepler.py`` and ``bin_fn_lyr.py`` make the Kepler light curve; ``run_fn_lyr_grid.py`` and the ``optimize_fn_lyr*.py`` scripts run the model grids and searches.

Figures::

    gunzip -k fn_lyr_grid*/*/history.data.gz continuation_run/history.data.gz
    python plot_fn_lyr_fit.py --history fn_lyr_grid_alfat/T6700_L47p7_kick40_alfam0p15_alfat0p010/history.data --obs FN_Lyr_KIC6936115_kepler_binned.csv --out figures/fig_fn_lyr_fit.pdf   # Fig. 4
    python survey_fn_lyr.py   # Fig. S4

Keep ``teff_edge_runs/`` compressed when running ``survey_fn_lyr.py``. To score the Teff edge runs::

    gunzip -k teff_edge_runs/*/LOGS/history.data.gz
    python survey_fn_lyr.py --root teff_edge_runs --simplex-log none --out-csv teff_edge_scores.csv --out-fig teff_edge_tradeoff.pdf
