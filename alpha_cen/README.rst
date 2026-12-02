Alpha Centauri A and B (Sec. 4.1, App. E)
=========================================

MESA runs: ``make`` and ``./rn`` in ``alpha_cen_a/`` or ``alpha_cen_b/``. For the B continuation, copy ``alpha_cen_b/archive/alpha_cen_b_dynamic_best/final.mod`` to ``msg_extended_tracks/alpha_cen_b/start.mod`` and run ``bash msg_extended_tracks/run_continuation.sh b``.

Figures and tables::

    python build_figure1_inputs.py
    python plot_alpha_cen_ab_main.py --root figure1_inputs --outdir plots   # Fig. 1, Table 2
    (cd alpha_cen_a && python plot_alpha_cen_a_fit.py)                     # Figs. S6, S7
    python plot_alpha_cen_msg_comparison.py --root .                       # Fig. S8, Table 6

MSG photometry (needs MSG and pymsg)::

    (cd alpha_cen_a && python compare_alpha_cen_a_msg.py)
    (cd alpha_cen_b && python compare_alpha_cen_b_msg.py)
    python msg_extended_tracks/build_kurucz_msg_grid.py
    python msg_extended_tracks/kurucz2003_colors/recompute_alpha_cen_msg_matched.py
