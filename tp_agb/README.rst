TP-AGB: thermal-pulse photometry
================================

A 2 Msun star (Z = 0.02) on the thermally pulsing AGB, with Custom Colors run at
every timestep in the Johnson U, B, V, R, I, J and M bands (Vega magnitudes,
10 pc) using BT-Settl spectra.

Contents
--------

``inlist_to_TP_AGB``
    Stage 1: pre-main sequence to a He core mass of 0.48 Msun, Custom Colors
    off. Writes ``pre_TP.mod``. Driven by ``inlist_to_TP_AGB_header``.
``inlist_TP_AGB``
    Stage 2: loads ``pre_TP.mod``, resets the age to zero and evolves through the
    thermal pulses with time-dependent convection (TDC) and Custom Colors on.
    ``stellar_atm`` gives the BT-Settl grid folder, ``instrument`` the Johnson
    filter folder. Spectra for every model are written to ``SED/``. Driven by
    ``inlist`` / ``inlist_TP_AGB_header``.
``src/run_star_extras.f90``, ``history_columns.list``
    Run-star extras and history columns.
``LOGS/history.data``, ``LOGS/profile*.data``
    The TP-AGB run used in the paper.
``SED/``
    Per-model spectra (``<band>_SED_<model>.csv``) and ``iteration_colors.data``
    from that run.
``plots/plot_tpagb.py``, ``plots/plot_utils.py``
    Plotting functions.
``plots/make_fig_tpagb_timeseries.py``
    Makes ``fig_tpagb_timeseries.pdf`` (paper Fig. 2).
``plots/make_fig_tpagb_single_pulse.py``
    Makes ``fig_tpagb_single_pulse.pdf`` (supplement Fig. S12).

Running MESA
------------

.. code-block:: bash

    ./mk
    ./rn

``./rn`` runs stage 2 (``inlist_TP_AGB_header``), which starts from
``pre_TP.mod``. The stage 1 line in ``rn`` (``do_one inlist_to_TP_AGB_header
pre_TP.mod LOGS_to_TP``) is commented out; uncomment it to make ``pre_TP.mod``
first.

Figures
-------

.. code-block:: bash

    cd plots
    python make_fig_tpagb_timeseries.py     # fig_tpagb_timeseries.pdf (Fig. 2)
    python make_fig_tpagb_single_pulse.py   # fig_tpagb_single_pulse.pdf (Fig. S12)

Both scripts read ``../LOGS/history.data`` (and ``../SED`` for Fig. S12) and
write the PDF and a PNG preview into ``plots/`` (``--out DIR`` to change).
``make_fig_tpagb_timeseries.py`` also writes the plotted line data to
``fig_tpagb_timeseries_lines.npz``. The paper figures were made with
Matplotlib 3.10.8.
