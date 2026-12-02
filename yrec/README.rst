*************************************
YREC SPOTS tracks with Custom Colors
*************************************

Synthetic photometry for 150 YREC SPOTS evolutionary tracks (masses 0.10 to 1.30 |Msun|
in steps of 0.05, spot filling factors f_spot = 0, 0.17, 0.34, 0.51, 0.68, 0.85), computed with
SED_Model (``sed-model`` 0.4.9), the Python interface to the Custom Colors Fortran.

Contents
========

``tracks/<track>.track``
    The input YREC SPOTS tracks (``m110_f034`` = 1.10 |Msun|, f_spot = 0.34).
``yrec_sed_interface.py``
    Runs every step of every track through SED_Model twice, for the photosphere (T_hot)
    and for the spot (T_cool): Kurucz2003all__alpha_00 grid, Johnson U B V R I J M filters,
    AB magnitudes, hermite interpolation, 10 pc.
``<track>/<track>_colors.track``
    Output for all 150 tracks: the input columns with the hot and cool magnitudes appended.
``m110_f034/SEDs/step_NNNNN_{hot,cool}.csv``
    Per-step SEDs for ``m110_f034``, the track shown in the modulation figure. The script
    writes these for every track; only this track's SEDs are included.
``plot_yrec.py``
    Plotting functions (spot modulation, amplitude vs f_spot).
``make_yrec_figs.py``
    Makes the two paper figures with ``plot_yrec.py``.
``figures/``
    The two paper figures.

The grid and filters are read from ``../input_data/stellar_models/Kurucz2003all__alpha_00/``
and ``../input_data/filters/Generic/Johnson/``.

Running
=======

From this folder:

.. code-block:: bash

   python yrec_sed_interface.py          # photometry, writes <track>/ for all tracks
   python make_yrec_figs.py . figures    # paper figures

``make_yrec_figs.py`` writes

* ``figures/fig_yrec_modulation_m110_f034_step00578_lateMS.pdf``: paper Figure 8
  (1.10 |Msun|, f_spot = 0.34, step 578 where X_cen = 0.1 X_cen,0);
* ``figures/fig_yrec_amplitude_V_m110_age3.0gyr.pdf``: supplement Figure S15
  (peak-to-peak amplitude vs f_spot at 3.0 Gyr, V band for 0.50 to 1.20 |Msun|, and all bands for 1.10 |Msun|).

The paper figures were written with Matplotlib 3.10.8. ``python plot_yrec.py`` makes the same
figures plus other phase and band variants in ``figures/``.

.. |Msun| replace:: M\ :sub:`☉`
