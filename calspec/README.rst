CALSPEC spectrophotometric test
===============================

This folder holds the HST CALSPEC spectra of 17 standards (``spectra/``), their published
photometry, the synthetic photometry pipeline, and the script that makes Fig. S11
(``calspec_residuals.pdf``) and the values of Table 4 (CALSPEC residuals) of the paper.

Steps, run from this folder:

1. ``python published_photometry_literature.py`` writes ``published_photometry_literature.csv``,
   a literature compilation entered in the script (names, spectral types, Teff_lit and magnitudes).
2. ``python build_published_photometry.py`` writes ``published_photometry.csv``. It keeps the names,
   spectral types and Teff_lit of step 1 and takes Gaia DR3 G, G_BP, G_RP (MAST gaia_source),
   2MASS J, H, Ks (TIC v8.2 via MAST), and V and B-V (STScI CALSPEC table, with V_err and B_V_err
   set to 0.010 mag). It needs network access.
3. ``python synphot_pipeline.py`` writes ``calspec_residuals.csv``. It computes the synthetic
   magnitudes with the Custom Colors Fortran routines through ``sed_model.cc_api`` (SED_Model),
   reading the filter curves and the Vega spectrum from ``../input_data/``.
4. ``python make_figure_and_table.py`` writes ``figures/calspec_residuals.pdf`` (Fig. S11),
   ``table_calspec_residuals.tex`` (the values of Table 4), ``table_calspec_residuals_reliable.csv``
   and ``table_calspec_residuals_all.csv``.

The reliable subset is BD+17 4708, G191-B2B, GD 71, GD 153, HD 209458, HZ 43, Feige 34, Feige 110,
P330-E and P177-D. HZ 43 is left out of the reliable subset in Gaia G, G_BP and G_RP and is not
plotted in those three panels. The inputs of step 4 (``calspec_residuals.csv``,
``published_photometry.csv``) are included, so step 4 runs on its own.
The paper figure was made with Matplotlib 3.11.2 and SED_Model 0.4.9.
