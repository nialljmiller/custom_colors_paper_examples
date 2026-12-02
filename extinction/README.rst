Band extinction coefficients
============================

- ``make_extinction_coefficients.py``: band extinction coefficients
  A_X/A_V for Gaia G, BP, RP and Johnson B, V, I, J (CCM89, R_V = 3.1,
  A_V = 1 and 3) on Kurucz2003all grid nodes, with SED_Model 0.4.9. Writes
  ``ext_coeffs_sedmodel.csv``.
- ``plot_extinction_coefficients.py``: draws ``fig_extinction_coefficients.pdf``
  from ``ext_coeffs_sedmodel.csv`` (Matplotlib 3.11.2).
- ``ext_law_sweep.py``: band extinction for CCM89, O94, F99, FM07, G23 and the
  G03 SMC bar and LMC average curves, and for R_V = 2.5, 4 and 5 with CCM89,
  F99 and G23 (SED_Model 0.4.9). Writes ``ext_law_sweep_coeffs.csv``, the source
  of the Section 3.6 numbers for a CCM89 R_V = 3.1 table applied to G23
  extinction.
