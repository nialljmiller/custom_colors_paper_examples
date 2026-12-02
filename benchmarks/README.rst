Benchmark stars: synthetic versus observed photometry
====================================================

Synthetic Johnson B, V, Gaia DR3 G, G_BP, G_RP and 2MASS J, H, Ks photometry
for the Gaia FGK benchmark stars (Soubiran et al. 2024), compared with their
catalogue photometry (Appendix F, Table 7, Figs. S16-S18). The synthetic
photometry uses SED_Model 0.4.9 on the Kurucz2003all grid in
``../input_data/stellar_models/Kurucz2003all`` and the filter curves and Vega
convention of ``../calspec/synphot_pipeline.py``.

Contents
--------

``sample/``
    ``scripts/fetch.py`` queries VizieR, the Gaia DR3 TAP service at AIP and IRSA, and writes
    the catalogue files in ``catalogs/`` and the query record ``sources.csv``.
    ``scripts/build.py`` selects the sample and writes ``sample.csv`` and
    ``selection_audit.csv``.
``bc/``
    ``scripts/bolometric_corrections.py``: synthetic minus observed bolometric
    corrections. Writes ``bc.csv``, ``stats.csv`` and
    ``../figures/benchmark_delta_bc.pdf`` (Fig. S16).
``colorcolor/``
    ``scripts/colorcolor.py``: color-color planes. Writes ``colorcolor.csv``,
    ``stats.csv``, ``dwarf_sequence.csv`` and
    ``../figures/benchmark_colorcolor.pdf`` (Fig. S17).
``teff/``
    ``scripts/teff.py``: color versus Teff. Writes ``teff.csv``, ``stats.csv``,
    ``reference_relations.csv`` and ``../figures/benchmark_color_teff.pdf``
    (Fig. S18).
``xp/``
    ``scripts/xp_colors.py``: colors integrated from the Gaia XP spectra
    in ``xp.xml``. Writes ``xp_colors.csv``.

Running
-------

The catalogue files are included, so ``fetch.py`` is needed only to repeat the
queries. From this folder:

.. code-block:: bash

    python sample/scripts/build.py
    python bc/scripts/bolometric_corrections.py
    python colorcolor/scripts/colorcolor.py
    python teff/scripts/teff.py
    python xp/scripts/xp_colors.py

The flux grid in ``input_data/`` is part of the Zenodo archive.
