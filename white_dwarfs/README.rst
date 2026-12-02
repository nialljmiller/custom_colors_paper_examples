White dwarf cooling track and the Gaia DR3 white dwarf sequence
================================================================

This folder holds the MESA run of a 0.6 Msun CO white dwarf cooling sequence computed with
Custom Colors (Koester DA grid, Gaia G, G_BP and G_RP filters, Vega system, 10 pc), the Gaia DR3
comparison samples, and the scripts that make Fig. 6 (``gaia_wd_cmd_mesa_overlay_apj.pdf``) and
Fig. S5 (``wd_locus_offset.pdf``) of the paper.

MESA run
--------
Use the MESA pre-release with Custom Colors (commit de84c60fd)::

    MESA_SKIP_OPTIONAL=1 ./rn

With ``MESA_SKIP_OPTIONAL`` set, ``rn`` copies
``saved_models/co_wd_settled_0p6M_from_mesa_test_suite.mod`` (the thermally settled 0.6 Msun
model ``co_wd_settled.mod`` of the MESA test suite case ``wd_cool_0.6M``) to ``wd_start.mod`` and
runs the cooling stage with ``inlist_cool_wd``. ``LOGS_wd_cool/`` was made this way. Without
``MESA_SKIP_OPTIONAL``, ``rn`` first evolves a 1 Msun progenitor to a white dwarf with
``inlist_to_wd`` (Custom Colors off) and then runs the cooling stage.

``inlist_cool_wd`` sets ``stellar_atm = 'data/colors_data/stellar_models/koester2/'`` and
``instrument = 'data/colors_data/filters/GAIA/GAIA'`` (the grid and filters are also in
``../input_data/``), ``mag_system = 'Vega'``, ``distance = 3.0857d19`` cm (10 pc),
``history_interval = 1`` and ``sed_per_model = .true.``.

Outputs: ``LOGS_wd_cool/history.data`` (columns ``G``, ``Gbp``, ``Grp``) and ``SED/`` (one SED and
one file per filter for each model).

Gaia DR3 samples
----------------
These scripts query the Gaia archive (``astroquery``); their outputs are included:

- ``get_gaia_cmd_all.py``: ``gaia_cmd_all.parquet``, a random_index subsample with
  parallax_over_error > 10, RUWE < 1.4 and G < 21 (background CMD).
- ``get_gaia_cmd.py``: ``gaia_cmd_wd_region.parquet``, all sources with parallax_over_error > 10,
  RUWE < 1.4, -0.8 <= G_BP - G_RP <= 2.0 and 8 <= M_G <= 17.5 (it also writes
  ``gaia_cmd_background.parquet``, which no script here uses).
- ``build_gaia_cmd_all_plus_dsc_wds.py``: ``gaia_cmd_dsc_wds.parquet`` (Gaia DR3 DSC white dwarf
  probability ``wd_prob`` >= 0.5) and ``gaia_cmd_all_plus_dsc_wds.parquet`` (merged with
  ``gaia_cmd_all.parquet``).

The remaining steps need no network access. Run them from this folder::

    python build_linecut_sample.py
    python build_cmd_input_100pc.py
    python plot_gaia_cmd.py --gaia gaia_cmd_100pc_bg_plus_linecut_wds.parquet
    python quantify_wd_locus_offset.py --gaia sample_linecut_100pc.parquet --plot figures/wd_locus_offset --model-at median_mg --sigma-clip 3 --min-per-bin 20
    python dsc_red_fraction.py

- ``build_linecut_sample.py`` selects sources from ``gaia_cmd_wd_region.parquet`` with G < 21,
  M_G > 10 + 3 (G_BP - G_RP) and -0.8 <= G_BP - G_RP <= 1.3, and writes
  ``sample_linecut_G21.parquet`` (all distances) and ``sample_linecut_100pc.parquet``
  (parallax > 10 mas), the white dwarf comparison sample of the paper.
- ``build_cmd_input_100pc.py`` writes ``gaia_cmd_100pc_bg_plus_linecut_wds.parquet``:
  ``gaia_cmd_all.parquet`` restricted to parallax > 10 mas plus ``sample_linecut_100pc.parquet``,
  de-duplicated on source_id.
- ``plot_gaia_cmd.py`` makes ``figures/gaia_wd_cmd_mesa_overlay_apj.pdf`` (Fig. 6).
- ``quantify_wd_locus_offset.py`` makes ``figures/wd_locus_offset.pdf`` (Fig. S5) and writes the
  bin table ``wd_locus_offsets.csv`` and ``wd_locus_offsets_summary.txt`` (median absolute offset
  0.018 mag, RMS 0.040 mag, maximum 0.073 mag over six 1-mag bins, M_G = 9-15).
- ``dsc_red_fraction.py`` writes ``dsc_red_fraction.csv``, the fraction of line-cut white dwarfs
  with G_BP - G_RP > 0.65 and 13 <= M_G < 15 that have ``wd_prob`` >= 0.5 (Section 4.5).

The ``--gaia`` option is needed: the default input of ``plot_gaia_cmd.py`` and
``quantify_wd_locus_offset.py`` is ``gaia_cmd_all_plus_dsc_wds.parquet``.
The paper figures were made with Matplotlib 3.10.8 (pandas, pyarrow, numpy).
