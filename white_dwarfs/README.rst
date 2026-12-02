White dwarfs (Sec. 4.5)
=======================

MESA run: ``MESA_SKIP_OPTIONAL=1 ./rn``.

``get_gaia_cmd_all.py``, ``get_gaia_cmd.py`` and ``build_gaia_cmd_all_plus_dsc_wds.py`` query the Gaia archive; their outputs are in the Zenodo archive. From this folder::

    python build_linecut_sample.py
    python build_cmd_input_100pc.py
    python plot_gaia_cmd.py --gaia gaia_cmd_100pc_bg_plus_linecut_wds.parquet   # Fig. 6
    python quantify_wd_locus_offset.py --gaia sample_linecut_100pc.parquet --plot figures/wd_locus_offset --model-at median_mg --sigma-clip 3 --min-per-bin 20   # Fig. S5
    python dsc_red_fraction.py
