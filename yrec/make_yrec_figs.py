"""Make the two YREC paper figures with the plot_yrec.py functions:
fig_yrec_modulation_m110_f034_step00578_lateMS.pdf and fig_yrec_amplitude_V_m110_age3.0gyr.pdf.

Usage, from the yrec folder:  python make_yrec_figs.py . figures
(TRACK_DIR holds the <track>/<track>_colors.track outputs of yrec_sed_interface.py)"""
import sys; sys.path.insert(0, '.')
from pathlib import Path
import matplotlib; print('matplotlib', matplotlib.__version__)
import plot_yrec as PY
T = Path(sys.argv[1]); O = Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
PY.setup_style()
df = PY.read_colors_track(T, 'm110_f034')
s = PY.find_ms_step(df, x_cen_frac=0.1)          # as in __main__ ('_lateMS')
assert s == 578, s
PY.make_modulation_figure('m110_f034', T, O, step=s, tag='_lateMS')
PY.make_amplitude_figure(T, O, age_gyr=3.0, filter_name='V', mass_multifilter=1.10,
                         masses=[0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20])
