"""Make Fig S12 of the paper, fig_tpagb_single_pulse.pdf (and a PNG preview).

Calls plot_tpagb.plot_single_pulse_with_seds with its default settings on
../LOGS/history.data and the per-model SED files in ../SED.

Usage:
    python make_fig_tpagb_single_pulse.py [--out DIR]
"""
import sys
import argparse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import matplotlib
matplotlib.use('Agg')
import plot_tpagb as P
from plot_utils import setup_apj_style, read_mesa_history

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument('--out', default=str(HERE))
args = ap.parse_args()
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)

setup_apj_style()
history = read_mesa_history(HERE.parent / 'LOGS' / 'history.data')
P.plot_single_pulse_with_seds(history, HERE.parent / 'SED', out,
                              basename='fig_tpagb_single_pulse')
