"""Make Fig 2 of the paper, fig_tpagb_timeseries.pdf (and a PNG preview).

Calls plot_tpagb.plot_tpagb_timeseries on ../LOGS/history.data with
xlim = [28100, 29010] kyr and the Johnson bands U, B, V, R, I, J, M, and sets
the figure layout used in the paper:
  1. J and M are drawn in #663300 and #333333 (plot_utils.JOHNSON_FILTERS has
     no J or M entry).
  2. The magnitude-panel legend is one row at the top of the panel; the
     bright-end y-limit is set so that the legend clears every curve under it,
     with major ticks every 2 mag.
  3. Pulse markers (peak dots and dotted vertical lines) are drawn at the He
     flashes inside the plotted window: L_He peaks with log L_He >= 4 and age
     inside xlim, peaks within 5 kyr merged.
  4. The pulse label gives the number of those flashes.
  5. The color-index panel is labelled 'Color (mag)'.
The x, y data of every plotted line is written to <basename>_lines.npz.
--baseline calls plot_tpagb_timeseries with the same xlim and bands and none
of the layout settings above.

Usage (Matplotlib 3.10.8):
    python make_fig_tpagb_timeseries.py [--out DIR]
"""
import sys, argparse
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import plot_tpagb as P
from plot_utils import setup_apj_style, read_mesa_history

HIST = Path(__file__).resolve().parent.parent / 'LOGS' / 'history.data'
ap = argparse.ArgumentParser()
ap.add_argument('--baseline', action='store_true')
ap.add_argument('--out', default=str(Path(__file__).parent))
ap.add_argument('--basename', default='fig_tpagb_timeseries')
args = ap.parse_args()
out = Path(args.out); out.mkdir(parents=True, exist_ok=True)

setup_apj_style()
h = read_mesa_history(HIST)
_orig_save_fig = P.save_fig


def dump_lines(fig, path):
    d = {}
    for i, ax in enumerate(fig.axes):
        for j, ln in enumerate(ax.get_lines()):
            xy = np.asarray(ln.get_xydata(), dtype=float)
            d[f'ax{i}|{ax.get_ylabel()}|{j}|{ln.get_label()}'] = xy
    np.savez(path, **d)


def relocate_mag_legend(fig):
    ax = [a for a in fig.axes if a.get_ylabel() == 'Magnitude'][0]
    kw = dict(fontsize=6, framealpha=0.9)          # same as the plot_tpagb legend
    leg = ax.legend(loc='upper center', ncol=len(ax.get_legend_handles_labels()[1]),
                    handlelength=1.3, handletextpad=0.4, columnspacing=1.1,
                    borderaxespad=0.3, **kw)
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(ax.transAxes.inverted())
    if bb.x0 < 0 or bb.x1 > 1:
        raise RuntimeError(f'legend wider than axes: {bb}')
    f = (1.0 - bb.y0) + 0.025                       # legend + gap, axes fraction from top
    # only curves lying under the legend's x-span need to clear it
    x0, x1 = ax.transData.inverted().transform(ax.transAxes.transform([[bb.x0, 0], [bb.x1, 0]]))[:, 0]
    ymins = []
    for ln in ax.get_lines():
        xy = np.asarray(ln.get_xydata(), dtype=float)
        m = np.isfinite(xy).all(1) & (xy[:, 0] >= x0) & (xy[:, 0] <= x1)
        if m.any() and ln.get_linestyle() != ':':
            ymins.append(xy[m, 1].min())
    ybright = min(ymins)
    bottom, top = ax.get_ylim()                     # inverted: bottom > top
    top_limit = (ybright - f * bottom) / (1.0 - f)
    pt = (bottom - top) / ax.bbox.height * (fig.dpi / 72.0) * 2.5   # marker radius allowance
    top_limit -= pt
    ax.set_ylim(bottom, min(top, top_limit))
    # even-integer major ticks (step 2 mag)
    from matplotlib.ticker import MultipleLocator
    ax.yaxis.set_major_locator(MultipleLocator(2))


def flashes_in_window(xlim=(28100, 29010)):
    idx, _ = _orig_identify(h)
    t = np.asarray(h['star_age'])[idx] / 1e3          # kyr
    lhe = np.asarray(h['log_LHe'])[idx]
    sel = sorted(t[(lhe >= 4) & (t >= xlim[0]) & (t <= xlim[1])])
    merged = []
    for x in sel:
        if not merged or x - merged[-1] > 5.0:
            merged.append(x)
    return merged


def set_pulse_label(fig):
    n = len(flashes_in_window())
    hits = [tx for ax in fig.axes for tx in ax.texts if tx.get_text().endswith('thermal pulses')]
    if len(hits) != 1:
        raise RuntimeError(f'expected one pulse label, found {len(hits)}')
    label_text = hits[0].get_text(); hits[0].set_text(f'{n} thermal pulses')


_orig_identify = P.identify_thermal_pulses


def flash_indices(history, xlim=(28100, 29010)):
    """History indices of the flashes counted by flashes_in_window (same rule, same peaks)."""
    idx, times = _orig_identify(history)
    keep = set(np.round(flashes_in_window(xlim), 6))
    sel = [i for i, t in zip(idx, np.asarray(times) / 1e3) if round(float(t), 6) in keep]
    return np.asarray(sel, dtype=int), np.asarray(history['star_age'])[sel]


def set_color_label(fig):
    """Label the color-index panel 'Color (mag)'."""
    hits = [ax for ax in fig.axes if ax.get_ylabel() == 'Colour (mag)']
    if len(hits) != 1:
        raise RuntimeError(f'expected one Colour panel, found {len(hits)}')
    hits[0].set_ylabel('Color (mag)')


def hook(fig, output_dir, basename, dpi=300):
    if not args.baseline:
        relocate_mag_legend(fig)
        set_pulse_label(fig)
        set_color_label(fig)
    dump_lines(fig, Path(output_dir) / f'{basename}_lines.npz')
    return _orig_save_fig(fig, output_dir, basename, dpi=dpi)


if not args.baseline:
    P.JOHNSON_FILTERS.setdefault('J', {'wavelength': 12500, 'color': '#663300'})
    P.JOHNSON_FILTERS.setdefault('M', {'wavelength': 47000, 'color': '#333333'})
P.save_fig = hook
if not args.baseline:
    # plot_tpagb_timeseries draws its peak dots and dotted lines from identify_thermal_pulses;
    # pass it the in-window flashes (flashes_in_window uses the plot_tpagb peak finder).
    P.identify_thermal_pulses = flash_indices
P.plot_tpagb_timeseries(h, out, basename=args.basename, xlim=[28100, 29010],
                        bands=('U', 'B', 'V', 'R', 'I', 'J', 'M'))
