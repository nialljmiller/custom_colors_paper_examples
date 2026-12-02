#!/usr/bin/env python
"""Make the blue-loop figures fig_blueloop_cmd.pdf and fig_blueloop_evolution.pdf from the
MESA Custom Colors blue-loop run in this folder, and write the numbers quoted in the text.

Photometry:
  * CMD track and light curves: the MESA history columns u g r i z y (Custom Colors, AB, 10 pc).
  * Epoch SEDs: SED_Model (sed_model.run_forward, which calls the Custom Colors Fortran) evaluated
    at the history state (Teff, log g, R, [M/H] from surface Z/X with the colors.defaults
    z_over_x_ref) of each marked epoch, with the same atmosphere grid and LSST filters as the run.
    MESA keeps the SED of the final model only (make_csv writes SED/<band>_SED.csv each step), so
    that final model is used to check the SED_Model spectra.

Epochs:
  tip   = first history row ('RGB Tip')
  asc   = row imax//2 ('Ascending' in the CMD figure, 'Entering Loop' in the evolution figure)
  bmax  = row imax of maximum Teff ('Blue Maximum')
  last  = last row ('AGB' / 'Early AGB' in the CMD figure, 'Returning' in the evolution figure)

Usage, from the blue_loop folder:
  python plot_blueloop_figs.py --run-dir . --grid ../input_data/stellar_models/Kurucz2003all --out-dir plots
"""
import argparse, os, json, warnings
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import matplotlib.transforms as mtransforms
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
import sed_model as sm
warnings.filterwarnings('ignore')

BANDS = list('ugrizy')
FILTER_DIR = '../input_data/filters/LSST/LSST'
DIST = 3.0857e19                 # inlist distance (10 pc)
ZXREF = 2.30057173972e-2         # colors.defaults z_over_x_ref (not overridden in the inlist)
IS_GR = (0.25, 0.65)             # instability-strip band in g-r, shaded in the CMD panel


def read_history(run_dir):
    return pd.read_csv(os.path.join(run_dir, 'LOGS', 'history.data'), sep=r'\s+', skiprows=5)


def epochs(h):
    imax = int(h.Teff.values.argmax())
    return {'tip': 0, 'asc': imax // 2, 'bmax': imax, 'last': len(h) - 1}


def mdh(row):
    X = row.surface_h1; Z = 1.0 - row.surface_h1 - row.surface_he4
    return float(np.log10((Z / X) / ZXREF))


def epoch_seds(h, ep, grid_dir, filters):
    grid = sm.load_grid(grid_dir)
    seds, mags = {}, {}
    for k, i in ep.items():
        r = h.iloc[i]
        res = sm.run_forward(float(r.Teff), float(r.log_g), mdh(r), float(10**r.log_R * sm.RSUN_TO_CM),
                             DIST, grid, filters, mag_system='AB')
        seds[k] = (np.asarray(res.wavelengths), np.asarray(res.observed_flux))
        mags[k] = {b: res.magnitudes[f.name] for b, f in zip(BANDS, filters)}
    return seds, mags


def band_info(filters):
    out = []
    for f in filters:
        w = np.asarray(f.wavelengths, float); t = np.asarray(f.transmission, float)
        half = w[t >= 0.5 * t.max()]
        lam_mean = np.trapezoid(w * t, w) / np.trapezoid(t, w)
        out.append((half.min(), half.max(), lam_mean))
    return out


def peak_wavelength(w, f, lo=3000., hi=11000., smooth_A=None):
    m = (w >= lo) & (w <= hi); w, f = w[m], f[m]
    if smooth_A:
        # boxcar of constant width in Angstrom on the native grid
        fs = np.array([f[np.abs(w - x) <= smooth_A / 2].mean() for x in w]); f = fs
    return float(w[np.argmax(f)])


def style():
    plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif',
                         'font.size': 9, 'axes.labelsize': 10, 'xtick.labelsize': 8,
                         'ytick.labelsize': 8, 'legend.fontsize': 8, 'pdf.fonttype': 42})


BAND_COL = [plt.cm.viridis(x) for x in np.linspace(0.0, 1.0, 6)]
EP_STYLE = {'tip': ('RGB Tip', 'o', '#d62728'), 'asc': ('Ascending', '^', '#2ca02c'),
            'bmax': ('Blue Maximum', 's', '#1f77b4'), 'last': ('AGB', 'D', '#9467bd')}


# SED panel background and labels:
#  * visible-spectrum colour zones (not filter bands), alpha 0.03
#  * one line per LSST band at its transmission-weighted mean wavelength (viridis colour)
#  * epoch titles: bold black text over a solid copy in the epoch colour, offset down-left
SPEC_ZONES = [(1000, 4000, 'darkviolet'), (4000, 4500, 'blue'), (4500, 5500, 'lime'),
              (5500, 7000, 'yellow'), (7000, 10000, 'red'), (10000, 30000, 'darkred')]


def shade_bands(ax, binfo, alpha_line=0.5, lw_line=1.5):
    for lo, hi, c in SPEC_ZONES:
        ax.axvspan(lo, hi, color=c, alpha=0.03, zorder=0)
    for (lo, hi, lm), c in zip(binfo, BAND_COL):
        ax.axvline(lm, color=c, alpha=alpha_line, lw=lw_line, zorder=1)


def shadow_label(ax, x, y, txt, col, dx, dy, ha, fontsize, box=False):
    kw = dict(ha=ha, va='top', fontweight='bold', fontsize=fontsize)
    if box:
        kw['bbox'] = dict(fc='white', ec='none', alpha=0.6, pad=0)
    tr = mtransforms.offset_copy(ax.transAxes, fig=ax.figure, x=dx, y=dy, units='points')
    ax.text(x, y, txt, transform=tr, color=col, zorder=6, **kw)
    ax.text(x, y, txt, transform=ax.transAxes, color='k', zorder=7, **kw)


def fig_cmd(h, ep, seds, binfo, out):
    gr = (h.g - h.r).values; g = h.g.values; age = h.star_age.values / 1e6
    fig = plt.figure(figsize=(494.331 / 72, 359.228 / 72))
    ax = fig.add_axes([0.106, 0.102, 0.364, 0.843])
    cax = fig.add_axes([0.470, 0.102, 0.020, 0.843])
    ax.axvspan(*IS_GR, color='blue', alpha=0.10, lw=0.8, ec=(0, 0, 1, 0.25), zorder=0)
    ax.plot(gr, g, color='0.5', lw=0.4, zorder=1)
    sc = ax.scatter(gr, g, c=age, cmap='viridis', s=5, lw=0, zorder=2, rasterized=True)
    for k in ['tip', 'asc', 'bmax', 'last']:
        lab, mk, col = EP_STYLE[k]; i = ep[k]
        ax.scatter(gr[i], g[i], marker=mk, s=110, c=col, ec='k', lw=0.8, zorder=5, label=lab)
    ax.text(np.mean(IS_GR), np.percentile(g, 95), 'IS', color='#3333cc', ha='center', va='center', fontsize=9)
    ax.invert_yaxis(); ax.set_xlabel(r'$g-r$ (mag)'); ax.set_ylabel(r'$g$ (mag)')
    ax.legend(loc='upper right', framealpha=0.9, borderpad=0.4, handletextpad=0.4)
    cb = fig.colorbar(sc, cax=cax); cb.set_label('Age (Myr)', fontsize=8)
    titles = {'tip': 'RGB Tip', 'bmax': 'Blue Maximum', 'last': 'Early AGB'}
    y0, H = 0.102, 0.843 / 3
    for n, k in enumerate(['tip', 'bmax', 'last']):
        a = fig.add_axes([0.572, y0 + (2 - n) * H, 0.351, H])
        w, f = seds[k]; m = (w > 2900) & (w < 11500)
        shade_bands(a, binfo)
        a.plot(w[m], f[m], color='k', lw=0.8, zorder=3)
        a.set_xscale('log'); a.set_xlim(3000, 11000); a.set_ylim(0, None)
        a.yaxis.tick_right(); a.yaxis.set_label_position('right')
        a.xaxis.set_major_locator(FixedLocator([3000, 4000, 6000, 10000]))
        a.xaxis.set_minor_locator(NullLocator())
        if n < 2:
            a.xaxis.set_major_formatter(NullFormatter())
        else:
            a.set_xticklabels([r'$3\times10^3$', r'$4\times10^3$', r'$6\times10^3$', r'$10^4$'])
            a.set_xlabel(r'Wavelength (${\rm \AA}$)')
        if n == 1:
            a.set_ylabel(r'$F_\lambda$ (erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$)')
        r = h.iloc[ep[k]]
        shadow_label(a, 0.97, 0.93, titles[k], EP_STYLE[k][2], dx=-1.75, dy=-1.02, ha='right', fontsize=9, box=True)
        a.text(0.97, 0.38, f"$T_{{\\rm eff}}$ = {r.Teff:.0f} K\n$\\log g$ = {r.log_g:.2f}", transform=a.transAxes,
               ha='right', va='top', fontsize=8, bbox=dict(boxstyle='round', fc='white', ec='none', alpha=0.6))
    fig.savefig(out + '.pdf'); fig.savefig(out + '.png', dpi=150); plt.close(fig)


def fig_evol(h, ep, seds, binfo, out):
    age = h.star_age.values / 1e6
    fig = plt.figure(figsize=(489.849 / 72, 445.334 / 72))
    W, X0 = 0.8951, 0.0813
    ax = fig.add_axes([X0, 0.4184, W, 0.5063])
    for b, c in zip(BANDS, BAND_COL):
        ax.plot(age, h[b].values, color=c, lw=0.8, alpha=0.9, label=b)
    ax.axvline(age[ep['tip']], color='0.5', ls=':', lw=0.5, alpha=0.4)
    ecol = {'asc': EP_STYLE['asc'][2], 'bmax': EP_STYLE['bmax'][2], 'last': EP_STYLE['last'][2]}
    for k in ['asc', 'bmax', 'last']:
        i = ep[k]
        ax.axvline(age[i], color=ecol[k], lw=1.2, alpha=0.6)
        ax.scatter(age[i], h.g.values[i], s=30, c=ecol[k], ec='k', lw=0.6, zorder=5)
    ax.invert_yaxis(); ax.set_ylabel('Magnitude (AB)')
    ax.xaxis.tick_top(); ax.xaxis.set_label_position('top'); ax.set_xlabel('Age (Myr)')
    ax.legend(ncol=3, loc='upper right', framealpha=0.9, handlelength=1.6, columnspacing=1.0)
    titles = {'asc': 'Entering Loop', 'bmax': 'Blue Maximum', 'last': 'Returning'}
    axs = []
    for n, k in enumerate(['asc', 'bmax', 'last']):
        a = fig.add_axes([X0 + n * W / 3, 0.0808, W / 3, 0.3376], sharey=axs[0] if axs else None)
        w, f = seds[k]; m = (w > 2900) & (w < 16000)
        shade_bands(a, binfo, alpha_line=0.35, lw_line=1.0)
        a.plot(w[m], f[m], color='k', lw=0.8, zorder=3)
        a.set_xscale('log'); a.set_xlim(3000, 15000)
        a.xaxis.set_major_locator(FixedLocator([3500, 5000, 7000, 11000]))
        a.xaxis.set_minor_locator(NullLocator())
        a.set_xticklabels(['3500', '5000', '7000', '11000'])
        shadow_label(a, 0.03, 0.94, titles[k], ecol[k], dx=-0.67, dy=-0.68, ha='left', fontsize=8)
        if n == 0:
            a.set_ylabel(r'$F_\lambda$')
        else:
            plt.setp(a.get_yticklabels(), visible=False); a.yaxis.get_offset_text().set_visible(False)
        if n == 1:
            a.set_xlabel(r'Wavelength (${\rm \AA}$)')
        axs.append(a)
    axs[0].set_ylim(0, None)
    fig.savefig(out + '.pdf'); fig.savefig(out + '.png', dpi=150); plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run-dir', required=True); p.add_argument('--grid', required=True)
    p.add_argument('--out-dir', required=True); p.add_argument('--label', default='')
    a = p.parse_args()
    os.makedirs(a.out_dir, exist_ok=True); style()
    h = read_history(a.run_dir); ep = epochs(h)
    filters = sm.load_filters_from_instrument_dir(FILTER_DIR)
    assert [f.name.split('.')[0][-1] for f in filters] == BANDS or len(filters) == 6, [f.name for f in filters]
    binfo = band_info(filters)
    seds, smags = epoch_seds(h, ep, a.grid, filters)

    # ---- check: SED_Model magnitudes vs history, and final-model SED vs MESA SED output
    val = []
    for k, i in ep.items():
        for b in BANDS:
            val.append(dict(epoch=k, model=int(h.model_number[i]), band=b, hist=h[b][i], sed_model=smags[k][b],
                            diff_mmag=1e3 * (smags[k][b] - h[b][i])))
    val = pd.DataFrame(val); val.to_csv(os.path.join(a.out_dir, 'validation_sedmodel_vs_history.csv'), index=False)
    dump = pd.read_csv(os.path.join(a.run_dir, 'SED', 'u_SED.csv'))
    wd, fd = dump.wavelengths.values, dump.fluxes.values
    w, f = seds['last']; nn = min(len(w), len((wd)))
    ok = (fd[:nn] > 0)
    rel = np.abs(f[:nn][ok] / fd[:nn][ok] - 1); wok = w[:nn][ok]
    inr = (wok >= 3000) & (wok <= 15000)          # plotted range
    sed_check = dict(n_points=int(nn), same_wavelength_grid=bool(np.allclose(w[:nn], wd[:nn], rtol=1e-6)),
                     max_rel_diff_all_wavelengths=float(rel.max()),
                     wavelength_of_max_rel_diff_A=float(wok[np.argmax(rel)]),
                     median_rel_diff_all_wavelengths=float(np.median(rel)),
                     max_rel_diff_3000_15000A=float(rel[inr].max()),
                     median_rel_diff_3000_15000A=float(np.median(rel[inr])))

    # ---- epoch SED table
    tab = pd.DataFrame({'wavelength_A': seds['tip'][0]})
    for k in ep: tab[f'Flam_{k}_model{int(h.model_number[ep[k]])}'] = seds[k][1]
    tab.to_csv(os.path.join(a.out_dir, 'epoch_seds.csv'), index=False)

    # ---- numbers quoted in the text
    gr = h.g - h.r
    amp = {b: float(h[b].max() - h[b].min()) for b in BANDS}
    num = {
        'label': a.label, 'grid': a.grid, 'n_history_rows': len(h),
        'model_first': int(h.model_number.iloc[0]), 'model_last': int(h.model_number.iloc[-1]),
        **{f'epoch_{k}_row': int(i) for k, i in ep.items()},
        **{f'epoch_{k}_model': int(h.model_number[i]) for k, i in ep.items()},
        **{f'epoch_{k}_age_Myr': float(h.star_age[i] / 1e6) for k, i in ep.items()},
        **{f'Teff_{k}': float(h.Teff[i]) for k, i in ep.items()},
        **{f'logg_{k}': float(h.log_g[i]) for k, i in ep.items()},
        **{f'g_{k}': float(h.g[i]) for k, i in ep.items()},
        **{f'g_r_{k}': float(gr[i]) for k, i in ep.items()},
        'Teff_min': float(h.Teff.min()), 'Teff_max': float(h.Teff.max()),
        'Teff_swing': float(h.Teff.max() - h.Teff.min()),
        'logg_min': float(h.log_g.min()), 'logg_max': float(h.log_g.max()),
        'g_r_min': float(gr.min()), 'g_r_max': float(gr.max()),
        'Delta_g_r_tip_minus_bmax': float(gr[ep['tip']] - gr[ep['bmax']]),
        'Delta_g_r_full_range': float(gr.max() - gr.min()),
        **{f'peak_A_{k}_raw': peak_wavelength(*seds[k]) for k in ['tip', 'bmax', 'last']},
        **{f'peak_A_{k}_smooth500A': peak_wavelength(*seds[k], smooth_A=500.) for k in ['tip', 'bmax', 'last']},
        **{f'amp_{b}': amp[b] for b in BANDS},
        'amp_g_r': float(gr.max() - gr.min()),
        'u_over_r': amp['u'] / amp['r'], 'u_over_y': amp['u'] / amp['y'],
        'u_over_reddest_of_r_to_y_max': amp['u'] / max(amp[b] for b in 'rizy'),
        'max_abs_sedmodel_minus_history_mmag': float(val.diff_mmag.abs().max()),
        **{f'final_sed_vs_mesa_dump_{kk}': vv for kk, vv in sed_check.items()},
    }
    pd.Series(num).to_csv(os.path.join(a.out_dir, 'blueloop_numbers.csv'), header=['value'])
    fig_cmd(h, ep, seds, binfo, os.path.join(a.out_dir, 'fig_blueloop_cmd'))
    fig_evol(h, ep, seds, binfo, os.path.join(a.out_dir, 'fig_blueloop_evolution'))
    print(json.dumps(num, indent=1, default=float))


if __name__ == '__main__':
    main()
