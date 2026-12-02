"""Draw fig_extinction_coefficients.pdf from ext_coeffs_sedmodel.csv.

Top: A_X/A_V versus Teff for Gaia G, BP, RP and Johnson V (log g = 4.5) at
A_V = 1 (solid) and A_V = 3 (dashed); open circles mark 5750 K.
Bottom: A_X - A_V k_X(5750 K). Made with Matplotlib 3.11.2.
"""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    'axes.labelsize': 8.5, 'axes.linewidth': 0.6, 'axes.spines.right': False,
    'axes.spines.top': False, 'axes.titlelocation': 'left', 'axes.titlesize': 8.5,
    'figure.dpi': 200.0, 'font.family': ['serif'], 'font.size': 8.5,
    'legend.fontsize': 7.5, 'legend.frameon': False, 'lines.linewidth': 1.2,
    'mathtext.fontset': 'dejavuserif', 'patch.linewidth': 0.6, 'pdf.fonttype': 42,
    'ps.fonttype': 42, 'savefig.bbox': 'tight', 'savefig.dpi': 300.0,
    'xtick.labelsize': 7.0, 'xtick.major.size': 3.0, 'xtick.major.width': 0.6,
    'ytick.labelsize': 7.0, 'ytick.major.size': 3.0, 'ytick.major.width': 0.6,
})

ak = pd.read_csv("ext_coeffs_sedmodel.csv")
dw = ak[ak.logg == 4.5].sort_values("Teff")
bands = [("G", r"$G$", "#222222"), ("Gbp", r"$G_{\rm BP}$", "#1f6fb4"),
         ("Grp", r"$G_{\rm RP}$", "#c0392b"), ("V", r"Johnson $V$", "#8e44ad")]
T = dw.Teff.values
iref = np.argmin(abs(T - 5750))

fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.4, 4.3), sharex=True, gridspec_kw=dict(hspace=0.08))
for b, lab, c in bands:
    k1 = dw[b + "_k1"].values
    k3 = dw[b + "_k3"].values
    a1.plot(T, k1, color=c, lw=1.4, label=lab)
    a1.plot(T, k3, color=c, lw=1.0, ls="--")
    a1.plot(T[iref], k1[iref], "o", color=c, ms=3.5, mfc="white", mew=1.0, zorder=5)
    a2.plot(T, (k1 - k1[iref]), color=c, lw=1.4)
    a2.plot(T, (k3 - k1[iref]) * 3.0, color=c, lw=1.0, ls="--")
a1.set_xscale("log")
a1.set_ylabel(r"$A_X/A_V$")
a1.legend(loc="center right", bbox_to_anchor=(1.0, 0.36), ncol=2, frameon=False,
          handlelength=1.6, columnspacing=0.9)
a2.legend([Line2D([], [], color="k", lw=1.4), Line2D([], [], color="k", lw=1.0, ls="--")],
          [r"$A_V=1$", r"$A_V=3$"], loc="upper left", frameon=False, handlelength=2.2)
a2.axhline(0, color="0.6", lw=0.6, zorder=0)
a2.set_ylabel(r"$A_X - A_V\,k_X(5750\,\mathrm{K})$ (mag)")
a2.set_xlabel(r"$T_{\rm eff}$ (K)")
a2.set_xticks([4000, 6000, 10000, 20000, 30000])
a2.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
a2.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
for ax in (a1, a2):
    ax.margins(x=0.02)
fig.savefig("fig_extinction_coefficients.pdf", bbox_inches="tight")
