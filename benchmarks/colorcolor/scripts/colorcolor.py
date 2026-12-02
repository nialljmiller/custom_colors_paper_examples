import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import linregress

ROOT = Path(__file__).resolve().parents[1]
BC_SCRIPT = ROOT.parent / "bc/scripts/bolometric_corrections.py"
sys.path.insert(0, str(BC_SCRIPT.parent))
from bolometric_corrections import (APPENDIX, GRID_PATH, SAMPLE, appendix_module,
                                    filters, load_grid, plt, synthetic)

COLORS = {
    "B_minus_V": ("B", "V", r"$B-V$"),
    "V_minus_Ks": ("V", "Ks", r"$V-K_s$"),
    "BP_minus_RP": ("G_BP", "G_RP", r"$G_{\rm BP}-G_{\rm RP}$"),
    "G_minus_Ks": ("G", "Ks", r"$G-K_s$"),
    "J_minus_H": ("J", "H", r"$J-H$"),
    "H_minus_Ks": ("H", "Ks", r"$H-K_s$"),
}
PLANES = [("V_minus_Ks", "B_minus_V"), ("G_minus_Ks", "BP_minus_RP"),
          ("H_minus_Ks", "J_minus_H")]
CONVENTIONS = ("raw", "vega0")
PERTURBATIONS = ("teff_minus", "teff_plus", "feh_minus", "feh_plus")


def synth_colors(photometry):
    return {color: photometry.get(f"{b1}_M_synth_at_1_Rsun", np.nan)
            - photometry.get(f"{b2}_M_synth_at_1_Rsun", np.nan)
            for color, (b1, b2, _) in COLORS.items()}


def calculate(grid, band_filters):
    sample = pd.read_csv(SAMPLE, dtype={"gaia_dr3_source_id": "string", "tmass_id": "string"})
    rows = []
    for row in sample.to_dict("records"):
        teff, logg, feh = (row[key] for key in ("teff_K", "logg", "feh"))
        sigma_t, sigma_feh = row["e_teff_K"], row["e_feh"]
        models = {
            "central": (teff, logg, feh),
            "teff_minus": (teff - sigma_t, logg, feh),
            "teff_plus": (teff + sigma_t, logg, feh),
            "feh_minus": (teff, logg, feh - sigma_feh),
            "feh_plus": (teff, logg, feh + sigma_feh),
        }
        colors_at = {}
        for label, coordinates in models.items():
            phot, status = synthetic(grid, band_filters, *coordinates)
            row[f"{label}_grid_status"] = status
            if label == "central" and status != "ok":
                raise RuntimeError(f"Task 0 grid cut failed for {row['hip']}: {status}")
            colors_at[label] = synth_colors(phot)
        for color, (b1, b2, _) in COLORS.items():
            model = colors_at["central"][color]
            row[f"{color}_synth_mag"] = model
            for label in PERTURBATIONS:
                row[f"{color}_delta_synth_{label}_mag"] = colors_at[label][color] - model
            for conv in CONVENTIONS:
                observed = row[f"{b1}_{conv}_mag"] - row[f"{b2}_{conv}_mag"]
                row[f"{color}_obs_{conv}_mag"] = observed
                row[f"{color}_resid_{conv}_mag"] = model - observed
        rows.append(row)
    return pd.DataFrame(rows)


def reference_sequence(grid, band_filters):
    rows = []
    for teff in range(3500, 7251, 25):
        phot, status = synthetic(grid, band_filters, teff, 4.5, 0.0)
        if status != "ok":
            raise RuntimeError(f"Reference sequence grid coverage failed at {teff}: {status}")
        rows.append({"teff_K": teff, "logg": 4.5, "feh": 0.0, **synth_colors(phot)})
    return pd.DataFrame(rows)


def statistics(data):
    rows = []
    for color in COLORS:
        for conv in CONVENTIONS:
            key = f"{color}_resid_{conv}_mag"
            valid = data.dropna(subset=[key])
            residual = valid[key]
            fit = linregress(valid.teff_K / 1000, residual)
            rows.append({
                "color": color, "convention": conv, "N": len(valid),
                "median_mag": residual.median(), "rms_mag": np.sqrt(np.mean(residual**2)),
                "max_abs_mag": residual.abs().max(), "slope_mag_per_1000K": fit.slope,
                "slope_stderr_mag_per_1000K": fit.stderr,
            })
    return pd.DataFrame(rows)


def plot(data, reference):
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 1, figsize=(3.4, 7.15))
    for ax, (x, y) in zip(axes, PLANES):
        keys = [f"{color}_obs_{conv}_mag" for color in (x, y) for conv in CONVENTIONS]
        valid = data.dropna(subset=keys)
        ax.plot(reference[x], reference[y], linestyle="--", color="0.38", linewidth=0.8,
                label="Solar dwarf sequence", zorder=1)
        for conv, style, color, fill, name in (
            ("raw", ":", "#536879", "none", "Catalog convention"),
            ("vega0", "-", "#1d6687", "#1d6687", "Vega = 0"),
        ):
            xc, yc = f"{x}_obs_{conv}_mag", f"{y}_obs_{conv}_mag"
            xs, ys = f"{x}_synth_mag", f"{y}_synth_mag"
            for star in valid.to_dict("records"):
                ax.plot([star[xs], star[xc]], [star[ys], star[yc]], style,
                        linewidth=0.65, color=color, alpha=0.65, zorder=2)
            ax.scatter(valid[xc], valid[yc], s=16, facecolor=fill, edgecolor=color,
                       linewidth=0.7, label=name, zorder=4 if conv == "raw" else 3)
        ax.scatter(valid[xs], valid[ys], s=20, marker="x", color="#a3472a", linewidth=0.9,
                   label="Synthetic", zorder=5)

        for idx, color in enumerate((x, y)):
            values = valid[[f"{color}_synth_mag", *(f"{color}_obs_{c}_mag" for c in CONVENTIONS)]]
            low, high = values.min().min(), values.max().max()
            pad = 0.12 * (high - low)
            (ax.set_xlim if idx == 0 else ax.set_ylim)(low - pad, high + pad)
        ax.set_xlabel(COLORS[x][2] + " (mag)")
        ax.set_ylabel(COLORS[y][2] + " (mag)")
        ax.set_title(f"{len(valid)} stars", fontsize=8, loc="left", pad=3)
        ax.spines[["top", "right"]].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    order = [1, 2, 3, 0]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper center",
               bbox_to_anchor=(0.52, 0.999), ncol=2, frameon=False, fontsize=7,
               columnspacing=1, handletextpad=0.4)
    fig.subplots_adjust(left=0.22, right=0.97, bottom=0.07, top=0.925, hspace=0.57)
    fig.savefig(ROOT.parents[1] / "figures/benchmark_colorcolor.pdf")
    plt.close(fig)


def main():
    grid = load_grid(GRID_PATH)
    band_filters = filters(grid.wavelengths)
    data = calculate(grid, band_filters)
    reference = reference_sequence(grid, band_filters)
    stats = statistics(data)
    data.to_csv(ROOT / "colorcolor.csv", index=False, float_format="%.10g")
    stats.to_csv(ROOT / "stats.csv", index=False, float_format="%.8g")
    reference.to_csv(ROOT / "dwarf_sequence.csv", index=False, float_format="%.10g")
    plot(data, reference)


if __name__ == "__main__":
    main()
