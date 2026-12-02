from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import linregress

ROOT = Path(__file__).resolve().parents[1]
COLOR_SCRIPT = ROOT.parent / "colorcolor/scripts/colorcolor.py"
sys.path.insert(0, str(COLOR_SCRIPT.parent))
from colorcolor import (APPENDIX, BC_SCRIPT, COLORS, CONVENTIONS, GRID_PATH, SAMPLE,
                        appendix_module, filters, load_grid, plt, synth_colors, synthetic)

SELECTED = ("V_minus_Ks", "BP_minus_RP", "B_minus_V")
TEMPERATURES = np.arange(3500.0, 8000.1, 25.0)
RELATIONS = [(4.5, 0.0, "#225d83", "-"), (4.5, -1.0, "#225d83", "--"),
             (2.5, 0.0, "#a3562a", "-"), (2.5, -1.0, "#a3562a", "--")]


def color_relation(grid, band_filters, logg, feh):
    def evaluate(teff):
        phot, status = synthetic(grid, band_filters, teff, logg, feh)
        return synth_colors(phot), status

    return evaluate


def curve(evaluate):
    rows = []
    for teff in TEMPERATURES:
        colors, status = evaluate(teff)
        rows.append({"teff_K": teff, "grid_status": status,
                     **{color: colors[color] for color in SELECTED}})
    return pd.DataFrame(rows)


def invert(evaluate, scanned, color, observed):
    if not np.isfinite(observed):
        return np.nan, "no usable observed color", []
    differences = scanned[color].to_numpy() - observed
    roots = list(TEMPERATURES[np.isclose(differences, 0, rtol=0, atol=1e-12)])
    for i, (low, high) in enumerate(zip(differences[:-1], differences[1:])):
        if np.isfinite([low, high]).all() and low * high < 0:
            root = brentq(lambda t: evaluate(t)[0][color] - observed,
                          TEMPERATURES[i], TEMPERATURES[i+1], xtol=1e-6)
            if not any(abs(root - other) < 1e-4 for other in roots):
                roots.append(root)
    roots.sort()
    if len(roots) == 1:
        return roots[0], "ok", roots
    if roots:
        return np.nan, "multiple solutions", roots
    return np.nan, "no root in covered 3500–8000 K intervals", []


def calculate(grid, band_filters):
    sample = pd.read_csv(SAMPLE, dtype={"gaia_dr3_source_id": "string", "tmass_id": "string"})
    rows = []
    for row in sample.to_dict("records"):
        evaluate = color_relation(grid, band_filters, row["logg"], row["feh"])
        models, status = evaluate(row["teff_K"])
        if status != "ok":
            raise RuntimeError(f"Task 0 grid cut failed for {row['hip']}: {status}")
        has_photometry = any(
            np.isfinite([row[f"{band}_raw_mag"] for band in COLORS[color][:2]]).all()
            for color in SELECTED)
        scanned = curve(evaluate) if has_photometry else None
        if scanned is not None:
            row["inverse_scan_valid_points"] = int(scanned.grid_status.eq("ok").sum())
        for color in SELECTED:
            a, b, _ = COLORS[color]
            row[f"{color}_synth_mag"] = models[color]
            for conv in CONVENTIONS:
                key = f"{color}_{conv}"
                obs = row[f"{a}_{conv}_mag"] - row[f"{b}_{conv}_mag"]
                row[f"{key}_observed_mag"] = obs
                row[f"{key}_delta_color_mag"] = models[color] - obs
                inferred, status, roots = invert(evaluate, scanned, color, obs)
                row[f"{key}_inverse_status"] = status
                row[f"{key}_inverse_roots_K"] = " | ".join(f"{root:.6f}" for root in roots)
                row[f"{key}_inferred_teff_K"] = inferred
                row[f"{key}_delta_teff_K"] = inferred - row["teff_K"]
                row[f"{key}_inverse_color_error_mag"] = (
                    evaluate(inferred)[0][color] - obs if np.isfinite(inferred) else np.nan)
        rows.append(row)
    return pd.DataFrame(rows)


def statistics(data):
    rows = []
    for color in SELECTED:
        for convention in CONVENTIONS:
            for quantity, unit in (("color", "mag"), ("teff", "K")):
                col = f"{color}_{convention}_delta_{quantity}_{unit}"
                valid = data.dropna(subset=[col])
                residual = valid[col]
                fit = linregress(valid["teff_K"] / 1000, residual)
                rows.append({
                    "color": color, "convention": convention, "residual_quantity": quantity,
                    "unit": unit, "N": len(valid), "median": residual.median(),
                    "rms": np.sqrt(np.mean(residual**2)), "max_abs": residual.abs().max(),
                    "slope_per_1000K": fit.slope, "slope_stderr_per_1000K": fit.stderr,
                })
    return pd.DataFrame(rows)


def references(grid, band_filters):
    return pd.concat([
        curve(color_relation(grid, band_filters, logg, feh)).assign(logg=logg, feh=feh)
        for logg, feh, _, _ in RELATIONS
    ], ignore_index=True)


def figure(data, refs):
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 1, figsize=(3.4, 5.1), sharex=True)
    for ax, color in zip(axes, SELECTED[:2]):
        for logg, feh, ink, style in RELATIONS:
            seq = refs[(refs.logg == logg) & (refs.feh == feh)]
            label = f"{'Dwarf' if logg == 4.5 else 'Giant'}, {'0' if feh == 0 else '−1'}"
            ax.plot(seq.teff_K, seq[color], style, color=ink, linewidth=0.9, label=label)
        corrected = f"{color}_vega0_observed_mag"
        valid = data.dropna(subset=[corrected])
        ax.scatter(valid.teff_K, valid[corrected], s=13, color="#161616",
                   linewidth=0, label="Vega = 0", zorder=3)
        ax.scatter(valid.teff_K, valid[f"{color}_raw_observed_mag"], s=19, facecolor="none",
                   edgecolor="#161616", linewidth=0.55, label="Catalog convention", zorder=4)
        ax.set_title(f"{len(valid)} stars", loc="left", fontsize=8, pad=3)
        ax.set_ylabel(COLORS[color][2] + " (mag)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlabel(r"Empirical $T_{\rm eff}$ (K)")
    axes[-1].set_xlim(3450, 8050)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, title="[M/H] for model curves", title_fontsize=7,
               loc="upper center", bbox_to_anchor=(0.53, 0.998), ncol=2,
               frameon=False, fontsize=7, columnspacing=1.2, handletextpad=0.45)
    fig.subplots_adjust(left=0.20, right=0.97, bottom=0.10, top=0.82, hspace=0.28)
    fig.savefig(ROOT.parents[1] / "figures/benchmark_color_teff.pdf")
    plt.close(fig)


def main():
    grid = load_grid(GRID_PATH)
    band_filters = filters(grid.wavelengths)
    data = calculate(grid, band_filters)
    refs = references(grid, band_filters)
    stats = statistics(data)
    data.to_csv(ROOT / "teff.csv", index=False, float_format="%.10g")
    stats.to_csv(ROOT / "stats.csv", index=False, float_format="%.8g")
    refs.to_csv(ROOT / "reference_relations.csv", index=False, float_format="%.10g")
    figure(data, refs)


if __name__ == "__main__":
    main()
