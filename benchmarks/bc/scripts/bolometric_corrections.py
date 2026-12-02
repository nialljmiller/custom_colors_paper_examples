import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import R_sun
from scipy.stats import linregress
from sed_model.cc_api import cc_api as cc, colors_def, bolometric
from sed_model.grid import load_grid

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT.parents[1]
SAMPLE = ROOT.parent / "sample/sample.csv"
APPENDIX = ARCHIVE / "calspec/synphot_pipeline.py"
GRID_PATH = ARCHIVE / "input_data/stellar_models/Kurucz2003all"
BANDS = {
    "B": "B", "V": "V", "G": "G", "Gbp": "G_BP", "Grp": "G_RP",
    "J_2mass": "J", "H_2mass": "H", "Ks_2mass": "Ks",
}
SYSTEMS = [("Johnson", ("B", "V")), ("Gaia DR3", ("G", "G_BP", "G_RP")),
           ("2MASS", ("J", "H", "Ks"))]
CONVENTIONS = ("raw", "vega0")
LABELS = {"G_BP": r"$G_{\rm BP}$", "G_RP": r"$G_{\rm RP}$", "Ks": r"$K_s$"}
SIGMA_V_NOMINAL = 0.01


def appendix_module():
    spec = importlib.util.spec_from_file_location("appendix_c", APPENDIX)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.VEGA_SED = (APPENDIX.parent / module.VEGA_SED).resolve()
    module.FILTERS = [(label, col, (APPENDIX.parent / path).resolve())
                      for label, col, path in module.FILTERS]
    return module


def filters(wave):
    appendix = appendix_module()
    vega_wave, vega_flux = appendix.read_vega()
    result = {}
    for label, _, path in appendix.FILTERS:
        w, t, detector = appendix.read_filter(path)
        covered = (w >= wave.min()) & (w <= wave.max())
        coverage = cc.trapz(w[covered], (w*t)[covered]) / cc.trapz(w, w*t)
        if coverage < 0.99:
            raise RuntimeError(f"Insufficient Kurucz wavelength coverage for {label}: {coverage}")
        effective = appendix.apply_detector_type(w, t, detector)
        zp, ierr = cc.vega_zero_point(vega_wave, vega_flux, w, effective)
        if ierr != 0:
            raise RuntimeError(f"Fortran Vega zero point failed for {label}: {ierr}")
        vega_mag, _, ierr = cc.synthetic_magnitude(vega_wave, vega_flux, w, effective, zp)
        if ierr != 0 or abs(vega_mag) > 1e-10:
            raise RuntimeError(f"Vega self-check failed for {label}: {vega_mag}")
        result[BANDS[label]] = (w, effective, zp)
    return result


def synthetic(grid, bands, teff, logg, feh):
    coordinates = teff, logg, feh
    if not grid.in_bounds(*coordinates):
        return {}, "outside grid axes"
    if grid.cell_has_empty_nodes(*coordinates, stencil=True):
        return {}, "empty grid node in Hermite stencil"
    wave = grid.wavelengths
    surface, ierr = cc.interp_sed_hermite_bounded(
        *coordinates, grid.teff_grid, grid.logg_grid, grid.meta_grid,
        grid.flux_fortran, wave)
    if ierr != 0:
        raise RuntimeError(f"Fortran Hermite interpolation failed: {coordinates}, {ierr}")
    flux = cc.dilute_flux(surface, R_sun.cgs.value, (10 * u.pc).to_value(u.cm))
    fbol, mbol, ierr = cc.bolometric(wave, flux)
    if ierr != 0 or not np.isfinite(mbol):
        raise RuntimeError(f"Fortran synthetic bolometric magnitude failed: {coordinates}, {ierr}")
    result = {"Mbol_synth_at_1_Rsun": mbol, "Fbol_synth_at_1_Rsun_cgs": fbol}
    for band, (w, t, zp) in bands.items():
        mag, _, ierr = cc.synthetic_magnitude(wave, flux, w, t, zp)
        if ierr != 0 or not np.isfinite(mag):
            raise RuntimeError(f"Fortran synthetic magnitude failed: {coordinates}, {band}, {ierr}")
        result[f"{band}_M_synth_at_1_Rsun"] = mag
        result[f"{band}_bc_synth"] = mbol - mag
    return result, "ok"


def compute():
    data = pd.read_csv(SAMPLE, dtype={"gaia_dr3_source_id": "string", "tmass_id": "string"})
    grid = load_grid(GRID_PATH)
    band_filters = filters(grid.wavelengths)
    f0 = float(colors_def.f_bol_zero_point)
    cgs_unit = u.erg / u.s / u.cm**2
    factor = (1e-11 * u.W / u.m**2).to_value(cgs_unit)
    rows = []
    for row in data.to_dict("records"):
        teff, logg, feh, sigma_t = (row[k] for k in ("teff_K", "logg", "feh", "e_teff_K"))
        central, status = synthetic(grid, band_filters, teff, logg, feh)
        if status != "ok":
            raise RuntimeError(f"Task 0 grid screen did not catch {row['hip']}: {status}")
        minus, row["Teff_minus_status"] = synthetic(grid, band_filters, teff-sigma_t, logg, feh)
        plus, row["Teff_plus_status"] = synthetic(grid, band_filters, teff+sigma_t, logg, feh)
        row.update(central)
        flux = row["fbol_1e11_W_m2"] * factor
        mbol = -2.5 * np.log10(flux / f0)
        check, ierr = bolometric.bolometric_magnitude(flux)
        if ierr != 0 or not np.isclose(check, mbol, rtol=0, atol=1e-10):
            raise RuntimeError("Observed mbol disagrees with the Fortran kernel")
        e_mbol = 2.5 / np.log(10) * row["e_fbol_1e11_W_m2"] / row["fbol_1e11_W_m2"]
        row.update(fbol_observed_cgs=flux, fbol_zero_point_cgs=f0,
                   mbol_observed=mbol, e_mbol_observed=e_mbol)
        for band in BANDS.values():
            key = f"{band}_bc_synth"
            for label, values in (("minus", minus), ("plus", plus)):
                row[f"{band}_delta_synth_Teff_{label}"] = values.get(key, np.nan) - central[key]
            if row[f"{band}_quality"] != "ok":
                continue
            sigma_mag = row[f"e_{band}_mag"]
            known_mag = row["e_hip_b_minus_v"] if band == "B" else sigma_mag
            row[f"{band}_sigma_bc_from_available_errors"] = np.hypot(
                e_mbol, known_mag if np.isfinite(known_mag) else 0)
            if band == "V":
                sigma_mag = SIGMA_V_NOMINAL
            elif band == "B":
                sigma_mag = np.hypot(SIGMA_V_NOMINAL, known_mag)
            row[f"{band}_sigma_mag_used"] = sigma_mag
            row[f"{band}_sigma_bc_observed"] = np.hypot(e_mbol, sigma_mag)
            for conv in CONVENTIONS:
                observed = mbol - row[f"{band}_{conv}_mag"]
                row[f"{band}_bc_observed_{conv}"] = observed
                row[f"{band}_delta_bc_{conv}"] = central[key] - observed
        rows.append(row)
    return pd.DataFrame(rows)


def statistics(data):
    rows = []
    for band in BANDS.values():
        for convention in CONVENTIONS:
            name = f"{band}_delta_bc_{convention}"
            part = data.dropna(subset=[name])
            residual = part[name]
            fit = linregress(part["teff_K"] / 1000, residual)
            rows.append(dict(band=band, convention=convention, N=len(part),
                             median_mag=residual.median(),
                             rms_mag=np.sqrt(np.mean(residual**2)),
                             max_abs_mag=residual.abs().max(),
                             slope_mag_per_1000K=fit.slope,
                             slope_stderr_mag_per_1000K=fit.stderr))
    return pd.DataFrame(rows)


def figure(data):
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 1, figsize=(3.4, 6.1), sharex=True, sharey=True)
    colors = ("#225ea8", "#b34700", "#178153")
    shapes = ("o", "s", "^")
    for ax, (system, bands) in zip(axes, SYSTEMS):
        ax.axhline(0, color="0.55", linewidth=0.6)
        for band, color, shape in zip(bands, colors, shapes):
            part = data.dropna(subset=[f"{band}_delta_bc_raw"])
            x = part["teff_K"]
            ax.scatter(x, part[f"{band}_delta_bc_raw"], s=12, linewidths=0.6, marker=shape,
                       facecolors="none", edgecolors=color, alpha=0.75)
            ax.scatter(x, part[f"{band}_delta_bc_vega0"], s=10, linewidths=0, marker=shape,
                       color=color, label=LABELS.get(band, band), alpha=0.8)
        ax.set_title(system, fontsize=8, loc="left", pad=3)
        ax.set_ylabel(r"$\Delta$BC (mag)")
        ax.legend(frameon=False, fontsize=7, loc="best", ncol=3,
                  handletextpad=0.15, columnspacing=0.35)
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlabel(r"$T_{\rm eff}$ (K)")
    fig.text(0.57, 0.986, "Open  catalog ZP     Filled  Vega = 0", ha="center", va="top", fontsize=7)
    fig.subplots_adjust(left=0.20, right=0.97, top=0.93, bottom=0.08, hspace=0.29)
    fig.savefig(ROOT.parents[1] / "figures/benchmark_delta_bc.pdf")
    plt.close(fig)


def main():
    data = compute()
    stats = statistics(data)
    data.to_csv(ROOT / "bc.csv", index=False, float_format="%.10g")
    stats.to_csv(ROOT / "stats.csv", index=False, float_format="%.8g")
    figure(data)


if __name__ == "__main__":
    main()
