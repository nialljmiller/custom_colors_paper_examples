"""Extinction law / R_V sweep (Section 3.6 mismatched-law numbers).
Same grid, filters, Vega system and node selection as make_extinction_coefficients.py (log g = 4.5 dwarfs, 3500-30000 K).
SED_Model 0.4.9: sed_model.make_extinction_model reddens the SED, run_forward integrates through the Custom Colors Fortran (cc_api).
Output: ext_law_sweep_coeffs.csv with A_X = m_X(A_V) - m_X(0) for every law/R_V/A_V/Teff node."""
import numpy as np, pandas as pd, sed_model
print("sed_model", sed_model.__version__)
D = "../input_data"
grid = sed_model.load_grid(f"{D}/stellar_models/Kurucz2003all")
vega = f"{D}/stellar_models/vega_flam.csv"
fl = [f for f in sed_model.load_filters_from_instrument_dir(f"{D}/filters/GAIA/GAIA", vega_sed_path=vega) if f.name in ("G", "Gbp", "Grp")]
fl += [f for f in sed_model.load_filters_from_instrument_dir(f"{D}/filters/Generic/Johnson", vega_sed_path=vega) if f.name in ("B", "V")]
R, d = 6.957e10, 10 * sed_model.PC_TO_CM
configs = [(l, 3.1) for l in ("ccm89", "odonnell94", "fitzpatrick99", "fm07", "gordon23", "g03_smcbar", "g03_lmcavg")]
configs += [(l, rv) for l in ("ccm89", "fitzpatrick99", "gordon23") for rv in (2.5, 4.0, 5.0)]
AVS = (1.0, 3.0)
ext = {(l, rv, av): sed_model.make_extinction_model(enabled=True, law=l, r_v=rv, a_v=av) for l, rv in configs for av in AVS}
rows = []
logg, tmax = 4.5, 30000
for T in grid.teff_grid[grid.teff_grid <= tmax]:
    r0 = sed_model.run_forward(T, logg, 0.0, R, d, grid, fl, mag_system="Vega")
    if r0.nearest_grid_distance > 1e-9 or r0.clamped: continue
    for (l, rv, av), em in ext.items():
        r = sed_model.run_forward(T, logg, 0.0, R, d, grid, fl, mag_system="Vega", extinction=em)
        row = dict(Teff=T, logg=logg, law=l, R_V=rv, AV_in=av)
        for b in r0.magnitudes: row[f"A_{b}"] = r.magnitudes[b] - r0.magnitudes[b]
        rows.append(row)
pd.DataFrame(rows).to_csv("ext_law_sweep_coeffs.csv", index=False)
print(len(rows), "rows")
