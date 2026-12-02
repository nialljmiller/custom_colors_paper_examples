from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sed_model.cc_api import cc_api as cc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT.parent / "bc/scripts"))
from bolometric_corrections import GRID_PATH, appendix_module, filters, load_grid
sys.path.insert(0, str(ROOT.parent / "sample/scripts"))
from fetch import votable


def main():
    bands = filters(load_grid(GRID_PATH).wavelengths)
    xp_rows = []
    appendix = appendix_module()
    profiles = {label: appendix.read_filter(path) for label, _, path in appendix.FILTERS}
    for xp in votable((ROOT / "xp.xml").read_bytes()):

        wave = np.arange(336., 1020.1, 2.) * 10
        flux = np.asarray(xp["flux"], dtype=float) * 100
        assert len(wave) == len(flux) and np.isfinite(flux).all()
        row = {"source_id": xp["source_id"]}
        for name, label in (("B","B"), ("V","V"), ("G_BP","Gbp"), ("G_RP","Grp")):
            fw, raw, _ = profiles[label]
            covered = (fw >= wave.min()) & (fw <= wave.max())
            coverage = cc.trapz(fw[covered], (fw*raw)[covered])/cc.trapz(fw,fw*raw)
            row[f"{name}_coverage"] = coverage
            if coverage >= 0.99:
                mag, _, ierr = cc.synthetic_magnitude(wave, flux, *bands[name])
                assert ierr == 0
                row[f"{name}_mag"] = mag
        row["B_minus_V"] = row.get("B_mag",np.nan) - row.get("V_mag",np.nan)
        row["BP_minus_RP"] = row.get("G_BP_mag",np.nan) - row.get("G_RP_mag",np.nan)
        xp_rows.append(row)
    pd.DataFrame(xp_rows).to_csv(ROOT/"xp_colors.csv",index=False)


if __name__ == "__main__":
    main()
