import csv

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from sed_model.grid import load_grid

from fetch import DATA, ROOT, tsv, votable

GRID = ROOT.parents[1] / "input_data/stellar_models/Kurucz2003all"
BANDS = ("B", "V", "G", "G_BP", "G_RP", "J", "H", "Ks")


def number(row, key):
    value = row.get(key)
    return float(value) if value is not None and value != "" and not np.ma.is_masked(value) else np.nan


def index(files, read, key):
    result = {}
    for path in files:
        for row in read(path.read_bytes()):
            result.setdefault(str(row[key]).strip(), []).append(row | {"file": path.name})
    return result


def hip_separation(star, hip):
    columns = ("RAICRS", "DEICRS", "pmRA", "pmDE")
    ra, dec, pmra, pmdec = (number(hip, key) for key in columns)
    if not np.isfinite([ra, dec, pmra, pmdec]).all():
        return np.nan
    catalog = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, pm_ra_cosdec=pmra*u.mas/u.yr,
                       pm_dec=pmdec*u.mas/u.yr, obstime=Time(1991.25, format="jyear"))

    motion = np.hypot(pmra, pmdec)
    position = catalog.directional_offset_by(np.arctan2(pmra, pmdec)*u.rad, motion*8.75*u.mas)
    target = SkyCoord(float(star["RA_ICRS"])*u.deg, float(star["DE_ICRS"])*u.deg)
    return position.separation(target).arcsec


def cstar(C,x):
    x=np.asarray(x,float)
    f=np.where(x<0.5,1.154360+0.033772*x+0.032277*x**2,
       np.where(x<4.0,1.162004+0.011464*x+0.049255*x**2-0.005879*x**3,1.057572+0.140537*x))
    return C-f

def sig_cstar(G): return 0.0059898+8.817481e-12*G**7.618399


def appendix_calibrations():
    with (DATA / "vega_reference_offsets.csv").open() as stream:
        deltas = {row["band"]: float(row["Delta_mod_002_mmag"]) for row in csv.DictReader(stream)}
    offsets = {"B": -30, "V": -30, "J": 1, "H": -19, "Ks": 17}
    offsets.update({band: -deltas[key]-23
                    for band, key in zip(("G", "G_BP", "G_RP"), ("G", "Gbp", "Grp"))})
    return cstar, sig_cstar, offsets


def save(file, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (ROOT / file).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows({key: "" if isinstance(val, float) and not np.isfinite(val) else val
                          for key, val in row.items()} for row in rows)


def main():
    stars = tsv((DATA / "gbs-catalog.tsv").read_bytes())
    gaia = index(sorted(DATA.glob("gaia-*.xml")), votable, "source_id")
    hip = index([DATA / "hip.tsv"], tsv, "HIP")
    mates = index(sorted(DATA.glob("tmass-match-*.xml")), votable, "source_id")
    tmass = index(sorted(DATA.glob("tmass-*.csv")),
                  lambda data: csv.DictReader(data.decode().splitlines()), "designation")
    grid = load_grid(GRID)
    cstar, sigma, offsets = appendix_calibrations()
    audit = []
    sample = []
    for star in stars:
        sid = star["GaiaDR3"]
        hip_id = star["HIP"].removeprefix("HIP")
        hh = hip.get(hip_id, [])
        gg = gaia.get(sid, [])
        mm = mates.get(sid, [])
        h = hh[0] if len(hh) == 1 else {}
        g = gg[0] if len(gg) == 1 else {}
        m = mm[0] if len(mm) == 1 else {}
        tmass_id = str(m.get("original_ext_source_id", "")).strip()
        tt = tmass.get(tmass_id, [])
        t = tt[0] if len(tt) == 1 else {}

        row = {"hip": star["HIP"], "hd": star["HD"], "name": star["Name"],
               "gaia_dr3_source_id": sid, "ra_j2000_deg": number(star, "RA_ICRS"),
               "dec_j2000_deg": number(star, "DE_ICRS"),
               "diameter_mas": number(star, "ThetaLD"),
               "e_diameter_mas": number(star, "e_ThetaLD"),
               "diameter_bibcode": star["r_ThetaLD"], "diameter_indirect": star["Indirect"],
               "gaia_file": g.get("file", ""), "hip_file": h.get("file", ""),
               "tmass_match_file": m.get("file", ""), "tmass_file": t.get("file", ""),
               "tmass_id": tmass_id, "gaia_match_count": len(gg), "hip_match_count": len(hh),
               "hip_separation_arcsec": hip_separation(star, h),
               "tmass_candidates": number(m, "number_of_neighbours"),
               "tmass_mates": number(m, "number_of_mates"),
               "tmass_separation_arcsec": number(m, "angular_distance"),
               "tmass_xm_flag": number(m, "xm_flag"),
               "tmass_match_count": len(mm), "tmass_psc_count": len(tt)}
        for key, col in {
            "teff_K": "Teff", "e_teff_K": "e_Teff", "logg": "logg", "e_logg": "e_logg",
            "feh": "[Fe/H]", "e_feh": "e_[Fe/H]", "parallax_mas": "Plx",
            "e_parallax_mas": "e_Plx", "Av_mag": "Av",
            "fbol_1e11_W_m2": "FbolAv0", "e_fbol_1e11_W_m2": "e_FbolAv0",
            "fbol_adopted_1e11_W_m2": "Fbol", "e_fbol_adopted_1e11_W_m2": "e_Fbol",
        }.items():
            row[key] = number(star, col)
        row["parallax_origin"] = star["o_Plx"]
        row["gaia_parallax_mas"] = number(g, "parallax")
        row["e_gaia_parallax_mas"] = number(g, "parallax_error")
        plx = row["parallax_mas"]
        row["distance_pc"] = 1000 / plx if plx > 0 else np.nan

        params = tuple(row[k] for k in ("teff_K", "logg", "feh"))
        complete = np.isfinite([row[k] for k in (
            "teff_K", "e_teff_K", "logg", "e_logg", "feh", "e_feh",
            "fbol_1e11_W_m2", "e_fbol_1e11_W_m2", "parallax_mas", "e_parallax_mas",
        )]).all() and plx > 0 and row["fbol_1e11_W_m2"] > 0
        grid_reason = ""
        if not np.isfinite(params).all():
            grid_reason = "missing grid coordinate"
        elif not grid.in_bounds(*params):
            grid_reason = "outside grid axes"
        elif grid.cell_has_empty_nodes(*params, stencil=True):
            grid_reason = "empty node in grid cell or Hermite stencil"
        row["grid_exclusion"] = grid_reason

        gates = [
            ("Direct interferometric diameter", not star["Indirect"] and row["diameter_mas"] > 0),
            ("Required benchmark parameters, parallax and zero-extinction Fbol", complete),
            ("Kurucz2003all bounds and Hermite stencil", not grid_reason),
            ("Distance at most 50 pc", row["distance_pc"] <= 50),
            ("GBS extinction A_V at most 0.02 mag", 0 <= row["Av_mag"] <= 0.02),
        ]
        row["first_exclusion"] = ""
        for label, passed in gates:
            if not passed:
                row["first_exclusion"] = label
                break

        v, bv, e_bv = (number(h, key) for key in ("Vmag", "B-V", "e_B-V"))
        row.update(hip_b_minus_v=bv, e_hip_b_minus_v=e_bv,
                   hip_v_origin=h.get("r_Vmag", ""), hip_bv_origin=h.get("r_B-V", ""),
                   hip_combined=h.get("CombMag", ""), hip_proxy=h.get("Proxy", ""),
                   hip_variability=h.get("VarFlag", ""))
        gmag = number(g, "phot_g_mean_mag")
        color = number(g, "bp_rp")
        excess = number(g, "phot_bp_rp_excess_factor")
        rp_obs = number(g, "phot_rp_n_obs")
        rp_blended = number(g, "phot_rp_n_blended_transits")
        nsigma = float(cstar(excess, color) / sigma(gmag))
        rp_fraction = rp_blended / rp_obs if rp_obs > 0 else np.nan
        blend = abs(nsigma) > 5 and rp_fraction > 0.5
        duplicate = bool(g.get("duplicated_source", False))
        row.update(gaia_corrected_excess_sigma=nsigma, gaia_rp_blend_fraction=rp_fraction,
                   gaia_duplicated=duplicate, gaia_bp_minus_rp=color, gaia_excess=excess,
                   gaia_rp_n_obs=rp_obs, gaia_rp_n_blended=rp_blended)
        row.update({f"tmass_{flag}": t.get(flag, "") for flag in ("ph_qual", "rd_flg", "bl_flg", "cc_flg")})

        def band_result(band, raw, error, checks, saturation=0.0):
            status = next((label for label, passed in checks if not passed), "ok")
            row[f"{band}_catalog_mag"] = raw
            row[f"e_{band}_mag"] = error
            row[f"{band}_quality"] = status
            row[f"{band}_raw_mag"] = raw + saturation if status == "ok" else np.nan
            row[f"{band}_vega0_mag"] = raw + saturation + offsets[band]/1000 if status == "ok" else np.nan

        optical = [
            ("no unique Hipparcos match within 3 arcsec", row["hip_separation_arcsec"] <= 3),
            ("Hipparcos combined, close or high variability", not row["hip_combined"]
             and not row["hip_proxy"] and row["hip_variability"] != "3"),
            ("missing or non-ground Johnson V", np.isfinite(v) and row["hip_v_origin"] == "G"),
        ]
        band_result("V", v, np.nan, optical)
        band_result("B", round(v+bv, 3), np.nan, optical + [
            ("missing, non-ground or imprecise Johnson B-V",
             np.isfinite(bv) and 0 < e_bv <= 0.05 and row["hip_bv_origin"] == "G"),
        ])
        for band, key, threshold in (("G", "g", 2), ("G_BP", "bp", 4), ("G_RP", "rp", 4)):
            mag = number(g, f"phot_{key}_mean_mag")
            snr = number(g, f"phot_{key}_mean_flux_over_error")
            error = (2.5 / np.log(10)) / snr if snr > 0 else np.nan
            sat = -0.09892 + 0.059*gmag - 0.009775*gmag**2 + 0.0004934*gmag**3 if band == "G" and 2 < gmag < 8 else 0.0
            if band == "G":
                row["G_saturation_correction_mag"] = sat
            band_result(band, mag, error, [
                ("no unique Gaia DR3 source ID", len(gg) == 1),
                ("missing or imprecise Gaia photometry", np.isfinite(mag) and 0 < error <= 0.05),
                ("Gaia bright-star saturation cut", gmag > threshold if band == "G" else gmag >= threshold),
                ("duplicate Gaia source", not duplicate),
                ("missing Gaia blend diagnostics", np.isfinite([nsigma, rp_fraction]).all()),
                ("Appendix C Gaia blend criterion", not blend),
            ], saturation=sat)
        for pos, (band, key) in enumerate((("J", "j"), ("H", "h"), ("Ks", "k"))):
            flags = [t.get(col, "").ljust(3)[pos] for col in ("ph_qual", "rd_flg", "bl_flg", "cc_flg")]
            mag, err = number(t, f"{key}_m"), number(t, f"{key}_msigcom")
            band_result(band, mag, err, [
                ("no unique 2MASS PSC counterpart within 2 arcsec",
                 len(mm) == len(tt) == 1 and row["tmass_separation_arcsec"] <= 2),
                ("multiple 2MASS candidates or Gaia mates",
                 row["tmass_candidates"] == 1 and row["tmass_mates"] == 0),
                ("missing or imprecise 2MASS photometry", np.isfinite(mag) and 0 < err <= 0.05),
                ("2MASS photometric quality flag", flags[0] == "A"),
                ("2MASS unreliable saturated or fallback read", flags[1] in ("1", "2")),
                ("2MASS blend or contamination flag", flags[2:] == ["1", "0"]),
            ])
        if not row["first_exclusion"] and not any(row[f"{b}_quality"] == "ok" for b in BANDS):
            row["first_exclusion"] = "No band passes photometric quality"
        audit.append(row)
        if not row["first_exclusion"]:
            sample.append(row)
    save("sample.csv", sample)
    save("selection_audit.csv", audit)


if __name__ == "__main__":
    main()
