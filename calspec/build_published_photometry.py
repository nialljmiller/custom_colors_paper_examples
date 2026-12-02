"""Build published_photometry.csv, the catalogue photometry used by synphot_pipeline.py.

Input:  published_photometry_literature.csv (written by published_photometry_literature.py);
        its calspec_prefix, simbad_name, sptype and Teff_lit columns are kept.
Gaia DR3 G, G_BP, G_RP: nearest gaia_source match (MAST cone search, J2000 after proper motion, < 1 arcsec).
2MASS J, H, Ks: nearest TIC v8.2 match (MAST cone search, < 2 arcsec).
V and B-V: the STScI CALSPEC table; V_err and B_V_err are set to 0.010 mag.
Requires network access to mast.stsci.edu, cds.unistra.fr and www.stsci.edu.
Output: published_photometry.csv
"""
import shutil, os
import numpy as np
import pandas as pd
import requests
import json
import io
import glob
from astropy.io import fits

C = ""
pub = pd.read_csv(C + "published_photometry_literature.csv")

names = {
    "alpha_lyr": "alf Lyr", "bd_17d4708": "BD+17 4708", "g191b2b": "G191-B2B",
    "gd71": "GD 71", "gd153": "GD 153", "hz43": "HZ 43",
    "feige110": "Feige 110", "feige34": "Feige 34", "p330e": "GSC 02581-02323",
    "p177d": "GSC 03493-00432", "hd209458": "HD 209458",
    "18sco": "18 Sco", "16cygb": "16 Cyg B", "109vir": "109 Vir",
    "10lac": "10 Lac", "vb8": "VB 8", "2m003618": "2MASS J00361617+1821104"
}

import urllib.parse, re

def sesame(name):
    u = "https://cds.unistra.fr/cgi-bin/nph-sesame/-oxIF/SNV?" + urllib.parse.quote(name)
    r = requests.get(u, timeout=60)
    x = r.text
    g = lambda tag: (re.search(rf"<{tag}>(.*?)</{tag}>", x, re.S) or [None, None])[1]
    ids = re.findall(r"<alias>(.*?)</alias>", x)
    mags = {m.group(1): float(m.group(2)) for m in re.finditer(r'<mag band="(\w+)">\s*<v>([-\d.]+)</v>', x)}
    return dict(ra=g("jradeg"), dec=g("jdedeg"), oname=g("oname"),
                gaia=next((a for a in ids if a.startswith("Gaia DR3")), None),
                pmra=None, B=mags.get("B"), V=mags.get("V"), G=mags.get("G"),
                J=mags.get("J"), H=mags.get("H"), K=mags.get("K"), status=r.status_code)

res = {}
for k, n in names.items():
    try:
        res[k] = sesame(n)
    except Exception as e:
        res[k] = {"err": str(e)[-100:]}
ses = pd.DataFrame(res).T

def mast_lookup(name):
    req = {"service": "Mast.Name.Lookup", "params": {"input": name, "format": "json"}, "format": "json"}
    r = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(req)}, timeout=60)
    j = r.json()
    rr = j.get("resolvedCoordinate") or []
    return (rr[0]["ra"], rr[0]["decl"], rr[0].get("resolver"), rr[0].get("canonicalName")) if rr else (None, None, None, None)

coords = {}
for k, n in names.items():
    try:
        coords[k] = mast_lookup(n)
    except Exception as e:
        coords[k] = ("ERR", str(e)[-80:], None, None)
cd = pd.DataFrame(coords, index=["ra", "dec", "resolver", "canonical"]).T

def mast(service, ra, dec, radius_deg, columns="*"):
    req = {"service": service, "params": {"ra": ra, "dec": dec, "radius": radius_deg, "columns": columns},
           "format": "json", "pagesize": 2000, "page": 1}
    r = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(req)}, timeout=120)
    r.raise_for_status()
    j = r.json()
    return pd.DataFrame(j.get("data", []))

rows = []
for k, (ra, dec, _, canon) in cd.iterrows():
    ra, dec = float(ra), float(dec)
    row = {"star": k}
    try:
        g = mast("Mast.Catalogs.GaiaDR3.Cone", ra, dec, 40/3600)
        for c in ["ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
                  "phot_g_mean_flux_over_error", "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error"]:
            g[c] = pd.to_numeric(g[c], errors="coerce")
        pmra = g.pmra.fillna(0)
        pmdec = g.pmdec.fillna(0)
        d0 = g.dec - pmdec * 16 / 3.6e6
        r0 = g.ra - pmra * 16 / 3.6e6 / np.cos(np.radians(g.dec))
        sep = np.hypot((r0 - ra) * np.cos(np.radians(dec)), d0 - dec) * 3600
        i = int(np.argmin(sep))
        row.update(gaia_id=g.source_id.iloc[i], gaia_sep=sep.iloc[i],
                   G=g.phot_g_mean_mag.iloc[i], BP=g.phot_bp_mean_mag.iloc[i], RP=g.phot_rp_mean_mag.iloc[i],
                   G_err=1.0857/g.phot_g_mean_flux_over_error.iloc[i],
                   BP_err=1.0857/g.phot_bp_mean_flux_over_error.iloc[i],
                   RP_err=1.0857/g.phot_rp_mean_flux_over_error.iloc[i])
    except Exception as e:
        row["gaia_err"] = str(e)[-80:]
    try:
        t = mast("Mast.Catalogs.Tic.Cone", ra, dec, 40/3600)
        for c in ["ra", "dec", "Jmag", "Hmag", "Kmag", "Bmag", "Vmag", "e_Jmag", "e_Hmag", "e_Kmag"]:
            t[c] = pd.to_numeric(t[c], errors="coerce")
        sep = np.hypot((t.ra - ra) * np.cos(np.radians(dec)), t.dec - dec) * 3600
        i = int(np.argmin(sep))
        row.update(tic=t.ID.iloc[i], tic_sep=sep.iloc[i], twomass=t.TWOMASS.iloc[i],
                   J=t.Jmag.iloc[i], H=t.Hmag.iloc[i], K=t.Kmag.iloc[i],
                   J_err=t.e_Jmag.iloc[i], H_err=t.e_Hmag.iloc[i], K_err=t.e_Kmag.iloc[i],
                   TIC_B=t.Bmag.iloc[i], TIC_V=t.Vmag.iloc[i])
    except Exception as e:
        row["tic_err"] = str(e)[-80:]
    rows.append(row)
cat = pd.DataFrame(rows).set_index("star")

url = "https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec"
r = requests.get(url, timeout=60)
tabs = pd.read_html(io.StringIO(r.text))
t0 = pd.concat([tabs[0], tabs[1]], ignore_index=True)
t0["key"] = t0["Name"].astype(str).str.lower().str.replace(r"_(stis|mod|nic|stisnic|stiswfcnic|stiswfc|fos).*", "", regex=True)

p = pub.set_index("calspec_prefix")
cs = t0[t0.key.isin(p.index)].set_index("key")
cs["V_cs"] = pd.to_numeric(cs["V"], errors="coerce")
cs["BV_cs"] = pd.to_numeric(cs["B-V"], errors="coerce")

ver = p.copy()
gaia_ok = cat.gaia_sep < 1.0
tic_ok = cat.tic_sep < 2.0
for hand, cc, ec in [("G", "G", "G_err"), ("Gbp", "BP", "BP_err"), ("Grp", "RP", "RP_err")]:
    ver[hand] = cat[cc].where(gaia_ok)
    ver[hand + "_err"] = cat[ec].where(gaia_ok).round(4)
for hand, cc, ec in [("J_2mass", "J", "J_err"), ("H_2mass", "H", "H_err"), ("Ks_2mass", "K", "K_err")]:
    ver[hand] = cat[cc].where(tic_ok)
    ver[hand + "_err"] = cat[ec].where(tic_ok)
ver["V"] = cs.V_cs.reindex(ver.index)
ver["B_V"] = cs.BV_cs.reindex(ver.index)
ver["V_err"] = np.where(ver.V.notna(), 0.010, np.nan)
ver["B_V_err"] = np.where(ver.B_V.notna(), 0.010, np.nan)
ver["source"] = ("Gaia DR3 gaia_source via MAST (nearest at J2000 after PM); 2MASS PSC via TIC v8.2 (MAST); "
                 "V, B-V from STScI CALSPEC table; Teff_lit and sptype unchanged (not verified)")
ver = ver.reset_index()[list(pub.columns) + ["source"]]
ver.to_csv("published_photometry.csv", index=False)
