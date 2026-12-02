import csv
import io
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from urllib.error import HTTPError
from time import sleep

from astropy.io.votable import parse_single_table

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "catalogs"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TAP = "https://gaia.aip.de/tap/sync"


def viz_query(table, **constraints):
    return VIZ + "?" + urlencode({
        "-source": table, "-out.max": "unlimited", **constraints,
    }) + "&-out.all"


def tap_query(sql):
    return TAP + "?" + urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": sql})


def tsv(data):
    lines = [line for line in data.decode().splitlines() if line and not line.startswith("#")]
    return [{key: value.strip() for key, value in row.items()}
            for row in csv.DictReader([lines[0], *lines[3:]], delimiter="\t")]


def fetch(file, catalog, table, reference, fields, url):
    path = DATA / file
    if path.exists():
        data = path.read_bytes()
    else:
        for delay in (3, 7, 15, 30, None):
            try:
                with urlopen(url, timeout=75) as response:
                    data = response.read()
                break
            except HTTPError as exc:
                if delay is None or exc.code not in (429, 502, 503, 504):
                    raise
                sleep(delay)
    if file.endswith(".tsv"):
        rows = tsv(data)
    elif file.endswith(".csv"):
        rows = list(csv.DictReader(io.StringIO(data.decode())))
        assert rows and "designation" in rows[0], file
    else:
        rows = votable(data)
    (DATA / file).write_bytes(data)
    return rows, (file, catalog, table, reference, fields, url)


def votable(data):
    table = parse_single_table(io.BytesIO(data)).to_table(use_names_over_ids=True)
    return [{key: row[key] for key in table.colnames} for row in table]


def main():
    DATA.mkdir(exist_ok=True)
    gbs, src = fetch("gbs-catalog.tsv", "GBS V3", "J/A+A/682/A145/catalog",
                     "10.1051/0004-6361/202347136",
                     "Teff,e_Teff,logg,e_logg,[Fe/H],e_[Fe/H],FbolAv0,e_FbolAv0,Fbol,e_Fbol,Av,Plx,e_Plx,o_Plx,GaiaDR3,HIP,HD,ThetaLD,e_ThetaLD,Indirect,r_ThetaLD,RA_ICRS,DE_ICRS",
                     viz_query("J/A+A/682/A145/catalog"))
    ids = sorted({r["GaiaDR3"] for r in gbs if r["GaiaDR3"]})
    hips = ",".join(sorted({r["HIP"][3:] for r in gbs if r["HIP"]}))
    gaia_columns = ("source_id,ra,dec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,"
                    "phot_rp_mean_mag,phot_g_mean_flux_over_error,phot_bp_mean_flux_over_error,"
                    "phot_rp_mean_flux_over_error,bp_rp,phot_bp_rp_excess_factor,phot_rp_n_obs,"
                    "phot_rp_n_blended_transits,duplicated_source")
    match_columns = ("source_id,original_ext_source_id,angular_distance,"
                     "number_of_neighbours,number_of_mates,xm_flag")
    tasks = [
        ("hip.tsv", "Hipparcos", "I/239/hip_main", "1997A&A...323L..49P",
         "HIP,Vmag,r_Vmag,B-V,e_B-V,r_B-V,CombMag,Proxy,VarFlag,RAICRS,DEICRS,pmRA,pmDE",
         viz_query("I/239/hip_main", HIP=hips)),
    ]
    for start in range(0, len(ids), 45):
        group = ",".join(ids[start:start+45])
        for prefix, table, ref, columns in (
            ("gaia", "gaia_source", "10.17876/gaia/dr.3/1", gaia_columns),
            ("tmass-match", "tmass_psc_xsc_best_neighbour", "10.1051/0004-6361/201834142", match_columns),
        ):
            sql = f"SELECT {columns} FROM gaiadr3.{table} WHERE source_id IN ({group})"
            tasks.append((f"{prefix}-{start//45}.xml", "Gaia DR3", f"gaiadr3.{table}",
                          ref, columns, tap_query(sql)))
    results = [fetch(*args) for args in tasks]
    tmass_ids = sorted({str(r["original_ext_source_id"]).strip()
                        for rows, source in results if source[0].startswith("tmass-match-")
                        for r in rows})
    tmass_columns = "designation,j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,ph_qual,rd_flg,bl_flg,cc_flg"
    more = []
    for start in range(0, len(tmass_ids), 45):
        quoted = ",".join("'" + name + "'" for name in tmass_ids[start:start+45])
        sql = f"SELECT {tmass_columns} FROM fp_psc WHERE designation IN ({quoted})"
        url = "https://irsa.ipac.caltech.edu/TAP/sync?" + urlencode({
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql,
        })
        more.append(fetch(f"tmass-{start//45}.csv", "2MASS PSC", "fp_psc", "10.1086/498708",
                          tmass_columns, url))
    with (ROOT / "sources.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["file", "catalog", "table", "doi_or_bibcode", "columns_used", "query"])
        writer.writerows([src, *(source for _, source in [*results, *more])])


if __name__ == "__main__":
    main()
