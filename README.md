# Custom Colors paper examples

MESA inlists, run_star_extras, batch scripts and analysis and plotting scripts behind the demonstrations in

> Miller, Joyce & Mocz, *Custom Colors: A Module for Computing Synthetic Photometry On-the-Fly in Stellar Evolution Calculations, Integrated with MESA and Usable with Other Stellar Evolution Codes* (ApJS, submitted).

This repository holds the code and the small result tables. The Zenodo archive of the same name ([10.5281/zenodo.23984741](https://doi.org/10.5281/zenodo.23984741)) adds the input data (flux grids, filter curves, observational samples, CALSPEC spectra) and the run outputs (MESA `history.data` files, YREC tracks and SED files). The directory layout is the same, so the archive can be unpacked over this repository.

Related software:

* **MESA pre-release with Custom Colors** (commit de84c60fd), [10.5281/zenodo.24705795](https://doi.org/10.5281/zenodo.24705795).
* **SED_Tools** v0.5.0 ([github.com/nialljmiller/SED_Tools](https://github.com/nialljmiller/SED_Tools), [10.5281/zenodo.23890334](https://doi.org/10.5281/zenodo.23890334)), which downloads and prepares flux grids and filter curves.
* **SED_Model** v0.4.9 ([github.com/nialljmiller/SED_Model](https://github.com/nialljmiller/SED_Model), [10.5281/zenodo.23984411](https://doi.org/10.5281/zenodo.23984411)), which computes stand-alone synthetic photometry with the Custom Colors Fortran kernels.

## Layout

| Folder | Paper | Contents |
|---|---|---|
| `extinction/` | Sec. 3.6, Fig. S1 | Band extinction coefficients and extinction-law comparison |
| `alpha_cen/` | Sec. 4.1, App. E, Tables 2 and 6, Figs. 1 and S6-S8 | `astero` runs for Alpha Cen A and B, best-fit tracks, MSG comparison |
| `tp_agb/` | Sec. 4.2, Figs. 2 and S12 | 2 Msun TP-AGB run with UBVRIJM photometry |
| `rr_lyrae/` | Sec. 4.3, Figs. 3, S2, S3 and S13 | RSP RR Lyrae model with Roman WFI photometry |
| `rr_lyrae/FN_Lyr/` | Sec. 4.3, Figs. 4 and S4 | FN Lyr Kepler fit and model grids |
| `starspots/` | Sec. 4.4, Fig. 5 | 5 masses x 4 spot filling factors, LSST ugrizy |
| `white_dwarfs/` | Sec. 4.5, Figs. 6 and S5 | DA cooling track against the Gaia 100 pc white dwarf sample |
| `blue_loop/` | Sec. 4.6, Figs. 7 and S14 | 5 Msun blue loop, LSST ugrizy |
| `yrec/` | Sec. 4.7, Figs. 8 and S15 | Two-component spotted photometry for the YREC SPOTS tracks |
| `timing/` | App. B, Table 3, Fig. S10 | Overhead benchmark |
| `calspec/` | App. C, Table 4, Fig. S11 | Synthetic versus published photometry of CALSPEC standards |
| `benchmarks/` | App. F, Table 7, Figs. S16-S18 | Gaia FGK benchmark stars |
| `figures/` | all | The published figure PDFs, including Fig. S9 (App. D, Table 5) |

Each folder has a `README.rst` with the commands and the script that makes each figure and table.

## Running

Install the Python packages in `requirements.txt`. The MESA runs need the MESA pre-release above and the MESA SDK 26.3.2. In a run folder, run `./mk` and then `./rn`. Plotting and analysis scripts run from their own folder, as given in each `README.rst`. Most of them need the data from the Zenodo archive.

## License

MIT (see `LICENSE`).
