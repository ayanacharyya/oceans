# oceans

Analysis scripts for the OCEANS JWST/NIRSpec survey. Currently this makes OHNO and BPT emission-line diagnostic diagrams for the OCEANS galaxies.

## Files

| File | What it does |
|------|--------------|
| `plot_ohno.py` | Plots the OHNO and BPT diagrams side by side, coloured by redshift |
| `util.py` | Command-line argument parsing and shared helper functions |
| `header.py` | Common imports and global constants |

## The diagrams

- **OHNO:** log [OIII]5008/Hβ against log [NeIII]3870/[OII]3727,3729, with the Backhaus et al. (2022) AGN/star-forming dividing line
- **BPT:** log [OIII]5008/Hβ against log [NII]6584/Hα, with the Kewley et al. (2001) and Kauffmann et al. (2003) dividing lines

The two [OII] lines are added together, with their uncertainties added in quadrature.

## Flux sources

1. **Narrow-component fluxes (default):** read from `OCEANS_narrow_fluxes.fits`. Each line's flux is the 50th percentile of its posterior, and its 1σ uncertainty is half of the 16th–84th percentile range.
2. **Kinematic fits (`--use_kinfit_fluxes`):** read from the `*kinfit*.pkl` files in `<input_dir>/kinematics/`. The single-Gaussian fit to each row of the 2D spectrum is converted to a flux, and these are added up over all rows. The uncertainties come from the MCMC chains. The current pickle files only have Hβ, [OIII] and Hα fits, so this mode can't make either diagram yet.

The same object ID can occur in more than one pointing, so each object is identified by ID + pointing (the `uid` column, e.g. `20504_P4`).

## Non-detections

With `--snr_cut N`, a line with SNR < N counts as a non-detection, with a flux upper limit of N × its uncertainty. For each line ratio:

- both lines detected: the measured ratio, plotted as a filled circle with error bars
- top line not detected: an upper limit on the ratio
- bottom line not detected: a lower limit on the ratio
- neither line detected, or a line not measured: the ratio is unconstrained, so the object is not plotted

Limits are plotted as open circles with arrows pointing in the direction of the limit. Without `--snr_cut`, every line with a positive measured flux is used and no limits are plotted.

## Usage

```bash
python plot_ohno.py --snr_cut 3                      # narrow-component fluxes (default)
python plot_ohno.py --use_kinfit_fluxes --snr_cut 3  # kinematic fits
```

It can also be run from IPython with `run plot_ohno.py --snr_cut 3`.

Useful options (see `util.py` for the full list):

| Option | Meaning |
|--------|---------|
| `--snr_cut N` | SNR threshold for counting a line as detected (default: none) |
| `--use_kinfit_fluxes` | Use the kinematic-fit pickles instead of the narrow-component fluxes |
| `--input_dir`, `--output_dir` | Override the default data and output folders |
| `--system` | Which machine/disk to use for the default folders: `hd` (external drive, if mounted), `local` or `gdrive` |
| `--clobber` | Re-derive the kinematic-fit flux catalogue even if one is saved already |
| `--fontsize` | Font size for the plot labels |
| `--fortalk` | Style the plots for talks |

## Outputs

Written to `<output_dir>`:

- `catalogs/oceans_narrow_fluxes.csv` or `catalogs/oceans_fluxes.csv`: the line flux catalogue, before the SNR cut
- `plots/oceans_narrow_compare_ohno[_snrN].png` or `plots/oceans_compare_ohno[_snrN].png`: the diagrams

## Requirements

Python 3 with `numpy`, `pandas`, `scipy`, `matplotlib`, `astropy`, `uncertainties`, `requests`, `mplcyberpunk` and `NebulaBayes` (the last two are imported by `header.py`).

## Author

Ayan Acharyya
