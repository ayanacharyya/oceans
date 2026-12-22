# oceans

Analysis scripts for the OCEANS JWST/NIRSpec survey. Currently this compares the BPT and OHNO emission-line diagnostic diagrams for the OCEANS galaxies, to test how well the OHNO AGN/star-forming dividing line of Acharyya et al. (2026) recovers the BPT classification.

## Files

| File | What it does |
|------|--------------|
| `plot_ohno.py` | Plots the BPT and OHNO diagrams side by side, coloured by redshift, and compares the AGN/SF classifications |
| `util.py` | Command-line argument parsing and shared helper functions |
| `header.py` | Common imports and global constants |

## The diagrams

- **BPT (left panel):** log [OIII]5008/Hβ against log [NII]6584/Hα, with the Kewley et al. (2001) and Kauffmann et al. (2003) dividing lines
- **OHNO (right panel):** log [OIII]5008/Hβ against log [NeIII]3869/[OII]3727,3729, with the Backhaus et al. (2022) dividing line and the Acharyya et al. (2026) line (red), y = 0.09x³ − 0.03x² + 0.01x + 0.70, derived from NebulaBayes models

The two [OII] lines are added together, with their uncertainties added in quadrature.

## Comparing the classifications

Each galaxy is classified on the BPT as either AGN or non-AGN. That class sets the marker shape on **both** panels:

- star (BPT-AGN): securely above Kewley+01 on the BPT, by more than 1σ (set by `--agn_nsigma`)
- circle (non-AGN): everything else, i.e. below the line, above it but within 1σ, or a limit whose arrow crosses the line

So stars that fall below the red line on the OHNO panel are BPT-AGN that the Acharyya+26 line would call star-forming.

To be conservative about calling something an AGN, a galaxy is only a BPT-AGN if its whole 1σ error box (±1σ along each measured ratio, plus the full length of any limit arrow) lies above the Kewley+01 line. Change the 1σ with `--agn_nsigma N`; `--agn_nsigma 0` uses the plotted position alone (but a limit whose arrow crosses the line is still non-AGN).

The script also prints a table comparing the BPT class with the OHNO class from each OHNO line, for the galaxies on both diagrams. The OHNO class uses the plotted position: AGN if above the line, SF if below it, or "ambiguous" if it's a limit whose arrow crosses the line.

By default, both panels show the same galaxies: those that can be placed on both diagrams. Add `--independent_samples` to let each panel show every galaxy that can be placed on it. Galaxies that aren't on the BPT are then drawn as circles on the OHNO panel.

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

To discard non-detections instead of plotting them as limits, add `--discard_nondetections`. Any object with a line below the SNR cut is then left off the diagram that uses that line. The plot is saved under the same filename as with limits, so it overwrites that plot.

## Usage

```bash
python plot_ohno.py --snr_cut 3                          # narrow-component fluxes (default), non-detections as limits
python plot_ohno.py --snr_cut 3 --discard_nondetections  # non-detections discarded
python plot_ohno.py --snr_cut 3 --independent_samples    # each panel shows its own sample
python plot_ohno.py --snr_cut 3 --agn_nsigma 0           # BPT-AGN by nominal position alone
python plot_ohno.py --use_kinfit_fluxes --snr_cut 3      # kinematic fits
```

It can also be run from IPython with `run plot_ohno.py --snr_cut 3`.

Useful options (see `util.py` for the full list):

| Option | Meaning |
|--------|---------|
| `--snr_cut N` | SNR threshold for counting a line as detected (default: none) |
| `--discard_nondetections` | Discard lines below `--snr_cut` instead of plotting them as limits (default: limits) |
| `--agn_nsigma N` | Only call a galaxy a BPT-AGN if it lies above Kewley+01 by more than Nσ (default: 1) |
| `--independent_samples` | Let each panel show every galaxy that can be placed on it, instead of only galaxies on both (default: same galaxies on both) |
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
