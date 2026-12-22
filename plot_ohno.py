'''
    Filename: plot_ohno.py
    Notes: Compares BPT (left) and OHNO (right) diagrams for OCEANS data, using the narrow-component integrated fluxes from OCEANS_narrow_fluxes.fits (default)
           Tests how well the OHNO AGN/SF demarcation of Acharyya+26 (NebulaBayes-based, red line) recovers the BPT classification: objects above the Kewley+01 line on the BPT by more than --agn_nsigma (default 1) sigma are plotted as stars on both panels (everything else as circles), and the BPT vs OHNO classifications are printed as tables
           By default, both panels show the same objects (those that can be placed on both diagrams); with --independent_samples, each panel shows every object that can be placed on it
           With --use_kinfit_fluxes, instead derives integrated fluxes from the 1-component fits to the 2D NIRSpec spectra in the kinematic fit pickles
           With --snr_cut, lines below the SNR cut are treated as non-detections (upper limit on flux = snr_cut x uncertainty), and the line ratios are plotted as upper/lower limits accordingly
           With --discard_nondetections (along with --snr_cut), lines below the SNR cut are instead discarded, so any object with a non-detected line is dropped from that diagram
           Objects are uniquely identified by ID + pointing (the same ID can occur in different pointings)
    Author : Ayan
    Created: 04-06-26, 17-12-26
    Example: run plot_ohno.py --snr_cut 3
             run plot_ohno.py --snr_cut 3 --discard_nondetections
             run plot_ohno.py --snr_cut 3 --independent_samples
             run plot_ohno.py --snr_cut 3 --agn_nsigma 0
             run plot_ohno.py --use_kinfit_fluxes --snr_cut 3
'''

from header import *
from util import *
start_time = datetime.now()

# --------------------------------------------------------------------------------------------------------------------
def add_unique_id(df):
    '''
    Adds a 'uid' column that uniquely identifies each object as ID + pointing (e.g. '20504_P4'), since the same ID can occur in different pointings
    If the pointing is blank (or there is no pointing column), the uid is just the ID
    Returns pandas dataframe
    '''
    pointing = df['pointing'].fillna('').astype(str) if 'pointing' in df else pd.Series('', index=df.index)
    df['uid'] = df['id'].astype(str) + np.where(pointing != '', '_' + pointing, '')

    return df

# --------------------------------------------------------------------------------------------------------------------
def combine_oii_doublet(df):
    '''
    Sums the [OII]3727,3729 doublet into a single 'OII' line (with uncertainties added in quadrature), if both components are present in the dataframe
    If either component is NaN for an object, the summed OII is also NaN for that object
    Returns pandas dataframe
    '''
    if 'OII3727' in df and 'OII3729' in df:
        df['OII'] = df['OII3727'] + df['OII3729']
        df['OII_u'] = np.sqrt(df['OII3727_u'] ** 2 + df['OII3729_u'] ** 2)
        df = df.drop(columns=['OII3727', 'OII3727_u', 'OII3729', 'OII3729_u'])
    else:
        print(f'[OII]3727,3729 doublet not available, so cannot compute summed OII')

    return df

# --------------------------------------------------------------------------------------------------------------------
def apply_snr_cut(df, args):
    '''
    Flags each line in a dataframe as detected or not, by adding two columns per line:
        '<line>_det': True if the line is detected, i.e. has a finite flux and uncertainty and SNR >= args.snr_cut
        '<line>_lim': for non-detections (finite flux and uncertainty but SNR < args.snr_cut), the upper limit on the flux = args.snr_cut x uncertainty; NaN otherwise
    If args.discard_nondetections is set, non-detections get no upper limit (i.e. '<line>_lim' is NaN), so any ratio involving them is unconstrained and the object is dropped from that diagram
    If args.snr_cut is not provided, every line with a finite, positive flux and finite uncertainty counts as detected, and there are no upper limits
    Lines with NaN flux or uncertainty (i.e. not measured) are neither detected nor upper limits
    Returns pandas dataframe
    '''
    df = df.copy()
    flux_cols = [item for item in df.columns if f'{item}_u' in df.columns]
    for line in flux_cols:
        measured = np.isfinite(df[line]) & np.isfinite(df[f'{line}_u'])
        if args.snr_cut is not None:
            detected = measured & (df[line] >= args.snr_cut * df[f'{line}_u'])
            if args.discard_nondetections:
                df[f'{line}_lim'] = np.nan
                action_text = 'discarding them'
            else:
                df[f'{line}_lim'] = np.where(measured & ~detected, args.snr_cut * df[f'{line}_u'], np.nan)
                action_text = 'treating them as upper limits'
            print(f'\t{(measured & ~detected).sum()} of {measured.sum()} objects with measured {line} have SNR < {args.snr_cut:g}, so {action_text}')
        else:
            detected = measured & (df[line] > 0)
            df[f'{line}_lim'] = np.nan
        df[f'{line}_det'] = detected

    return df

# --------------------------------------------------------------------------------------------------------------------
def get_log_ratio_with_limits(df, num, den):
    '''
    Computes the log line ratio num/den for each object in a dataframe that has already been passed through apply_snr_cut(), accounting for non-detections:
        both lines detected: measured ratio, with uncertainty propagated from the line flux uncertainties
        num not detected, den detected: upper limit, using the upper limit on the num flux
        num detected, den not detected: lower limit, using the upper limit on the den flux
        neither detected, or either not measured: ratio is unconstrained, so NaN
    Returns arrays of log ratio, uncertainty (NaN for limits), and limit type (0 = measured, +1 = lower limit, -1 = upper limit)
    '''
    num_det, den_det = df[f'{num}_det'].values.astype(bool), df[f'{den}_det'].values.astype(bool)
    num_val = np.where(num_det, df[num].values, df[f'{num}_lim'].values)
    den_val = np.where(den_det, df[den].values, df[f'{den}_lim'].values)

    limit_type = np.where(num_det & den_det, 0, np.where(~num_det & den_det, -1, np.where(num_det & ~den_det, 1, np.nan)))
    good = np.isfinite(limit_type) & np.isfinite(num_val) & np.isfinite(den_val) & (num_val > 0) & (den_val > 0)
    limit_type[~good] = np.nan

    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = np.where(good, np.log10(num_val / den_val), np.nan)
        ratio_u = np.where(good & (limit_type == 0), np.sqrt((df[f'{num}_u'].values / num_val) ** 2 + (df[f'{den}_u'].values / den_val) ** 2) / np.log(10), np.nan) # same linear error propagation as unumpy

    return ratio, ratio_u, limit_type

# --------------------------------------------------------------------------------------------------------------------
def read_narrow_fluxes(fits_file, line_dict):
    '''
    Reads in the narrow-component integrated line fluxes from the OCEANS FITS catalog, for the lines in line_dict
    Each flux column in the FITS file contains the (16th, 50th, 84th) percentiles, so the 50th percentile is taken as the flux and half of the 16-84th percentile range as the 1-sigma uncertainty
    The [OII]3727,3729 doublet is summed into a single 'OII' line
    Returns pandas dataframe
    '''
    tab = Table.read(fits_file)
    df = pd.DataFrame({'id': np.array(tab['oceans_id']).astype(int), 'redshift': np.ma.filled(tab['zspec'], np.nan).astype(float)}) # astype() converts the big-endian FITS data to native byte order, for pandas
    df['pointing'] = np.char.strip(np.ma.filled(tab['pointing'], b'').astype(str)) if 'pointing' in tab.colnames else '' # pointing is only filled in for IDs that occur in more than one pointing, and blank otherwise
    df = add_unique_id(df)
    if df['uid'].duplicated().any(): print(f'WARNING: ID + pointing is not unique for {df["uid"].duplicated().sum()} objects in {fits_file}')

    # ----------reading in each line flux and uncertainty-----------
    for line, colname in line_dict.items():
        if f'{colname}_flux' in tab.colnames:
            percentiles = np.ma.filled(tab[f'{colname}_flux'], np.nan).astype(float) # ergs/s/cm^2; columns are 16th, 50th, 84th percentiles
            df[line] = percentiles[:, 1]
            df[f'{line}_u'] = (percentiles[:, 2] - percentiles[:, 0]) / 2.
        else:
            print(f'\t{colname}_flux not found in {fits_file}, so setting {line} to NaN')
            df[line] = np.nan
            df[f'{line}_u'] = np.nan

    # ----------summing the OII doublet-----------
    df = combine_oii_doublet(df)

    print(f'Read in narrow fluxes for {len(df)} objects from {fits_file}')
    return df

# --------------------------------------------------------------------------------------------------------------------
def read_kinfit_fluxes(files, line_dict):
    '''
    Reads in the 1-component Gaussian fits from the kinematic fit pickle files, and sums the fluxes over all rows of the 2D spectra to get integrated line fluxes, for the lines in line_dict
    The uncertainty in each row is derived from the MCMC chain of the 1-component fit, and summed in quadrature over the rows
    Lines that are not present in a given pickle file are set to NaN, for that object
    The [OII]3727,3729 doublet is summed into a single 'OII' line, if available
    Returns pandas dataframe
    '''
    df_spec = pd.DataFrame(columns=np.hstack([['id', 'redshift'], np.hstack([[line, f'{line}_u'] for line in line_dict.values()])]))

    # ----------------looping over the objects-------------
    for index, file in enumerate(files):
        print(f'\nCommencing ({index + 1}/{len(files)})..')
        this_dict = {}

        # -------reading in file-------------
        with open(file, 'rb') as f:
            fit_results = pickle.load(f)['fit_result']

        # -------reading in basic parameters-------------
        id = fit_results['oceans_id']
        redshift = fit_results['z']
        available_lines = list(fit_results['line_fits'].keys())
        print(f'\tObject {id} has lines: {available_lines}')

        this_dict.update({'id': id,
                          'redshift': redshift,
                          })

        # ------reading in 2D spectra---------
        for line, label in line_dict.items():
            print(f'\n\tDoing {line} for ID {id}..')

            if line in available_lines:
                line_dict_this = fit_results['line_fits'][line]
                rest_wave = line_dict_this['obs_wave'] / (1 + redshift) # micron

                # -----------summing 2D spectra to 1D--------------
                line_flux, line_flux_var = 0, 0
                for row_index, this_row in enumerate(line_dict_this['row_fits']):
                    if 'map_1g' in this_row:
                        print(f'\t\tExtracting fluxes from row {row_index+1}/{len(line_dict_this["row_fits"])}..')

                        # -----------deriving line fluxes--------------
                        amplitude_row = this_row['map_1g'][0] # MJy
                        sigma_row = this_row['map_1g'][2] # km/s
                        flux_row = np.sqrt(2 * np.pi) * 1e-8 * (amplitude_row * sigma_row) / rest_wave # ergs/s/cm^2
                        line_flux += flux_row

                        # -----------deriving line flux uncertainties from the MCMC chain--------------
                        if 'chain_1g' in this_row:
                            flux_chain = np.sqrt(2 * np.pi) * 1e-8 * (this_row['chain_1g'][:, 0] * this_row['chain_1g'][:, 2]) / rest_wave # ergs/s/cm^2
                            line_flux_var += np.std(flux_chain) ** 2
                        else:
                            print(f'\t\tRow {row_index+1}/{len(line_dict_this["row_fits"])} does not have chain_1g, so flux uncertainty for {line} will be NaN')
                            line_flux_var = np.nan
                    else:
                        print(f'\t\tRow {row_index+1}/{len(line_dict_this["row_fits"])} does not have map_1g component, so skipping this')

                if line_flux == 0:
                    print(f'\t1-component fits {line} unavailable for ID {id}')
                    this_dict.update({label: np.nan, f'{label}_u': np.nan})
                else:
                    print(f'\tIntegrated {line} flux for ID {id} is {line_flux} ergs/s//cm^2')
                    this_dict.update({label: line_flux, f'{label}_u': np.sqrt(line_flux_var)})

            else:
                print(f'\t{line} unavailable for ID {id}')
                this_dict.update({label: np.nan, f'{label}_u': np.nan})

        # ----------appneding to speccat--------------------
        df_spec.loc[len(df_spec)] = this_dict

        # ----------memory cleanup--------------------
        del fit_results
        gc.collect()

    df_spec = df_spec.astype(float)
    df_spec['id'] = df_spec['id'].astype(int)
    df_spec = add_unique_id(df_spec)

    # ----------summing the OII doublet-----------
    df_spec = combine_oii_doublet(df_spec)

    return df_spec

# --------------------------------------------------------------------------------------------------------------------
# AGN/SF demarcation lines: y = func(x), with AGN above the line (and, for the hyperbolic lines, everywhere to the right of the vertical asymptote)
DEMARCATION_DICT = {'K01': {'func': lambda x: 0.61 / (x - 0.47) + 1.19, 'asymptote': 0.47, 'label': 'Kewley+01', 'color': 'k', 'ls': 'solid'}, # BPT, maximum starburst line
                    'K03': {'func': lambda x: 0.61 / (x - 0.05) + 1.3, 'asymptote': 0.05, 'label': 'Kauffmann+03', 'color': 'k', 'ls': 'dashed'}, # BPT
                    'B22': {'func': lambda x: 0.35 / (2.8 * x - 0.8) + 0.64, 'asymptote': 0.8 / 2.8, 'label': 'Backhaus+22', 'color': 'k', 'ls': 'solid'}, # OHNO, Eq 3 of Backhaus+22
                    'A26': {'func': lambda x: np.poly1d([0.09, -0.03, 0.01, 0.70])(x), 'asymptote': None, 'label': 'Acharyya+26 (NB)', 'color': 'tab:red', 'ls': 'solid'}, # OHNO, NebulaBayes-based line from Acharyya+26; same as the 'NB' case in AGN_func() in passage/make_diagnostic_maps.py; x-axis is [NeIII]3869/[OII]3727,3729 without HeI
                    }
DIAG_LINES_DICT = {'BPT': ['K01', 'K03'], 'OHNO': ['B22', 'A26']}

# --------------------------------------------------------------------------------------------------------------------
def is_above_demarcation(x, y, line):
    '''
    Determines whether given point(s) (x, y) lie in the AGN region of a given demarcation line (key of DEMARCATION_DICT), i.e. above the line, or to the right of its vertical asymptote (if any)
    Returns boolean array
    '''
    this_line = DEMARCATION_DICT[line]
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if this_line['asymptote'] is None:
        return y > this_line['func'](x)
    else:
        with np.errstate(divide='ignore', invalid='ignore'):
            return (x >= this_line['asymptote']) | (y > this_line['func'](x))

# --------------------------------------------------------------------------------------------------------------------
def classify_with_limits(df_data, line, nsigma_agn=0., extent=5.):
    '''
    Classifies each object in a dataframe (as returned by get_diagram_data()) as AGN or SF with respect to a given demarcation line, accounting for limits and (for AGN) uncertainties:
    for a limit, the true ratio can lie anywhere along the arrow, so the region allowed by the limit(s) (out to extent dex) is sampled, and the object is
        'AGN' if the whole allowed region, widened by +/- nsigma_agn x the uncertainty along each measured axis (i.e. the nsigma_agn error box), lies on the AGN side of the line
        'SF' if the whole allowed region (at the nominal position, without the error box) lies on the SF side of the line
        'ambiguous' otherwise, i.e. if it straddles the line, or lies on the AGN side but within nsigma_agn of the line
    So nsigma_agn > 0 makes the AGN classification more conservative, while the SF classification is unchanged; nsigma_agn = 0 classifies by the nominal position alone
    Returns pandas Series of class labels, indexed by uid
    '''
    classes = []
    steps = np.linspace(0, extent, 101)
    offsets = np.linspace(-1, 1, 21) * nsigma_agn
    for _, row in df_data.iterrows():
        # ---------region allowed by the limits, at the nominal position-------
        xs = row['x'] + (row['x_lim'] * steps if row['x_lim'] != 0 else 0.)
        ys = row['y'] + (row['y_lim'] * steps if row['y_lim'] != 0 else 0.)
        above = is_above_demarcation(*np.meshgrid(np.atleast_1d(xs), np.atleast_1d(ys)), line)

        # ---------same region, widened by the nsigma_agn error box along the measured axes-------
        x_u = row['x_u'] if np.isfinite(row['x_u']) else 0.
        y_u = row['y_u'] if np.isfinite(row['y_u']) else 0.
        xs_box = np.add.outer(np.atleast_1d(xs), offsets * x_u if row['x_lim'] == 0 else [0.]).flatten()
        ys_box = np.add.outer(np.atleast_1d(ys), offsets * y_u if row['y_lim'] == 0 else [0.]).flatten()
        above_box = is_above_demarcation(*np.meshgrid(xs_box, ys_box), line)

        classes.append('AGN' if above_box.all() else 'SF' if (~above).all() else 'ambiguous')

    return pd.Series(classes, index=df_data['uid'].values, dtype=object)

# --------------------------------------------------------------------------------------------------------------------
def overplot_demarcation(ax, diag):
    '''
    Overplots the AGN/SF demarcation line(s) for a given line ratio diagram on a given axis handle
    BPT: Kewley+01 (maximum starburst) and Kauffmann+03; OHNO: Backhaus+22 and Acharyya+26 (NebulaBayes)
    Returns the axis handle
    '''
    if diag not in DIAG_LINES_DICT:
        print(f'No demarcation line available for {diag} diagram')
        return ax

    for line in DIAG_LINES_DICT[diag]:
        this_line = DEMARCATION_DICT[line]
        xmax = this_line['asymptote'] - 0.01 if this_line['asymptote'] is not None else 3
        xarr = np.linspace(-3, xmax, 300)
        ax.plot(xarr, this_line['func'](xarr), c=this_line['color'], ls=this_line['ls'], lw=1.5 if this_line['color'] != 'k' else 1, label=this_line['label'])

    return ax

# --------------------------------------------------------------------------------------------------------------------
def get_diagram_data(df, xnum, xden, ynum, yden, diag):
    '''
    Computes the log line ratios (with uncertainties and limits) for a given line ratio diagram, for all objects in a dataframe (already passed through apply_snr_cut()) where both ratios are constrained
    Returns pandas dataframe with columns uid, redshift, x, x_u, x_lim, y, y_u, y_lim (limit type: 0 = measured, +1 = lower limit, -1 = upper limit), and the list of required lines that are missing altogether
    '''
    required_lines = [ynum, yden, xnum, xden]
    missing_lines = [item for item in required_lines if item not in df.columns or f'{item}_u' not in df.columns or df[item].isna().all()] # lines absent from the dataframe, or NaN for all objects
    columns = ['uid', 'redshift', 'x', 'x_u', 'x_lim', 'y', 'y_u', 'y_lim']

    if len(missing_lines) > 0:
        print(f'Lines {missing_lines} not available for any object, so cannot plot the {diag} diagram')
        return pd.DataFrame(columns=columns), missing_lines

    x, x_u, x_lim = get_log_ratio_with_limits(df, xnum, xden)
    y, y_u, y_lim = get_log_ratio_with_limits(df, ynum, yden)
    df_data = pd.DataFrame({'uid': df['uid'].values, 'redshift': df['redshift'].values, 'x': x, 'x_u': x_u, 'x_lim': x_lim, 'y': y, 'y_u': y_u, 'y_lim': y_lim})
    df_data = df_data[np.isfinite(x_lim) & np.isfinite(y_lim)].reset_index(drop=True)

    return df_data, missing_lines

# --------------------------------------------------------------------------------------------------------------------
def plot_line_ratio_diagram(df, ax, args, ynum='OIII', yden='Hb', xnum='NeIII', xden='OII', diag='OHNO', bpt_class=None, xlim=None, ylim=None, cmin=None, cmax=None, hide_xaxis=False, hide_yaxis=False, hide_cbar=True, show_marker_legend=False):
    '''
    Plots a given line ratio diagram (e.g. OHNO, BPT) using integrated fluxes from a dataframe (already passed through apply_snr_cut()), on a given axis handle, color-coded by redshift
    The marker shape shows each object's BPT class (bpt_class: pandas Series of 'AGN'/'non-AGN' indexed by uid):
        stars = securely above the Kewley+01 line on the BPT, by more than args.agn_nsigma sigma; circles = everything else (below the line, above it but within args.agn_nsigma sigma, limits that straddle it, or not on the BPT at all)
    Objects with all four lines detected are plotted as filled markers with error bars
    Objects where one line of a ratio is not detected are plotted as open markers with arrows, pointing in the direction(s) of the upper/lower limit(s)
    Objects where neither line of a ratio is detected (or either is not measured) are not plotted, since that ratio is unconstrained
    If any of the required lines are missing from the dataframe, or no object can be plotted, the axis is annotated accordingly instead
    Returns the axis handle, and the dataframe of plotted line ratios (as returned by get_diagram_data())
    '''
    label_dict = {'OIII': r'[OIII]', 'Hb': r'H$\beta$', 'NeIII': r'[NeIII]', 'OII': r'[OII]', 'NII': r'[NII]', 'Ha': r'H$\alpha$'}
    agn_text = f'above Kewley+01 by >{args.agn_nsigma:g}$\\sigma$' if args.agn_nsigma > 0 else 'securely above Kewley+01'
    marker_dict = {'AGN': {'marker': '*', 's': 130, 'label': f'BPT: {agn_text}'},
                   'non-AGN': {'marker': 'o', 's': 30, 'label': f'BPT: not {agn_text}'},
                   }
    arrow_length = 0.25 # dex

    # -----------computing log line ratios with uncertainties and limits--------------
    df_data, missing_lines = get_diagram_data(df, xnum, xden, ynum, yden, diag)
    x, x_u, x_lim, y, y_u, y_lim, redshift = [df_data[item].values.astype(float) for item in ['x', 'x_u', 'x_lim', 'y', 'y_u', 'y_lim', 'redshift']]
    is_det = (x_lim == 0) & (y_lim == 0)
    n_det, n_lim = is_det.sum(), (~is_det).sum()
    print(f'Plotting {n_det} objects with all lines detected, and {n_lim} objects with limits, on the {diag} diagram')

    # -----------assigning markers based on BPT class--------------
    if bpt_class is None: bpt_class = pd.Series(dtype=object)
    obj_class = df_data['uid'].map(bpt_class).fillna('non-AGN').values

    # -----------plotting error bars and limit arrows--------------
    norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)
    cmap = mplcolormaps['viridis']
    ax.errorbar(x, y, xerr=x_u, yerr=y_u, fmt='none', c='grey', lw=0.5, alpha=0.5, zorder=1) # for limits, error bars along the measured axis, if any
    for xx, yy, xl, yl, zz in zip(x[~is_det], y[~is_det], x_lim[~is_det], y_lim[~is_det], redshift[~is_det]):
        ax.annotate('', xy=(xx + xl * arrow_length, yy + yl * arrow_length), xytext=(xx, yy), arrowprops=dict(arrowstyle='->', color=cmap(norm(zz)), lw=1, shrinkA=0, shrinkB=0), zorder=2)

    # -----------plotting the markers: filled for detections, open for limits--------------
    for this_class, this_marker in marker_dict.items():
        det_mask = is_det & (obj_class == this_class)
        lim_mask = ~is_det & (obj_class == this_class)
        ax.scatter(x[det_mask], y[det_mask], c=redshift[det_mask], cmap=cmap, norm=norm, marker=this_marker['marker'], s=this_marker['s'], edgecolor='k', lw=0.5, zorder=4 if this_class == 'AGN' else 3)
        ax.scatter(x[lim_mask], y[lim_mask], facecolor='none', edgecolor=cmap(norm(redshift[lim_mask])), marker=this_marker['marker'], s=this_marker['s'], lw=1, zorder=2)

    if len(x) == 0:
        no_data_text = f'{", ".join(missing_lines)} not available' if len(missing_lines) > 0 else 'No object has the\nrequired lines'
        ax.text(0.5, 0.5, no_data_text, c='grey', fontsize=args.fontsize / args.fontfactor, ha='center', va='center', transform=ax.transAxes)

    # -----------demarcation lines and legends--------------
    ax = overplot_demarcation(ax, diag)
    if show_marker_legend: # demarcation lines and marker shapes in a single legend
        line_handles, _ = ax.get_legend_handles_labels()
        marker_handles = [matplotlib.lines.Line2D([], [], ls='none', marker=item['marker'], markersize=np.sqrt(item['s']), markerfacecolor='grey', markeredgecolor='k', markeredgewidth=0.5, label=item['label']) for item in marker_dict.values()]
        ax.legend(handles=line_handles + marker_handles, loc='lower left', fontsize=args.fontsize / args.fontfactor / 1.2)
    else:
        ax.legend(loc='lower left', fontsize=args.fontsize / args.fontfactor)

    # -----------annotating axes--------------
    sm = mpl_cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    label = f'{diag}: N = {n_det}' + (f' + {n_lim} limits' if n_lim > 0 else '')
    ax = annotate_axes(ax, f'log {label_dict[xnum]}/{label_dict[xden]}', f'log {label_dict[ynum]}/{label_dict[yden]}', xlim=xlim, ylim=ylim, args=args, label=label, clabel='Redshift', hide_xaxis=hide_xaxis, hide_yaxis=hide_yaxis, hide_cbar=hide_cbar, p=sm, cticks_integer=False)

    return ax, df_data

# --------------------------------------------------------------------------------------------------------------------
def compare_bpt_ohno_classes(bpt_class, df_ohno):
    '''
    Compares the BPT class (with respect to Kewley+01) of each object with its class on the OHNO diagram, with respect to each OHNO demarcation line, for objects on both diagrams
    Prints the comparison tables
    Returns nothing
    '''
    df_ohno = df_ohno[df_ohno['uid'].isin(bpt_class.index)]
    if len(df_ohno) == 0:
        print('No object is on both the BPT and OHNO diagrams, so cannot compare their classifications')
        return

    bpt_on_ohno = df_ohno['uid'].map(bpt_class).rename('BPT (Kewley+01)')
    for line in DIAG_LINES_DICT['OHNO']:
        ohno_class = classify_with_limits(df_ohno, line).reindex(df_ohno['uid']).values
        table = pd.crosstab(bpt_on_ohno.values, ohno_class, rownames=['BPT (Kewley+01)'], colnames=[f'OHNO ({DEMARCATION_DICT[line]["label"]})'], margins=True, margins_name='Total')
        print(f'\nClassification of the {len(df_ohno)} objects on both diagrams, BPT vs OHNO with {DEMARCATION_DICT[line]["label"]}:\n{table}')

        ohno_secure = ohno_class != 'ambiguous' # BPT class is always AGN or non-AGN
        if ohno_secure.any():
            bpt_is_agn, ohno_is_agn = bpt_on_ohno.values == 'AGN', ohno_class == 'AGN'
            n_agree = (bpt_is_agn == ohno_is_agn)[ohno_secure].sum()
            n_bpt_agn = (bpt_is_agn & ohno_secure).sum()
            n_agn_recovered = (bpt_is_agn & ohno_is_agn).sum()
            print(f'Among {ohno_secure.sum()} objects with a secure OHNO class: {n_agree} agree (AGN on both, or non-AGN on BPT and SF on OHNO); {n_agn_recovered} of {n_bpt_agn} BPT-AGN are also AGN on OHNO with {DEMARCATION_DICT[line]["label"]}')

    return

# --------------------------------------------------------------------------------------------------------------------
def plot_ohno_bpt(df_spec, args, fig_dir, figname, title=''):
    '''
    Plots the BPT (left) and OHNO (right) diagrams side by side, for a given dataframe of integrated line fluxes
    Objects are classified on the BPT with respect to Kewley+01, and that class sets the marker shape on both diagrams (stars = BPT-AGN), to test how well the OHNO demarcation lines recover it
    Saves the figure as fig_dir/figname; title is only used in the printed summary (the figure has no title)
    Returns the figure handle
    '''
    # -------------setup the figure-----------------
    nrow, ncol = 1, 2
    fig, axes = plt.subplots(nrow, ncol, figsize=(10, 5))
    fig.subplots_adjust(left=0.08, right=0.88, top=0.97, bottom=0.13, wspace=0., hspace=0.1)
    redshift = df_spec['redshift'][np.isfinite(df_spec['redshift'])]
    cmin, cmax = (redshift.min(), redshift.max()) if len(redshift) > 0 else (None, None)
    ylim = [-1.4, 1.2]
    n_total = len(df_spec)

    # -------------restricting to the objects that can be placed on both diagrams, unless asked not to-------------------
    if not args.independent_samples:
        df_bpt, _ = get_diagram_data(df_spec, 'NII', 'Ha', 'OIII', 'Hb', 'BPT')
        df_ohno, _ = get_diagram_data(df_spec, 'NeIII', 'OII', 'OIII', 'Hb', 'OHNO')
        common_uids = set(df_bpt['uid']) & set(df_ohno['uid'])
        print(f'Using the same {len(common_uids)} objects on both diagrams (out of {len(df_bpt)} on the BPT and {len(df_ohno)} on the OHNO diagram separately)')
        df_spec = df_spec[df_spec['uid'].isin(common_uids)].reset_index(drop=True)

    # -------------classifying objects on the BPT-------------------
    df_bpt, _ = get_diagram_data(df_spec, 'NII', 'Ha', 'OIII', 'Hb', 'BPT')
    bpt_class = classify_with_limits(df_bpt, 'K01', nsigma_agn=args.agn_nsigma)
    bpt_class = bpt_class.where(bpt_class == 'AGN', 'non-AGN') # two classes only: AGN if securely above Kewley+01 (by > agn_nsigma sigma), non-AGN otherwise (including limits that straddle the line)
    print(f'BPT classes with respect to Kewley+01 (AGN only if above it by > {args.agn_nsigma:g} sigma): {bpt_class.value_counts().to_dict()}')

    # -------------making the plot-------------------
    axes[0], df_bpt = plot_line_ratio_diagram(df_spec, axes[0], args, ynum='OIII', yden='Hb', xnum='NII', xden='Ha', diag='BPT', bpt_class=bpt_class, xlim=[-1.8, 1.6], ylim=ylim, cmin=cmin, cmax=cmax, hide_xaxis=False, hide_yaxis=False, hide_cbar=True)
    axes[1], df_ohno = plot_line_ratio_diagram(df_spec, axes[1], args, ynum='OIII', yden='Hb', xnum='NeIII', xden='OII', diag='OHNO', bpt_class=bpt_class, xlim=[-1.8, 1.2], ylim=ylim, cmin=cmin, cmax=cmax, hide_xaxis=False, hide_yaxis=True, hide_cbar=False, show_marker_legend=True)

    n_plotted = len(set(df_ohno['uid']) | set(df_bpt['uid'])) # unique objects (ID + pointing) on either diagram
    print(f'{title}: {n_plotted} of {n_total} galaxies plotted on either diagram')

    # -------------comparing the BPT and OHNO classifications-------------------
    compare_bpt_ohno_classes(bpt_class, df_ohno)

    # ---------saving figures-------------------
    save_fig(fig, fig_dir, figname, args)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_ohno_from_narrow_fluxes(args):
    '''
    Reads in the narrow-component fluxes from OCEANS_narrow_fluxes.fits, writes them out as a csv catalog, and plots the OHNO and BPT diagrams side by side
    Saves the figure in the output plots directory
    Returns nothing
    '''
    # -------------setup directories and global variables----------------
    fits_file = args.input_dir / 'OCEANS_narrow_fluxes.fits'
    snr_cut_text = f'_snr{args.snr_cut:g}' if args.snr_cut is not None else ''
    speccat_file = args.output_dir / 'catalogs/oceans_narrow_fluxes.csv'
    fig_dir = args.output_dir / 'plots'
    line_dict = {'OII3727': 'narrow_oII_3727', 'OII3729': 'narrow_oII_3729', 'NeIII': 'narrow_neIII', 'Hb': 'narrow_hb', 'OIII': 'narrow_oIII_5008', 'Ha': 'narrow_ha', 'NII': 'narrow_nII_6583'} # label: column name prefix in the FITS file

    # ----------------reading in narrow fluxes---------------------
    df_spec = read_narrow_fluxes(fits_file, line_dict)
    df_spec.to_csv(speccat_file, index=None)
    print(f'Saved narrow flux catalog for {len(df_spec)} objects as {speccat_file}')

    # -------------making the plot-------------------
    df_spec = apply_snr_cut(df_spec, args)
    figname = f'oceans_narrow_compare_ohno{snr_cut_text}.png'
    fig = plot_ohno_bpt(df_spec, args, fig_dir, figname, title='OCEANS narrow-component fluxes')

    return

# --------------------------------------------------------------------------------------------------------------------
def plot_ohno_from_kinfit(args):
    '''
    Reads in (or computes, if not already present) the integrated fluxes from the kinematic fit pickle files, writes them out as a csv catalog, and plots the OHNO and BPT diagrams side by side
    Saves the figure in the output plots directory
    Returns nothing
    '''
    # -------------setup directories and global variables----------------
    data_dir = args.input_dir / 'kinematics'
    speccat_file = args.output_dir / 'catalogs/oceans_fluxes.csv'
    fig_dir = args.output_dir / 'plots'
    snr_cut_text = f'_snr{args.snr_cut:g}' if args.snr_cut is not None else ''
    line_dict = {'Hbeta': 'Hb', '[OIII]4960': 'OIII4960', '[OIII]5008': 'OIII', 'Halpha': 'Ha', '[NII]6585': 'NII', '[NeIII]3870': 'NeIII', '[OII]3727': 'OII3727', '[OII]3730': 'OII3729'} # line name in the pickle files: label; lines absent from the pickle files are set to NaN

    # ----------------checking whether an existing spectroscopic catalog is up to date with line_dict---------------------
    expected_labels = [label for label in line_dict.values() if label not in ['OII3727', 'OII3729']] + (['OII'] if 'OII3727' in line_dict.values() and 'OII3729' in line_dict.values() else [])
    expected_cols = ['id', 'redshift'] + list(np.hstack([[label, f'{label}_u'] for label in expected_labels]))
    recompute = not os.path.exists(speccat_file) or args.clobber
    if not recompute:
        missing_cols = [item for item in expected_cols if item not in pd.read_csv(speccat_file, nrows=0).columns]
        if len(missing_cols) > 0:
            print(f'Existing {speccat_file} is missing columns {missing_cols}, so recomputing it')
            recompute = True

    # ----------------reading in spectrosocpic catalog---------------------
    if recompute:
        # ----------------reading in input catalog---------------------
        files = glob.glob(str(data_dir) + '/*kinfit*.pkl')
        if len(files) == 0:
            print(f'No *kinfit*.pkl files found in {data_dir}, so cannot make the plot')
            return
        df_spec = read_kinfit_fluxes(files, line_dict)

        # -----------writing out speccat---------------
        df_spec.to_csv(speccat_file, index=None)
        print(f'Saved speccat for {len(df_spec)} objects as {speccat_file}')

    else:
        print(f'Reading from existing {speccat_file}')
        df_spec = pd.read_csv(speccat_file)
        df_spec = add_unique_id(df_spec)

    # -------------making the plot-------------------
    df_spec = apply_snr_cut(df_spec, args)
    figname = f'oceans_compare_ohno{snr_cut_text}.png'
    fig = plot_ohno_bpt(df_spec, args, fig_dir, figname, title='OCEANS kinematic fits')

    return

# --------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    if not args.keep: plt.close('all')
    args.fontfactor = 1.2

    if args.use_kinfit_fluxes:
        plot_ohno_from_kinfit(args)
    else:
        plot_ohno_from_narrow_fluxes(args)

    print(f'Completed in {timedelta(seconds=(datetime.now() - start_time).seconds)}')
