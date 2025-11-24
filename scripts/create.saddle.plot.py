import cooler
import cooltools
import pandas as pd
import argparse
import numpy as np
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser()

parser.add_argument('--cooler', type=str)
parser.add_argument('--resolution', type=str)
parser.add_argument('--cis_expected', type=str)
parser.add_argument('--assembly_arms', type=str)
parser.add_argument('--cis_eig', type=str)
parser.add_argument('--save_path', type=str)

args = parser.parse_args()

clr = cooler.Cooler(args.cooler+'::/resolutions/'+args.resolution)

expected_cis = pd.read_csv(args.cis_expected, sep='\t')
expected_cis = expected_cis.loc[~((expected_cis["region1"]=="chrY") | (expected_cis["region2"]=="chrY"))]

view_df = pd.read_csv(args.assembly_arms, sep='\t', names=['chrom', 'start', 'end', 'name'])
view_df = view_df.loc[~(view_df["chrom"]=="chrY")]

eigenvector_track = pd.read_csv(args.cis_eig, sep='\t')
eigenvector_track = eigenvector_track[["chrom", "start", "end", "E1"]] ###

Q_LO = 0.025 # ignore 2.5% of genomic bins with the lowest E1 values
Q_HI = 0.975 # ignore 2.5% of genomic bins with the highest E1 values
N_GROUPS = 38 # divide remaining 95% of the genome into 38 equisized groups, 2.5% each

interaction_sum, interaction_count =  cooltools.saddle(
        clr,
        expected_cis,
        eigenvector_track,
        'cis',
        n_bins=N_GROUPS,
        qrange=(Q_LO,Q_HI),
        view_df=view_df
)

import warnings
from cytoolz import merge

def saddleplot(
    track,
    saddledata,
    n_bins,
    vrange=None,
    qrange=(0.0, 1.0),
    cmap="coolwarm",
    scale="log",
    vmin=0.5,
    vmax=2,
    color=None,
    title=None,
    xlabel=None,
    ylabel=None,
    clabel=None,
    fig=None,
    fig_kws=None,
    heatmap_kws=None,
    margin_kws=None,
    cbar_kws=None,
    subplot_spec=None,
):
#     warnings.warn(
#         "Generating a saddleplot will be deprecated in future versions, "
#         + "please see https://github.com/open2c_examples for examples on how to plot saddles.",
#         DeprecationWarning,
#     )

    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    from matplotlib.colors import Normalize, LogNorm
    from matplotlib import ticker
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    class MinOneMaxFormatter(ticker.LogFormatter):
        def set_locs(self, locs=None):
            self._sublabels = set([vmin % 10 * 10, vmax % 10, 1])

        def __call__(self, x, pos=None):
            if x not in [vmin, 1, vmax]:
                return ""
            else:
                return "{x:g}".format(x=x)

    track_value_col = track.columns[3]
    track_values = track[track_value_col].values

    digitized_track, binedges = cooltools.digitize(
        track, n_bins, vrange=vrange, qrange=qrange
    )
    x = digitized_track[digitized_track.columns[3]].values.astype(int).copy()
    x = x[(x > -1) & (x < len(binedges) + 1)]

    # Old version
    # hist = np.bincount(x, minlength=len(binedges) + 1)

    groupmean = track[track.columns[3]].groupby(digitized_track[digitized_track.columns[3]]).mean()

    ############################################################################################################################################
    def find_interaction_strength(saddledata:np.array):
        saddledata = pd.DataFrame(saddledata)
        
        # Add a new column 'y' as a reverse sequence (from n to 1)
        saddledata['y'] = range(len(saddledata), 0, -1)


        # Reshape the DataFrame to long format
        saddledata_long = saddledata.melt(id_vars='y', var_name='x', value_name='z')
        saddledata_long['x'] = saddledata_long['x']+1

        sdl = saddledata_long.copy()
        x_cutoff = round(0.2*saddledata.shape[0])
        y_cutoff = round(0.8*saddledata.shape[0])

        bb = sdl[(sdl['x'] < x_cutoff) & (sdl['y'] > y_cutoff)].copy()
        bb = bb.loc[bb['z']>=bb['z'].quantile(0.8)]

        aa = sdl[(sdl['x'] > y_cutoff) & (sdl['y'] < x_cutoff)].copy()
        aa = aa.loc[aa['z']>=aa['z'].quantile(0.8)]

        ab_total_PA = sdl.loc[((sdl['x']<x_cutoff) & (sdl['y']<x_cutoff)) | ((sdl['x']>y_cutoff) & (sdl['y']>y_cutoff))]
        ab_total_PA = ab_total_PA.loc[ab_total_PA['z']<=ab_total_PA['z'].quantile(0.20)]

        bb_int = round(bb['z'].sum()/ab_total_PA['z'].sum(), 2)
        aa_int = round(aa['z'].sum()/ab_total_PA['z'].sum(), 2)

        return bb_int, aa_int

    ############################################################################################################################################


    if qrange is not None:
        lo, hi = qrange
        binedges = np.linspace(lo, hi, n_bins + 1)

    # Barplot of mean values and saddledata are flanked by outlier bins
    n = saddledata.shape[0]
    X, Y = np.meshgrid(binedges, binedges)
    C = saddledata
    if (n - n_bins) == 2:
        C = C[1:-1, 1:-1]
        groupmean = groupmean[1:-1]

    # Layout
    if subplot_spec is not None:
        GridSpec = partial(GridSpecFromSubplotSpec, subplot_spec=subplot_spec)
    grid = {}
    gs = GridSpec(
        nrows=3,
        ncols=3,
        width_ratios=[0.2, 1, 0.1],
        height_ratios=[0.2, 1, 0.1],
        wspace=0.05,
        hspace=0.05,
    )

    # Figure
    if fig is None:
        fig_kws_default = dict(figsize=(5, 5))
        fig_kws = merge(fig_kws_default, fig_kws if fig_kws is not None else {})
        fig = plt.figure(**fig_kws)

    # Heatmap
    if scale == "log":
        norm = LogNorm(vmin=vmin, vmax=vmax)
    elif scale == "linear":
        norm = Normalize(vmin=vmin, vmax=vmax)
    else:
        raise ValueError("Only linear and log color scaling is supported")

    grid["ax_heatmap"] = ax = plt.subplot(gs[4])
    heatmap_kws_default = dict(cmap="coolwarm", rasterized=True)
    heatmap_kws = merge(
        heatmap_kws_default, heatmap_kws if heatmap_kws is not None else {}
    )
    img = ax.pcolormesh(X, Y, C, norm=norm, **heatmap_kws)
    plt.gca().yaxis.set_visible(False)

    # Margins
    margin_kws_default = dict(edgecolor="k", facecolor=color, linewidth=1)
    margin_kws = merge(margin_kws_default, margin_kws if margin_kws is not None else {})
    # left margin hist
    grid["ax_margin_y"] = plt.subplot(gs[3], sharey=grid["ax_heatmap"])

    plt.barh(
        binedges, height=1/len(binedges), width=groupmean, align="edge", **margin_kws
    )

    plt.xlim(plt.xlim()[1], plt.xlim()[0])  # fliplr
    plt.ylim(hi, lo)
    plt.gca().spines["top"].set_visible(False)
    plt.gca().spines["bottom"].set_visible(False)
    plt.gca().spines["left"].set_visible(False)
    plt.gca().xaxis.set_visible(False)
    # top margin hist
    grid["ax_margin_x"] = plt.subplot(gs[1], sharex=grid["ax_heatmap"])

    plt.bar(
        binedges, width=1/len(binedges), height=groupmean, align="edge", **margin_kws
    )

    plt.xlim(lo, hi)
    # plt.ylim(plt.ylim())  # correct
    plt.gca().spines["top"].set_visible(False)
    plt.gca().spines["right"].set_visible(False)
    plt.gca().spines["left"].set_visible(False)
    plt.gca().xaxis.set_visible(False)
    plt.gca().yaxis.set_visible(False)

#     # Colorbar
    grid["ax_cbar"] = plt.subplot(gs[5])
    cbar_kws_default = dict(fraction=0.8, label=clabel or "")
    cbar_kws = merge(cbar_kws_default, cbar_kws if cbar_kws is not None else {})
    if scale == "linear" and vmin is not None and vmax is not None:
        grid["ax_cbar"] = cb = plt.colorbar(img, **cbar_kws)
        # cb.set_ticks(np.arange(vmin, vmax + 0.001, 0.5))
        # # do linspace between vmin and vmax of 5 segments and trunc to 1 decimal:
        decimal = 10
        nsegments = 5
        cd_ticks = np.trunc(np.linspace(vmin, vmax, nsegments) * decimal) / decimal
        cb.set_ticks(cd_ticks)
    else:
        print('cbar')

        cb = plt.colorbar(img, format=MinOneMaxFormatter(), cax=grid["ax_cbar"], **cbar_kws)
        cb.ax.yaxis.set_minor_formatter(MinOneMaxFormatter())

    # extra settings
    grid["ax_heatmap"].set_xlim(lo, hi)
    grid["ax_heatmap"].set_ylim(hi, lo)
    grid['ax_heatmap'].grid(False)
    if title is not None:
        grid["ax_margin_x"].set_title(title)
    if xlabel is not None:
        grid["ax_heatmap"].set_xlabel(xlabel)
    if ylabel is not None:
        grid["ax_margin_y"].set_ylabel(ylabel)
    
    bb_int, aa_int = find_interaction_strength(saddledata)
    ax.text(0.12, 0.12, str(round(bb_int, 2)), ha='center', va='center', fontsize=12)
    ax.text(0.88, 0.88, str(round(aa_int, 2)), ha='center', va='center', fontsize=12)



    # Add a square around the text with a dashed line
    bb_box_x = 0# Adjust coordinates to fit the text
    bb_box_y = 0# Adjust coordinates to fit the text
    box_width, box_height = 0.2, 0.2  # Width and height of the box
    bb_box = FancyBboxPatch(
        (bb_box_x, bb_box_y), box_width, box_height,
        boxstyle="square,pad=0", edgecolor="black", linestyle="--", linewidth=1.5, facecolor="none"
    )
    ax.add_patch(bb_box)

    # Add a square around the text with a dashed line
    aa_box_x = 0.8# Adjust coordinates to fit the text
    aa_box_y = 0.8# Adjust coordinates to fit the text
    box_width, box_height = 0.2, 0.2  # Width and height of the box
    aa_box = FancyBboxPatch(
        (aa_box_x, aa_box_y), box_width, box_height,
        boxstyle="square,pad=0", edgecolor="black", linestyle="--", linewidth=1.5, facecolor="none"
    )
    ax.add_patch(aa_box)

    # Add a square around the text with a dashed line
    aa_box_x = 0.8# Adjust coordinates to fit the text
    aa_box_y = 0.8# Adjust coordinates to fit the text
    box_width, box_height = 0.2, 0.2  # Width and height of the box
    aa_box = FancyBboxPatch(
        (aa_box_x, aa_box_y), box_width, box_height,
        boxstyle="square,pad=0", edgecolor="black", linestyle="--", linewidth=1.5, facecolor="none"
    )
    ax.add_patch(aa_box)

#############################################################
    ax.text(0.12, 0.25, "B-B", ha='center', va='center', fontsize=12)
    ax.text(0.88, 0.75, "A-A", ha='center', va='center', fontsize=12)
    return grid

saddleplot(eigenvector_track,
           interaction_sum/interaction_count,
           N_GROUPS,
           qrange=(Q_LO,Q_HI),
           cbar_kws={'label':'average observed/expected contact frequency'}
          );

plt.savefig(args.save_path)