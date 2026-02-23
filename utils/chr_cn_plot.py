import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

from .chr_arm_cn_stats import getArmPerc_forplot


  
def chromosome_view(df_segement):

    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

    CN_COLORS = {
        "biallelic_loss": "#2166ac",
        "mono_loss": "#67a9cf",
        "neutral": "#F2EFEF",
        "gain": "#fdae61",
        "amplification": "#f46d43",
        "hyperamplification": "#ED093A",
    }
    
    CYTO_COLORS = {
        "gneg": "#ffffff",
        "gpos25": "#d9d9d9",
        "gpos50": "#bdbdbd",
        "gpos75": "#737373",
        "gpos100": "#252525",
        "acen": "#ffffff",   # centromere
        "gvar": "#e0e0e0",
        "stalk": "#cccccc",
    }
    
    
    cn = df_segement
    cn = cn[['chromosome', 'start.pos', 'end.pos', 'CN_status']]
    cn["width"] = cn["end.pos"] - cn["start.pos"]
    cn = cn.groupby('chromosome', group_keys=False, sort=False).apply(lambda x: x.sort_values(by='start.pos'))
    cn['colour'] = cn["CN_status"].map(CN_COLORS)
    cn['width'] = cn['end.pos'] - cn['start.pos']
    # print (cn)
    
    
    # === Load cytoband file (hg38) ===
    cyto = pd.read_csv("/scratch/g/ndesarkar/Divin_works/REFERENCE_FILES/CHROMOSOME_CYTOBANDS/cytoBand.txt", sep="\t",
                       names=["chrom", "start", "end", "band", "stain"])
    cyto['colour'] = cyto['stain'].map(CYTO_COLORS)
    cyto['width'] = cyto['end'] - cyto['start']
    cyto['upper center'] = (cyto['start'] + cyto['end'])/2
    cyto.loc[cyto['stain'].str.contains('cen'), 'band'] = ''
    # print (cyto)
    
    
    ## plot each chromosme band based on their length
    chr_lengths = {
        chrom: cyto[cyto["chrom"] == chrom]["end"].max()
        for chrom in chrom_order}
    max_len = max(chr_lengths.values())
    
    # fig, ax = plt.subplots(figsize=(12, 2))
    fig, axes = plt.subplots(nrows=len(chrom_order),
                                ncols=1,
                                figsize=(14, 0.7 * len(chrom_order)),
                                sharex=False,
                                gridspec_kw={'hspace': 1})
    
    fig.subplots_adjust(
        left=0.1,
        right=0.9,
        top=0.95,
        bottom=0)
    
    LEFT_X = axes[0].get_position().x0 ## figure left postion
    
    for ax, chrom in zip(axes, chrom_order):
        
        cyto_chr = cyto[cyto["chrom"] == chrom]
        if cyto_chr.empty:
            ax.axis("off")
            continue
        
        cn_chr = cn[cn["chromosome"] == chrom]
        if cn_chr.empty:
            ax.axis("off")
            continue
        
        # print (cn_chr)
        
        lower_anchor= 0
        height= 1
        curve= 0.05
        
        yrange = (lower_anchor, height)
        xrange = cyto_chr[["start", "width"]].values
        chr_len = cyto_chr["end"].max()
        ymid = (max(yrange) - min(yrange)) / 2
        
        # Define and draw the centromere using the rows marked as 'cen' in the 'gieStain' column
        cen_df = cyto_chr[cyto_chr["stain"].str.contains("cen")]
        cen_start = cen_df["start"].min()
        cen_end = cen_df["end"].max()
        cen_poly = [(cen_start, lower_anchor),
                    (cen_start, height),
                    (cen_end, lower_anchor),
                    (cen_end, height)]
        
        
        # Define and draw the chromosome outline, taking into account the shape around the centromere
        outline = [
            (MplPath.MOVETO, (lower_anchor, height)),
            # Top left, bottom right: ‾\_
            (MplPath.LINETO, (cen_start, height)),
            (MplPath.LINETO, (cen_end, lower_anchor)),
            (MplPath.LINETO, (chr_len, lower_anchor)),
            # Right telomere: )
            (MplPath.LINETO, (chr_len, lower_anchor)),
            (MplPath.CURVE3, (chr_len + chr_len * curve, ymid)),
            (MplPath.LINETO, (chr_len, height)),
            # Top right, bottom left: _/‾
            (MplPath.LINETO, (cen_end, height)),
            (MplPath.LINETO, (cen_start, lower_anchor)),
            (MplPath.LINETO, (lower_anchor, lower_anchor)),
            # Left telomere: (
            (MplPath.CURVE3, (lower_anchor - chr_len * curve, ymid)),
            (MplPath.LINETO, (lower_anchor, height)),
            (MplPath.CLOSEPOLY, (lower_anchor, height)),
        ]
        
        chr_move, chr_poly = zip(*outline, strict=True)
        chr_patch = PathPatch(MplPath(chr_poly, chr_move), fill=None, joinstyle="round")
        ax.add_patch(chr_patch)
        
        # --- CN painted onto cytoband ---
        cn_xrange = cn_chr[["start.pos", "width"]].values
        cn_colors = cn_chr["colour"]
        cn_bar = ax.broken_barh(cn_xrange, yrange, facecolors=cn_colors, edgecolor='none')
        cn_bar.set_clip_path(chr_patch)
        
        ## add centromere clip
        cen_patch = PathPatch(MplPath(cen_poly), facecolor="#68020E", lw=0)
        ax.add_patch(cen_patch)
        
        # Remove axis spines and ticks for a cleaner look
        for side in ("top", "right", "bottom", "left"):
            ax.spines[side].set_visible(False)
        
        ax.set_xticks(np.arange(0, chr_len, 20_000_000))
        ax.set_xticklabels([f"{int(x/1e6)} Mb" for x in ax.get_xticks()], fontsize=10)
        ax.tick_params(axis="x", length=3)
        ax.xaxis.set_visible(True)
        
        ax.set_ylabel(chrom, fontsize=15, rotation=0, labelpad=15, va="center", ha='right')
        ax.set_yticks([])   
        ax.tick_params(axis="y", left=False)
        
        
        
        ## set the subplots width based on the chromosome length
        width_frac = chr_len / max_len
        pos = ax.get_position()
        pos_width = 0.85
        ax.set_position([LEFT_X, pos.y0, (pos_width - LEFT_X) * width_frac, pos.height])
        
            
        cap = chr_len * curve
        ax.set_xlim(-cap, chr_len + cap)
        ax.set_ylim(-0.2, 1.2)
        ax.autoscale(False)
        
    ## add legend
    legend_handles = []
    
    for label, color in CN_COLORS.items():
        patch = mpatches.Patch(color=color, label=label.title())
        legend_handles.append(patch)
    axes[0].legend(handles=legend_handles,
              loc='upper right',
              bbox_to_anchor=(0.7, -1, 0.5, 0.5),
              fontsize=13,
              frameon=False)
        
       
    #     
    # plt.tight_layout()
    # # plt.show()
    # timestr = time.strftime("%m-%d-%Y-%H%M%S")
    # plt.savefig('test__%s.pdf'%(timestr), bbox_inches='tight', dpi=500)
    
    return fig

def chromosome_arm_CN_stats_view(df):
    
    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    
    CN_COLORS = {
        "biallelic_loss": "#2166ac",
        "mono_loss": "#67a9cf",
        "neutral": "#F2EFEF",
        "gain": "#fdae61",
        "amplification": "#f46d43",
        "hyperamplification": "#ED093A",}
    
    df = df[['chr_arm', 'biallelic_loss', 'mono_loss', 'neutral', 'gain', 'amplification', 'hyperamplification']]
    df = df.set_index('chr_arm')
        
    
    df = df.apply(lambda x: x[x > 50].idxmax() if x.gt(50).any() else x.idxmax(), axis=1).reset_index()
    df['chr'] = df['chr_arm'].str.split('_').str[0]
    df['chr_arm'] = df['chr_arm'].str.split('_').str[-1]
    df = df.rename(columns={0:'CN_status'})
    
    pivot = (
    df.pivot(index="chr", columns="chr_arm", values="CN_status")
      .reindex(df["chr"].unique()))
    
    fig, ax = plt.subplots(figsize=(4.5, 8))
    
    ax.set_xlim(0, 2)
    ax.set_ylim(0, len(pivot))
    
    for y, chr_name in enumerate(pivot.index):
        for x, arm in enumerate(["p", "q"]):
            status = pivot.loc[chr_name, arm]
            color = CN_COLORS.get(status, "#FFFFFF")
    
            ax.add_patch(
                plt.Rectangle((x, len(pivot)-y-1), 1, 1, facecolor=color, edgecolor="#B7B3B3", linewidth=0.8, linestyle='--'))
            
    # axis labels
    ax.set_xticks([0.5, 1.5])
    ax.set_xticklabels(["p-arm", "q-arm"], fontsize=13)
    ax.tick_params(axis='x', top=True, labeltop=True, bottom=False, labelbottom=False)
    ax.set_yticks(np.arange(len(pivot)) + 0.5)
    ax.set_yticklabels(pivot.index[::-1], fontsize=13)
    
    ax.set_xlabel("")
    ax.set_ylabel("")
    
    ax.tick_params(length=0)
    ax.set_frame_on(False)
    
     ## add legend
    legend_handles = []
    
    for label, color in CN_COLORS.items():
        patch = mpatches.Patch(color=color, label=label.title())
        legend_handles.append(patch)
    ax.legend(handles=legend_handles,
              loc='upper left',
              bbox_to_anchor=(1, 0.5, 0.5, 0.5),
              fontsize=13,
              frameon=False)
    
    return fig

def genome_view(df_segement):
    
    # chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

    CN_COLORS = {
        "biallelic_loss": "#2166ac",
        "mono_loss": "#67a9cf",
        "neutral": "#F2EFEF",
        "gain": "#fdae61",
        "amplification": "#f46d43",
        "hyperamplification": "#ED093A",
    }
    
    CYTO_COLORS = {
        "gneg": "#ffffff",
        "gpos25": "#d9d9d9",
        "gpos50": "#bdbdbd",
        "gpos75": "#737373",
        "gpos100": "#252525",
        "acen": "#ffffff",   # centromere
        "gvar": "#e0e0e0",
        "stalk": "#cccccc",
    }
    
    
    cn = df_segement
    cn = cn[['chromosome', 'start.pos', 'end.pos', 'CN_status']]
    cn["width"] = cn["end.pos"] - cn["start.pos"]
    cn = cn.groupby('chromosome', group_keys=False, sort=False).apply(lambda x: x.sort_values(by='start.pos'))
    cn['colour'] = cn["CN_status"].map(CN_COLORS)
    cn['width'] = cn['end.pos'] - cn['start.pos']
    # print (cn)
    
    
    # === Load cytoband file (hg38) ===
    cyto = pd.read_csv("/scratch/g/ndesarkar/Divin_works/REFERENCE_FILES/CHROMOSOME_CYTOBANDS/cytoBand.txt", sep="\t",
                       names=["chrom", "start", "end", "band", "stain"])
    cyto['colour'] = cyto['stain'].map(CYTO_COLORS)
    cyto['width'] = cyto['end'] - cyto['start']
    cyto['center'] = (cyto['start'] + cyto['end'])/2
    cyto.loc[cyto['stain'].str.contains('cen'), 'band'] = ''
    # print (cyto)
    
    ##Chromosome lengths & cumulative offsets
    chrom_order = list(dict.fromkeys(cn['chromosome'].tolist()))
    
    chr_lengths = cyto.groupby("chrom")["end"].max()
    
    # cumulative genome positions
    chr_offsets = {}
    offset = 0
    for c in chrom_order:
        chr_offsets[c] = offset
        offset += chr_lengths.get(c, 0)
    
    genome_length = offset
    
    ##Convert CN segments to genome-wide coordinates
    cn["genome_start"] = cn.apply(
    lambda r: chr_offsets[r["chromosome"]] + r["start.pos"], axis=1)
    
    cn["genome_end"] = cn.apply(
        lambda r: chr_offsets[r["chromosome"]] + r["end.pos"], axis=1)
    
    ##Plot single-line genome CN track
    fig, ax = plt.subplots(figsize=(18, 3))
    
    y = 0  # single horizontal line

    # genome backbone
    ax.plot(
        [0, genome_length],
        [y, y],
        color="#ffffff",
        linewidth=1,
        solid_capstyle="round")
        
    # CN segments
    for _, row in cn.iterrows():
        ax.plot(
            [row.genome_start, row.genome_end],
            [y, y],
            linewidth=20,
            color=CN_COLORS[row.CN_status],
            solid_capstyle="butt")
        
    # chromosome boundaries
    for c in chrom_order:
        x = chr_offsets[c]
        ax.plot([x, x], [y - 0.25, y + 0.25], color="#6D6969", linewidth=1, linestyle='-')
        
    ##Chromosome labels on the same line
    xticks = []
    xticklabels = []
    
    for c in chrom_order:
        center = chr_offsets[c] + chr_lengths[c] / 2
        xticks.append(center)
        xticklabels.append(c)
    
    ax.set_xticks(xticks)
    ax.set_xticklabels(xticklabels,rotation=90, fontsize=13)
    ax.set_yticks([])
    
    ax.set_xlim(0, genome_length)
    ax.set_xlabel("")
    ax.set_title("")
    
    ## add legend
    legend_handles = []
    
    for label, color in CN_COLORS.items():
        patch = mpatches.Patch(color=color, label=label.title())
        legend_handles.append(patch)
    ax.legend(handles=legend_handles,
              loc='upper center',
              bbox_to_anchor=(0.5, -0.5),
              fontsize=13,
              frameon=False,
              ncols=len(legend_handles))
    
    return fig

def filter_genome_view(df_segement):
    
    ref_chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

    CN_COLORS = {
        "biallelic_loss": "#2166ac",
        "mono_loss": "#67a9cf",
        "neutral": "#F2EFEF",
        "gain": "#fdae61",
        "amplification": "#f46d43",
        "hyperamplification": "#ED093A",
        "not_showing":"#FFFFFF"
    }
    
    CYTO_COLORS = {
        "gneg": "#ffffff",
        "gpos25": "#d9d9d9",
        "gpos50": "#bdbdbd",
        "gpos75": "#737373",
        "gpos100": "#252525",
        "acen": "#ffffff",   # centromere
        "gvar": "#e0e0e0",
        "stalk": "#cccccc",
    }
    
    
    cn = df_segement.copy()
    # cn = cn.loc[cn['Sample_name']=='15-069K1_LIVER_S4']
    cn = cn[['Sample_name', 'chromosome', 'start.pos', 'end.pos', 'CN_status']]
    cn["width"] = cn["end.pos"] - cn["start.pos"]
    # cn = cn.groupby('chromosome', group_keys=False, sort=False).apply(lambda x: x.sort_values(by='start.pos'))
    dfs_cn = []
    for idx, grp_df in cn.groupby('Sample_name', sort=False):
        dfs_cn.append(getArmPerc_forplot(grp_df))
    cn = pd.concat(dfs_cn)
    cn['colour'] = cn["CN_status"].map(CN_COLORS)
    
    
    # === Load cytoband file (hg38) ===
    cyto = pd.read_csv("/scratch/g/ndesarkar/Divin_works/REFERENCE_FILES/CHROMOSOME_CYTOBANDS/cytoBand.txt", sep="\t",
                       names=["chrom", "start", "end", "band", "stain"])
    cyto['colour'] = cyto['stain'].map(CYTO_COLORS)
    cyto['width'] = cyto['end'] - cyto['start']
    cyto['center'] = (cyto['start'] + cyto['end'])/2
    cyto.loc[cyto['stain'].str.contains('cen'), 'band'] = ''
    # print (cyto)
    
    ##Chromosome lengths & cumulative offsets
    chrom_order = list(dict.fromkeys(cn['chromosome'].tolist()))
    chrom_order = [i for i in ref_chrom_order if i in chrom_order]
    
    chr_lengths = cyto.groupby("chrom")["end"].max()
    
    # cumulative genome positions
    chr_offsets = {}
    offset = 0
    for c in chrom_order:
        chr_offsets[c] = offset
        offset += chr_lengths.get(c, 0)
    
    genome_length = offset
    
    ##Convert CN segments to genome-wide coordinates
    cn["genome_start"] = cn.apply(
    lambda r: chr_offsets[r["chromosome"]] + r["start.pos"], axis=1)
    
    cn["genome_end"] = cn.apply(
        lambda r: chr_offsets[r["chromosome"]] + r["end.pos"], axis=1)
    
    ##Plot multi-line genome CN track
    samples =  list(dict.fromkeys(cn['Sample_name'].unique().tolist()))
    n_samples = len(samples)
    fig, ax = plt.subplots(figsize=(18, 0.5 * n_samples))
    
    y_positions = dict(zip(samples, range(n_samples)))  # multi horizontal lines

    # CN tracks per sample
    for sample in samples:
        y = y_positions[sample]
    
        sample_cn = cn[cn['Sample_name'] == sample]
    
        # backbone
        ax.plot(
            [0, genome_length],
            [y, y],
            color="#ffffff",
            linewidth=1,
            solid_capstyle="round")
    
        # CN segments
        for _, row in sample_cn.iterrows():
            ax.plot(
                [row.genome_start, row.genome_end],
                [y, y],
                linewidth=16,
                color=row.colour,
                solid_capstyle="butt")
        
    # chromosome boundaries
    for c in chrom_order:
        x = chr_offsets[c]
        ax.plot([x, x],[-0.5, n_samples - 0.5],color="#6D6969",linewidth=1, linestyle='-')
    
        
    ##Chromosome labels on the same line
    xticks = []
    xticklabels = []
    
    for c in chrom_order:
        center = chr_offsets[c] + chr_lengths[c] / 2
        xticks.append(center)
        xticklabels.append(c)
    
    ax.set_xticks(xticks)
    ax.set_xticklabels(xticklabels,rotation=90, fontsize=13)
    ax.set_yticks([])
    # ax.set_yticks(list(y_positions.values()))
    # ax.set_yticklabels(samples, fontsize=12)
    
    ax.set_xlim(0, genome_length)
    ax.set_xlabel("")
    ax.set_title("")
    
    ## add legend
    legend_handles = []
    
    for label, color in CN_COLORS.items():
        if label != 'not_showing':
            patch = mpatches.Patch(color=color, label=label.title())
            legend_handles.append(patch)
    ax.legend(handles=legend_handles,
              loc='upper center',
              # bbox_to_anchor=(0.5, -1.5),
              bbox_to_anchor=(0.5, -0.1 - (1.4 / n_samples)),
              fontsize=13,
              frameon=False,
              ncols=len(legend_handles))
    
    return fig
