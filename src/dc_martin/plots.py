"""Plots of correlation results. Every plot shares one color palette and axis style."""
import matplotlib
matplotlib.use('Agg')  # draw to files, no window needed
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

from .correlation import SURVIVAL_COLUMNS, VARIABLES, columns_of, drop_small_groups, ordered_pair

## Categorical colors in fixed order (validated colorblind-safe palette)
PALETTE = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']
INK_COLOR = '#0b0b0b'
MUTED_INK = '#52514e'
GRID_COLOR = '#e4e3df'


def style_axes(ax, title, xlabel, ylabel):
    """Shared look for every plot."""
    ax.set_title(title, color=INK_COLOR, fontsize=11, loc='left')
    ax.set_xlabel(xlabel, color=MUTED_INK)
    ax.set_ylabel(ylabel, color=MUTED_INK)
    ax.tick_params(colors=MUTED_INK)
    ax.grid(True, color=GRID_COLOR, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(GRID_COLOR)


def plot_pair(table, var_a, var_b, path, gene, types=VARIABLES):
    """One plot for a pair of variables; the kind of plot follows the variable types."""
    var_a, var_b = ordered_pair(var_a, var_b, types)
    type_a, type_b = types[var_a], types[var_b]
    data = table[columns_of(var_a) + columns_of(var_b)].dropna()
    title = f'{gene}: {var_a} vs {var_b}'
    fig, ax = plt.subplots(figsize=(7, 4.5))

    if type_a == 'survival':
        time_col, event_col = SURVIVAL_COLUMNS[var_a]
        group_col = var_b
        if type_b != 'categorical':
            ## split continuous values at the median for the picture (the test stays continuous)
            group_col = f'{var_b} group'
            data[group_col] = np.where(data[var_b] >= data[var_b].median(), 'High', 'Low')
        data, small = drop_small_groups(data, group_col)
        for color, (group, group_data) in zip(PALETTE, data.groupby(group_col)):
            kmf = KaplanMeierFitter().fit(group_data[time_col], group_data[event_col], label=f'{group} (n={len(group_data)})')
            kmf.plot_survival_function(ax=ax, color=color, linewidth=2, ci_alpha=0.12,
                                       show_censors=True, censor_styles={'ms': 5, 'marker': '|'})
        style_axes(ax, title, 'Months', 'Survival probability')
        ax.set_ylim(0, 1.02)
        ax.legend(frameon=False, labelcolor=INK_COLOR)

    elif type_a == 'categorical' and type_b == 'categorical':
        data, small = drop_small_groups(data, var_a)
        data, small = drop_small_groups(data, var_b)
        crosstab = pd.crosstab(data[var_a], data[var_b], normalize='index')
        bottom = np.zeros(len(crosstab))
        for color, column in zip(PALETTE, crosstab.columns):
            ax.barh(crosstab.index.astype(str), crosstab[column], left=bottom, color=color,
                    edgecolor='white', linewidth=2, label=str(column), height=0.6)
            bottom += crosstab[column].to_numpy()
        style_axes(ax, title, f'Fraction of patients ({var_b})', var_a)
        ax.legend(frameon=False, labelcolor=INK_COLOR, bbox_to_anchor=(1, 1), loc='upper left')

    elif type_a == 'categorical':
        data, small = drop_small_groups(data, var_a)
        groups = sorted(data[var_a].unique())
        values = [data.loc[data[var_a] == group, var_b] for group in groups]
        ax.boxplot(values, widths=0.5, showfliers=False,
                   medianprops={'color': INK_COLOR, 'linewidth': 2}, boxprops={'color': MUTED_INK},
                   whiskerprops={'color': MUTED_INK}, capprops={'color': MUTED_INK})
        jitter = np.random.default_rng(0)
        for i, (color, group_values) in enumerate(zip(PALETTE, values), start=1):
            ax.scatter(i + jitter.uniform(-0.15, 0.15, len(group_values)), group_values, s=10, color=color, alpha=0.6)
        ax.set_xticks(range(1, len(groups) + 1), [f'{group}\n(n={len(v)})' for group, v in zip(groups, values)])
        style_axes(ax, title, var_a, var_b)

    else:
        ax.scatter(data[var_a], data[var_b], s=12, color=PALETTE[0], alpha=0.6)
        style_axes(ax, title, var_a, var_b)

    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor='white')
    plt.close(fig)


def plot_gene_heatmap(results, genes, path, study_id):
    """Genes (rows) x variable pairs (columns), colored by -log10(q); * = q < 0.05, gray = not tested.
    Columns are ordered by how many genes are significant for that pair."""
    results = results.assign(pair=results['varA'] + ' vs ' + results['varB'])
    tested = results[results['q_value'].notna()]
    hits = tested[tested['q_value'] < 0.05].groupby('pair').size()
    pairs = sorted(tested['pair'].unique(), key=lambda pair: (-hits.get(pair, 0), pair))
    strength = pd.DataFrame(np.nan, index=genes, columns=pairs)
    for _, row in tested.iterrows():
        strength.loc[row['gene'], row['pair']] = -np.log10(max(row['q_value'], 1e-10))

    blues = LinearSegmentedColormap.from_list('blues', ['#cde2fb', '#86b6ef', '#2a78d6', '#184f95', '#0d366b'])
    blues.set_bad('#f0efec')
    values = strength.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(4 + 0.32 * len(pairs), 3 + 0.2 * len(genes)))
    image = ax.imshow(values, cmap=blues, vmin=0, vmax=max(2, np.nanmax(values, initial=0)), aspect='auto')
    ax.set_xticks(range(len(pairs)), pairs, rotation=60, ha='right', fontsize=7, color=MUTED_INK)
    ax.set_yticks(range(len(genes)), genes, fontsize=7, color=MUTED_INK)
    for i in range(len(genes)):
        for j in range(len(pairs)):
            if pd.notna(values[i, j]) and values[i, j] > -np.log10(0.05):
                ax.text(j, i, '*', ha='center', va='center', fontsize=8,
                        color='white' if values[i, j] > 1.2 else INK_COLOR)
    for side in ax.spines.values():
        side.set_visible(False)
    colorbar = fig.colorbar(image, ax=ax, shrink=0.5)
    colorbar.set_label('-log10(q)   (1.3 = q of 0.05)', color=MUTED_INK)
    ax.set_title(f'{len(genes)} genes ({study_id}): every gene variable vs every other variable\n'
                 'q = Benjamini-Hochberg across all genes and pairs; * = q < 0.05; gray = not tested',
                 color=INK_COLOR, fontsize=11, loc='left')
    fig.tight_layout()
    fig.savefig(path, dpi=150, facecolor='white')
    plt.close(fig)


## ---------- Copy number plots ----------

## Diverging blue (loss) <-> neutral gray (no change) <-> red (gain), equal steps per arm
COPY_NUMBER_COLORS = LinearSegmentedColormap.from_list(
    'copy_number', ['#0d366b', '#2a78d6', '#86b6ef', '#efefef', '#f2a0a0', '#e34948', '#9e2423'])
OTHER_BAR_COLOR = '#c9c8c4'


def plot_arm_frequencies(frequency, path, title, highlight):
    """Bar per chromosome arm (most often lost first); the highlighted arm in blue, the rest gray."""
    fig, ax = plt.subplots(figsize=(11, 4.5))
    colors = [PALETTE[0] if arm == highlight else OTHER_BAR_COLOR for arm in frequency['arm_name']]
    ax.bar(frequency['arm_name'], frequency['percent_lost'], color=colors, width=0.7)
    for x, row in enumerate(frequency.itertuples()):
        if row.arm_name == highlight:
            ax.text(x, row.percent_lost + 1, f'{row.percent_lost:.0f}%', ha='center', va='bottom',
                    color=INK_COLOR, fontsize=10, fontweight='bold')
    style_axes(ax, title, 'Chromosome arm', '% of tumors with arm lost')
    ax.grid(False, axis='x')
    ax.tick_params(axis='x', labelsize=8, rotation=90)
    ax.set_ylim(0, frequency['percent_lost'].max() + 8)  # room for the label above the tallest bar
    ax.margins(x=0.01)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def plot_region_segments(segments, sample_order, chrom, start, end, genes, path, title):
    """One row per sample (top = first in sample_order), segments colored by seg_mean, genes as dashed lines."""
    fig, ax = plt.subplots(figsize=(9, 2.5 + 0.06 * len(sample_order)))
    rows = {sample: i for i, sample in enumerate(sample_order)}
    data = segments[(segments['chrom'] == chrom) & segments['sample'].isin(rows)]
    norm = matplotlib.colors.Normalize(vmin=-1, vmax=1, clip=True)
    for segment in data.itertuples():
        ax.broken_barh([(segment.start / 1e6, (segment.end - segment.start) / 1e6)], (rows[segment.sample] - 0.5, 1),
                       facecolors=COPY_NUMBER_COLORS(norm(segment.seg_mean)))
    ## gene lines; labels above the plot, alternating left/right of the line so neighbouring genes don't overlap
    for i, gene in enumerate(genes.sort_values('start').itertuples()):
        middle = (gene.start + gene.end) / 2e6
        ax.axvline(middle, color=INK_COLOR, linewidth=1, linestyle=(0, (4, 3)))
        ax.text(middle, 1.01, f' {gene.gene} ' , transform=ax.get_xaxis_transform(), ha='right' if i % 2 == 0 else 'left',
                va='bottom', color=INK_COLOR, fontsize=9, fontweight='bold')
    ## x range: the measured part of the region (no probes e.g. near the centromere)
    ax.set_xlim(max(start, data['start'].min()) / 1e6, min(end, data['end'].max()) / 1e6)
    ax.set_ylim(len(sample_order) - 0.5, -0.5)
    ax.set_yticks([])
    style_axes(ax, title, f'Position on chromosome {chrom} (Mb, hg19)', f'Tumors (n={len(sample_order)})')
    ax.set_title(title, color=INK_COLOR, fontsize=11, loc='left', pad=20)  # room for the gene labels
    ax.grid(False)
    colorbar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=COPY_NUMBER_COLORS), ax=ax, shrink=0.6,
                            ticks=[-1, -0.3, 0, 0.58, 1])
    colorbar.ax.set_yticklabels(['-1  (1 copy)', '-0.3  (loss cutoff)', '0  (2 copies)', '0.58  (3 copies)', '1'],
                                fontsize=7, color=MUTED_INK)
    colorbar.set_label('log2(tumor / normal)', color=MUTED_INK)
    colorbar.outline.set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)
