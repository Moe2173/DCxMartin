"""Copy number segments: loading them, and (later) finding which chromosome arms are lost.

A segment is a stretch of one chromosome in one sample where the copy number is the same.
seg_mean is the average log2(tumor / normal) of the probes in it: 0 = 2 copies, about -1 = one copy lost.
"""
import pandas as pd

from dc_martin import cbioportal
from dc_martin.config import ARM_LOSS_FRACTION, DATA_RAW_DIR, LOSS_THRESHOLD
from dc_martin.genome import chromosome_order

## API field name -> our column name
COLUMNS = {'sampleId': 'sample', 'chromosome': 'chrom', 'start': 'start', 'end': 'end',
           'numberOfProbes': 'n_probes', 'segmentMean': 'seg_mean'}
## cBioPortal numbers the sex chromosomes; the reference genome names them
CHROMOSOME_NAMES = {'23': 'X', '24': 'Y'}


def segments_to_frame(records):
    """API records -> one row per segment, sorted by sample and position."""
    frame = pd.DataFrame(records, columns=list(COLUMNS)).rename(columns=COLUMNS)
    frame['chrom'] = frame['chrom'].astype(str).replace(CHROMOSOME_NAMES)
    frame['order'] = frame['chrom'].map(chromosome_order)
    return frame.sort_values(['sample', 'order', 'start']).drop(columns='order').reset_index(drop=True)


def load_segments(study_id, refresh=False):
    """Segments of the study, downloaded once and then read from data/raw/ (refresh=True downloads again)."""
    cache_file = DATA_RAW_DIR / f'{study_id}_segments.csv'
    if cache_file.exists() and not refresh:
        return pd.read_csv(cache_file, dtype={'chrom': str})
    print(f'Downloading copy number segments of {study_id}...', flush=True)
    frame = segments_to_frame(cbioportal.get_copy_number_segments(study_id))
    DATA_RAW_DIR.mkdir(parents=True, exist_ok=True)
    frame.to_csv(cache_file, index=False)
    return frame


## ---------- Arm-level losses ----------

def assign_arms(segments, arms):
    """Cut each segment at the arm boundaries: one row per (segment piece, arm) with the piece's start/end.
    A segment crossing the centromere becomes two pieces, one on p and one on q."""
    pieces = segments.merge(arms[['chrom', 'arm', 'start', 'end']], on='chrom', suffixes=('', '_arm'))
    pieces['start'] = pieces[['start', 'start_arm']].max(axis=1)
    pieces['end'] = pieces[['end', 'end_arm']].min(axis=1)
    pieces = pieces[pieces['end'] > pieces['start']]
    return pieces.drop(columns=['start_arm', 'end_arm']).reset_index(drop=True)


def arm_loss_fraction(segments, arms, threshold=LOSS_THRESHOLD):
    """One row per sample x arm: measured_bp, lost_bp and fraction_lost = lost_bp / measured_bp.
    Measured = covered by any segment, so stretches without probes (e.g. acrocentric p arms) are not counted;
    arms with no segments at all get no row."""
    pieces = assign_arms(segments, arms)
    pieces['length'] = pieces['end'] - pieces['start']
    pieces['lost_length'] = pieces['length'].where(pieces['seg_mean'] < threshold, 0)
    fractions = (pieces.groupby(['sample', 'chrom', 'arm'], as_index=False)
                 .agg(measured_bp=('length', 'sum'), lost_bp=('lost_length', 'sum')))
    fractions['fraction_lost'] = fractions['lost_bp'] / fractions['measured_bp']
    return fractions


def call_arm_losses(fractions, min_fraction=ARM_LOSS_FRACTION):
    """Adds lost = True when more than min_fraction of the arm's measured length is lost."""
    return fractions.assign(lost=fractions['fraction_lost'] > min_fraction)


def arm_loss_frequency(calls):
    """One row per arm: samples measured, samples with the arm lost, percent. Most often lost first."""
    frequency = (calls.groupby(['chrom', 'arm'], as_index=False)
                 .agg(n_samples=('sample', 'nunique'), n_lost=('lost', 'sum')))
    frequency['percent_lost'] = (100 * frequency['n_lost'] / frequency['n_samples']).round(1)
    frequency.insert(0, 'arm_name', frequency['chrom'] + frequency['arm'])
    return frequency.sort_values('percent_lost', ascending=False).reset_index(drop=True)


## ---------- Single genes ----------

def gene_copy_state(segments, genes, threshold=LOSS_THRESHOLD):
    """One row per sample x gene: seg_mean at the gene and lost (seg_mean < threshold).
    When a gene spans two segments, seg_mean is their average weighted by how much of the gene each covers.
    genes: DataFrame with gene, chrom, start, end (from genome.gene_locations)."""
    overlaps = segments.merge(genes, on='chrom', suffixes=('', '_gene'))
    overlaps['overlap'] = (overlaps[['end', 'end_gene']].min(axis=1)
                           - overlaps[['start', 'start_gene']].max(axis=1))
    overlaps = overlaps[overlaps['overlap'] > 0]
    overlaps['weighted'] = overlaps['seg_mean'] * overlaps['overlap']
    states = overlaps.groupby(['sample', 'gene'], as_index=False)[['weighted', 'overlap']].sum()
    states['seg_mean'] = states['weighted'] / states['overlap']
    states['lost'] = states['seg_mean'] < threshold
    return states[['sample', 'gene', 'seg_mean', 'lost']]


def co_loss_table(states, gene_a, gene_b):
    """2x2 table: rows gene_a lost/normal, columns gene_b lost/normal, values = number of samples.
    Only samples measured at both genes are counted."""
    lost = states.pivot(index='sample', columns='gene', values='lost')[[gene_a, gene_b]].dropna().astype(bool)
    labels = {True: 'lost', False: 'normal'}
    table = pd.crosstab(lost[gene_a].map(labels), lost[gene_b].map(labels))
    table = table.reindex(index=['lost', 'normal'], columns=['lost', 'normal'], fill_value=0)
    table.index.name, table.columns.name = f'{gene_a} \ {gene_b}', None
    return table


## ---------- Extent of losses ----------

def lost_regions(segments, chrom, threshold=LOSS_THRESHOLD):
    """Lost stretches of one chromosome per sample: neighbouring lost segments merged into one region.
    One row per region: sample, chrom, start, end, length, n_segments, seg_mean (length-weighted)."""
    chrom_segments = segments[segments['chrom'] == chrom].sort_values(['sample', 'start']).copy()
    chrom_segments['is_lost'] = chrom_segments['seg_mean'] < threshold
    ## a new region starts at every lost segment whose previous segment (same sample) was not lost
    new_run = chrom_segments['is_lost'] & ~chrom_segments.groupby('sample')['is_lost'].shift(fill_value=False)
    chrom_segments['region'] = new_run.cumsum()
    lost = chrom_segments[chrom_segments['is_lost']].copy()
    lost['length'] = lost['end'] - lost['start']
    lost['weighted'] = lost['seg_mean'] * lost['length']
    regions = lost.groupby(['sample', 'region'], as_index=False).agg(
        chrom=('chrom', 'first'), start=('start', 'min'), end=('end', 'max'),
        n_segments=('start', 'size'), weighted=('weighted', 'sum'), measured=('length', 'sum'))
    regions['seg_mean'] = (regions['weighted'] / regions['measured']).round(3)
    regions['length'] = regions['end'] - regions['start']
    return regions[['sample', 'chrom', 'start', 'end', 'length', 'n_segments', 'seg_mean']]


def regions_covering(regions, genes):
    """Adds one True/False column per gene: does the lost region overlap the gene?
    Overlap, not full cover: a deletion of part of a gene (e.g. some exons of NF2) can already inactivate it."""
    regions = regions.copy()
    for gene in genes.itertuples():
        regions[f'covers_{gene.gene}'] = ((regions['chrom'] == gene.chrom) & (regions['start'] < gene.end)
                                          & (regions['end'] > gene.start))
    return regions
