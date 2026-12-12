"""Which chromosome arms are lost in a cBioPortal study, and are the given genes lost together?

Usage:
    python scripts/run_arm_losses.py                         # TCGA MESO, genes NF2 and PISD
    python scripts/run_arm_losses.py --study ov              # another TCGA PanCancer study (code or full ID)
    python scripts/run_arm_losses.py --threshold -0.2        # other loss cutoff (log2 ratio)
    python scripts/run_arm_losses.py --genes NF2 PISD LIF    # other genes (all on one chromosome)

Output: a new folder in results/arm_losses/ with tables (CSV), plots/ and summary.txt
"""
import argparse
from datetime import datetime

from dc_martin import cbioportal
from dc_martin.config import ARM_LOSS_FRACTION, DATA_RAW_DIR, GENOME_BUILD, LOSS_THRESHOLD, RESULTS_DIR
from dc_martin.genome import load_arms, load_gene_locations
from dc_martin.plots import plot_arm_frequencies, plot_region_segments
from dc_martin.segments import (arm_loss_fraction, arm_loss_frequency, call_arm_losses, co_loss_table,
                                gene_copy_state, load_segments, lost_regions, regions_covering)


def main(study_id, gene_symbols, threshold, arm_fraction, refresh):
    cbioportal.check_study_exists(study_id)
    code = study_id.split('_')[0]
    output_folder = RESULTS_DIR / 'arm_losses' / f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{code}_t{threshold}"
    (output_folder / 'plots').mkdir(parents=True)

    ## Inputs
    segments = load_segments(study_id, refresh=refresh)
    arms = load_arms()
    genes = load_gene_locations(gene_symbols)
    chrom = genes['chrom'].iloc[0]
    if genes['chrom'].nunique() > 1:
        raise SystemExit('All genes must be on the same chromosome.')
    n_samples = segments['sample'].nunique()
    print(f'{study_id}: {n_samples} samples, {len(segments)} segments', flush=True)

    ## 1. Arm-level losses
    fractions = arm_loss_fraction(segments, arms, threshold)
    calls = call_arm_losses(fractions, arm_fraction)
    frequency = arm_loss_frequency(calls)
    fractions.to_csv(output_folder / 'arm_fraction_per_sample.csv', index=False)
    frequency.to_csv(output_folder / 'arm_loss_frequency.csv', index=False)

    ## 2. Genes: lost together?
    states = gene_copy_state(segments, genes, threshold)
    states.pivot(index='sample', columns='gene', values='seg_mean').round(3).to_csv(output_folder / 'gene_copy_state.csv')
    pair = gene_symbols[:2]
    co_loss = co_loss_table(states, *pair) if len(gene_symbols) >= 2 else None
    if co_loss is not None:
        co_loss.to_csv(output_folder / f'{pair[0]}_{pair[1]}_coloss.csv')

    ## 3. Extent of the losses on the genes' chromosome
    regions = regions_covering(lost_regions(segments, chrom, threshold), genes)
    regions.to_csv(output_folder / f'chr{chrom}_lost_regions.csv', index=False)

    ## Plots
    gene_arm = arms[(arms['chrom'] == chrom) & (arms['start'] <= genes['start'].min())
                    & (arms['end'] >= genes['end'].max())].iloc[0]
    arm_name = f"{chrom}{gene_arm['arm']}"
    top = frequency.iloc[0]
    plot_arm_frequencies(frequency, output_folder / 'plots' / 'arm_loss_frequency.png',
                         f"{code.upper()}: {top['arm_name']} is the most often lost arm ({top['percent_lost']:.0f}% "
                         f"of {n_samples} tumors)\nArm lost = more than {arm_fraction:.0%} of its measured length "
                         f"below log2 ratio {threshold}", highlight=arm_name)
    arm_fractions = fractions[(fractions['chrom'] == chrom) & (fractions['arm'] == gene_arm['arm'])]
    sample_order = list(arm_fractions.sort_values('fraction_lost', ascending=False)['sample'])
    plot_region_segments(segments, sample_order, chrom, gene_arm['start'], gene_arm['end'], genes,
                         output_folder / 'plots' / f'chr{chrom}_segments.png',
                         f'{code.upper()}: copy number along {arm_name}, one row per tumor '
                         f'(sorted by fraction of {arm_name} lost)')

    ## Summary
    write_summary(output_folder / 'summary.txt', study_id, n_samples, len(segments), threshold, arm_fraction,
                  genes, frequency, arm_name, co_loss, pair, regions)
    print(f'Done. Results in {output_folder}')


def write_summary(path, study_id, n_samples, n_segments, threshold, arm_fraction, genes, frequency, arm_name,
                  co_loss, pair, regions):
    lines = [
        f'Arm-level copy number losses: {study_id}',
        f'Run: {datetime.now():%Y-%m-%d %H:%M}',
        '',
        'DATA',
        f'- cBioPortal copy number segments, {n_samples} samples, {n_segments} segments '
        f'(cached in {DATA_RAW_DIR.name}/{study_id}_segments.csv)',
        f'- Genome build {GENOME_BUILD}; arm boundaries from UCSC cytoBand, gene positions from UCSC refGene',
        '- Genes: ' + ', '.join(f'{g.gene} chr{g.chrom}:{g.start:,}-{g.end:,}' for g in genes.itertuples()),
        '',
        'METHOD',
        f'- A segment is lost when its seg_mean (log2 tumor/normal) < {threshold}',
        f'- An arm is lost when more than {arm_fraction:.0%} of its measured length is lost '
        '(measured = covered by segments; arms without probes are left out)',
        '- A gene is lost when the seg_mean at the gene (length-weighted if it spans segments) is below the cutoff',
        '',
        'RESULTS',
        'Most often lost arms:',
    ]
    for row in frequency.head(8).itertuples():
        lines.append(f'  {row.arm_name:>4}  {row.percent_lost:5.1f}%  ({row.n_lost}/{row.n_samples})')
    gene_row = frequency[frequency['arm_name'] == arm_name].iloc[0]
    lines.append(f'{arm_name} (where the genes are): rank {gene_row.name + 1} of {len(frequency)}, '
                 f'{gene_row["percent_lost"]:.1f}%')
    if co_loss is not None:
        a, b = pair
        both, a_only = co_loss.loc['lost', 'lost'], co_loss.loc['lost', 'normal']
        lines += ['', f'{a} x {b} (samples):', co_loss.to_string(),
                  f'{both} of {both + a_only} samples with {a} lost also have {b} lost.']
        hits = regions[regions[f'covers_{a}']]
        if len(hits):
            lengths = hits['length'] / 1e6
            lines.append(f'Lost regions hitting {a}: {len(hits)}; length median {lengths.median():.1f} Mb '
                         f'(range {lengths.min():.2f}-{lengths.max():.1f} Mb); '
                         f'{hits[f"covers_{b}"].sum()} also hit {b}.')
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--study', default='meso', help='TCGA PanCancer code (meso, ov, ...) or full study ID')
    parser.add_argument('--genes', nargs='+', default=['NF2', 'PISD'], help='gene symbols on one chromosome')
    parser.add_argument('--threshold', type=float, default=LOSS_THRESHOLD, help='seg_mean below this = lost')
    parser.add_argument('--arm-fraction', type=float, default=ARM_LOSS_FRACTION, help='fraction of arm lost to call it')
    parser.add_argument('--refresh', action='store_true', help='download the segments again instead of the cache')
    args = parser.parse_args()
    main(cbioportal.study_id_from(args.study), args.genes, args.threshold, args.arm_fraction, args.refresh)
