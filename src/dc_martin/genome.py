"""Reference genome information: where each chromosome arm begins and ends.

Source: UCSC cytoBand table. Every chromosome is divided into bands named p.. (short arm) or q.. (long arm);
the arm boundary is the centromere. Coordinates must match the segments' genome build (hg19 for cBioPortal TCGA).
"""
import pandas as pd
import requests

from dc_martin.config import DATA_RAW_DIR, GENOME_BUILD

CYTOBAND_URL = 'https://hgdownload.soe.ucsc.edu/goldenPath/{build}/database/cytoBand.txt.gz'
CYTOBAND_COLUMNS = ['chrom', 'start', 'end', 'band', 'stain']


def chromosome_order(chrom):
    """Sort key: chromosomes as 1, 2, ... 22, X, Y instead of text order (1, 10, 11, ...)."""
    return int(chrom) if chrom.isdigit() else {'X': 23, 'Y': 24}.get(chrom, 25)


def load_cytobands(build=GENOME_BUILD):
    """UCSC cytoBand table, downloaded once to data/raw/reference/. Chromosomes without 'chr' (e.g. '22')."""
    cache_file = DATA_RAW_DIR / 'reference' / f'cytoBand_{build}.txt.gz'
    if not cache_file.exists():
        print(f'Downloading {build} cytoBand table from UCSC...', flush=True)
        response = requests.get(CYTOBAND_URL.format(build=build), timeout=(10, 120))
        response.raise_for_status()
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_bytes(response.content)
    bands = pd.read_csv(cache_file, sep='\t', names=CYTOBAND_COLUMNS, compression='gzip')
    bands['chrom'] = bands['chrom'].str.removeprefix('chr')
    return bands


def chromosome_arms(cytobands):
    """One row per chromosome arm: chrom, arm ('p'/'q'), start, end, length (base pairs)."""
    bands = cytobands.assign(arm=cytobands['band'].str[0])
    arms = bands.groupby(['chrom', 'arm'], as_index=False).agg(start=('start', 'min'), end=('end', 'max'))
    arms['length'] = arms['end'] - arms['start']
    arms['order'] = arms['chrom'].map(chromosome_order)
    return arms.sort_values(['order', 'arm']).drop(columns='order').reset_index(drop=True)


def load_arms(build=GENOME_BUILD):
    """Chromosome arm table of the genome build."""
    return chromosome_arms(load_cytobands(build))


## ---------- Gene positions ----------

REFGENE_URL = 'https://hgdownload.soe.ucsc.edu/goldenPath/{build}/database/refGene.txt.gz'
## refGene has 16 columns; we need the chromosome, transcript start/end and gene symbol (name2)
REFGENE_COLUMNS = {2: 'chrom', 4: 'start', 5: 'end', 12: 'gene'}


def load_refgene(build=GENOME_BUILD):
    """UCSC refGene table (one row per transcript), downloaded once to data/raw/reference/ (~8 MB)."""
    cache_file = DATA_RAW_DIR / 'reference' / f'refGene_{build}.txt.gz'
    if not cache_file.exists():
        print(f'Downloading {build} refGene table from UCSC...', flush=True)
        response = requests.get(REFGENE_URL.format(build=build), timeout=(10, 300))
        response.raise_for_status()
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_bytes(response.content)
    table = pd.read_csv(cache_file, sep='\t', header=None, usecols=list(REFGENE_COLUMNS), compression='gzip')
    table = table.rename(columns=REFGENE_COLUMNS)
    table['chrom'] = table['chrom'].str.removeprefix('chr')
    return table


def gene_locations(refgene, symbols):
    """One row per gene: gene, chrom, start, end, spanning all its transcripts.
    Alternative-haplotype chromosomes (names with '_', e.g. 6_ssto_hap7) are ignored. Exits if a gene is missing."""
    transcripts = refgene[refgene['gene'].isin(symbols) & ~refgene['chrom'].str.contains('_')]
    missing = set(symbols) - set(transcripts['gene'])
    if missing:
        raise SystemExit(f'Not found in refGene: {", ".join(sorted(missing))}. Check the gene symbols.')
    locations = transcripts.groupby('gene', as_index=False).agg(chrom=('chrom', 'first'), start=('start', 'min'),
                                                                 end=('end', 'max'))
    return locations.set_index('gene').loc[list(symbols)].reset_index()


def load_gene_locations(symbols, build=GENOME_BUILD):
    """Positions of the genes on the genome build."""
    return gene_locations(load_refgene(build), symbols)
