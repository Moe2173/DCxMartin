"""List every mutation and copy-number alteration in a list of genes (cBioPortal).

Usage:
    python scripts/export_mutations.py              # genes from data/gene_lists/genes.txt, TCGA LUAD
    python scripts/export_mutations.py BRAF PTDSS1  # genes given on the command line
    python scripts/export_mutations.py --study gbm  # another TCGA PanCancer study (code or full study ID)

Output: results/mutations/gene_mutations_<study>.xlsx (e.g. gene_mutations_luad.xlsx)
"""
import argparse
from collections import Counter

from dc_martin import alterations, cbioportal
from dc_martin.config import DEFAULT_STUDY, RESULTS_DIR
from dc_martin.genes import read_gene_list


def output_file_for(study_id, typed_genes):
    """File name: study, plus the genes when they were typed on the command line,
    so a quick look at a few genes never overwrites the full genes.txt export."""
    name = study_id.replace('_tcga_pan_can_atlas_2018', '')
    if typed_genes:
        name += '_' + ('_'.join(typed_genes) if len(typed_genes) <= 3 else f'{len(typed_genes)}genes')
    return RESULTS_DIR / 'mutations' / f'gene_mutations_{name}.xlsx'


def main():
    parser = argparse.ArgumentParser(description='Export mutations and copy-number calls of genes to Excel.')
    parser.add_argument('genes', nargs='*', help='gene symbols (default: data/gene_lists/genes.txt)')
    parser.add_argument('--study', default=DEFAULT_STUDY, help=f'study code (e.g. gbm) or full study ID (default: {DEFAULT_STUDY})')
    args = parser.parse_args()
    study_id = cbioportal.study_id_from(args.study)

    has_mutations, has_copy_number = alterations.available_data(study_id)
    requested = args.genes or read_gene_list()
    gene_ids = cbioportal.get_gene_ids(requested)
    genes = list(gene_ids)
    rows = []
    if has_mutations:
        print(f'Fetching mutations for {len(genes)} genes in {study_id}...', flush=True)
        rows += alterations.mutation_rows(study_id, gene_ids)
    if has_copy_number:
        print('Fetching copy-number calls...', flush=True)
        rows += alterations.copy_number_rows(study_id, gene_ids)

    for gene in genes:
        counts = Counter(alteration for g, _, alteration, _, _ in rows if g == gene)
        print(f'{gene}: ' + (', '.join(f'{alteration} {n}' for alteration, n in counts.most_common()) or 'no alterations'))
    alterations.export_excel(rows, genes, study_id, output_file_for(study_id, args.genes))


if __name__ == '__main__':
    main()
