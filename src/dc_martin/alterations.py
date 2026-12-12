"""Mutations and copy-number alterations of genes, as readable rows, plus the Excel export."""
from collections import Counter

from openpyxl import Workbook
from openpyxl.styles import Font

from . import cbioportal

## Readable names for the MAF mutation types
MUTATION_LABELS = {
    'Missense_Mutation': 'Missense',
    'Nonsense_Mutation': 'Nonsense',
    'Frame_Shift_Del': 'Frameshift deletion',
    'Frame_Shift_Ins': 'Frameshift insertion',
    'In_Frame_Del': 'In-frame deletion',
    'In_Frame_Ins': 'In-frame insertion',
    'Splice_Site': 'Splice site',
    'Splice_Region': 'Splice region',
    'Nonstop_Mutation': 'Nonstop',
    'Translation_Start_Site': 'Start codon',
    'Silent': 'Silent',
}

## How the DNA changed
VARIANT_LABELS = {
    'SNP': 'single-base substitution',
    'DNP': '2-base substitution',
    'TNP': '3-base substitution',
    'ONP': 'multi-base substitution',
    'DEL': 'deletion',
    'INS': 'insertion',
}

## GISTIC copy-number calls (putative, not measured copy counts); 0 = diploid is skipped
CNA_LABELS = {
    2: 'Amplification',
    1: 'Gain',
    -1: 'Shallow deletion (likely heterozygous)',
    -2: 'Deep deletion (likely homozygous)',
}


def available_data(study_id):
    """Which of the two data sets this study has: (has mutations, has copy number). Exits if there is neither."""
    cbioportal.check_study_exists(study_id)
    profiles = cbioportal.get_molecular_profile_ids(study_id)
    lists = cbioportal.get_sample_list_ids(study_id)
    has_mutations = f'{study_id}_mutations' in profiles and f'{study_id}_sequenced' in lists
    has_copy_number = f'{study_id}_gistic' in profiles and f'{study_id}_cna' in lists
    if not has_mutations:
        print(f"WARNING: {study_id} has no '{study_id}_mutations' profile; mutations skipped.", flush=True)
    if not has_copy_number:
        print(f"WARNING: {study_id} has no '{study_id}_gistic' copy-number profile; copy number skipped.", flush=True)
    if not (has_mutations or has_copy_number):
        raise SystemExit('Nothing to export.')
    return has_mutations, has_copy_number


def mutation_rows(study_id, gene_ids):
    """Mutations in sequenced samples, as (gene, sample, type, protein change, DNA change).
    gene_ids is {symbol: entrezGeneId}."""
    symbol_of = {entrez_id: symbol for symbol, entrez_id in gene_ids.items()}
    by_gene = cbioportal.get_mutations(study_id, gene_ids.values(), profile_id=f'{study_id}_mutations',
                                       sample_list_id=f'{study_id}_sequenced')
    rows = []
    for records in by_gene.values():
        for record in records:
            mutation_type = MUTATION_LABELS.get(record['mutationType'], record['mutationType'])
            dna_change = VARIANT_LABELS.get(record.get('variantType'), record.get('variantType') or '')
            if record.get('referenceAllele') and record.get('variantAllele'):
                dna_change += f" {record['referenceAllele']}>{record['variantAllele']}"
            rows.append((symbol_of[record['entrezGeneId']], record['sampleId'], mutation_type,
                         record.get('proteinChange') or '', dna_change))
    return rows


def copy_number_rows(study_id, gene_ids):
    """Non-diploid copy-number calls, in the same format as mutation_rows()."""
    symbol_of = {entrez_id: symbol for symbol, entrez_id in gene_ids.items()}
    by_gene = cbioportal.get_copy_number(study_id, gene_ids.values(), profile_id=f'{study_id}_gistic',
                                         sample_list_id=f'{study_id}_cna')
    return [(symbol_of[record['entrezGeneId']], record['sampleId'], CNA_LABELS[record['alteration']], '', '')
            for records in by_gene.values() for record in records if record['alteration'] in CNA_LABELS]


def export_excel(rows, genes, study_id, output_file):
    """Sheet "Alterations": one row per altered sample per gene. Sheet "Counts": one row per gene."""
    workbook = Workbook()
    type_order = list(MUTATION_LABELS.values()) + list(CNA_LABELS.values())

    def type_rank(alteration):
        return type_order.index(alteration) if alteration in type_order else len(type_order)

    # Sheet 1: one row per alteration, grouped by gene (in gene-list order), then type, then sample
    sheet = workbook.active
    sheet.title = 'Alterations'
    sheet.append(['Gene', 'Sample', 'Alteration', 'Protein change', 'DNA change'])
    gene_rank = {gene: i for i, gene in enumerate(genes)}
    for row in sorted(rows, key=lambda r: (gene_rank[r[0]], type_rank(r[2]), r[1])):
        sheet.append(list(row))
    for cell in sheet[1]:
        cell.font = Font(bold=True)
    for column, width in zip('ABCDE', (12, 18, 38, 16, 32)):
        sheet.column_dimensions[column].width = width
    sheet.freeze_panes = 'A2'
    sheet.auto_filter.ref = sheet.dimensions

    # Sheet 2: how many samples have each alteration type in each gene (one row per gene)
    counts = Counter((gene, alteration) for gene, _, alteration, _, _ in rows)
    used_types = [t for t in type_order if any(counts[(gene, t)] for gene in genes)]
    used_types += sorted({a for _, a in counts} - set(type_order))
    summary = workbook.create_sheet('Counts')
    summary.append(['Gene', 'Mutated samples', 'Total alterations'] + used_types)
    for gene in genes:
        mutated_samples = len({sample for g, sample, alteration, _, _ in rows
                               if g == gene and alteration not in CNA_LABELS.values()})
        summary.append([gene, mutated_samples, sum(counts[(gene, t)] for t in used_types)]
                       + [counts[(gene, t)] for t in used_types])
    for cell in summary[1]:
        cell.font = Font(bold=True)
    summary.column_dimensions['A'].width = 12
    summary.freeze_panes = 'B2'
    summary.append([])
    summary.append([f'Study: {study_id} (cBioPortal)'])
    summary.append(['Mutations: sequenced samples. Copy number: GISTIC calls; diploid samples are not listed.'])
    summary.append(['Heterozygous/homozygous labels for deletions are putative (GISTIC), not measured.'])
    summary.append(['A sample can appear more than once in a gene (e.g. a mutation and a copy-number change).'])

    output_file.parent.mkdir(parents=True, exist_ok=True)
    workbook.save(output_file)
    print(f'Excel workbook saved to: {output_file}')
