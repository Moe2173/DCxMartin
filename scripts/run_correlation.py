"""Correlate genes with clinical variables in a cBioPortal study.

Usage:
    python scripts/run_correlation.py               # genes from data/gene_lists/genes.txt, TCGA LUAD
    python scripts/run_correlation.py PTDSS1 BRAF   # genes given on the command line
    python scripts/run_correlation.py --study gbm   # another TCGA PanCancer study (code or full study ID)

Output: a new folder in results/correlation/ with tables, plots and summary.txt
"""
import argparse
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

from dc_martin import cbioportal
from dc_martin.config import DEFAULT_STUDY, RESULTS_DIR
from dc_martin.correlation import GENE_VARIABLES, add_q_values, correlate_all, cox_analysis, usable_covariates
from dc_martin.genes import read_gene_list
from dc_martin.patient_table import build_patient_table, fetch_patient_data
from dc_martin.plots import plot_gene_heatmap, plot_pair
from dc_martin.reports import gene_overview, write_summary


def main(requested, study_id):
    print(f'Study: {study_id}', flush=True)
    output_folder = RESULTS_DIR / 'correlation' / f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{study_id.split('_')[0]}"
    for folder in ('plots', 'patient_tables'):
        (output_folder / folder).mkdir(parents=True)

    gene_ids = cbioportal.get_gene_ids(requested)
    data_for = fetch_patient_data(study_id, gene_ids.values())

    ## Per gene: patient table, tests, adjusted Cox. One failing gene is logged and skipped.
    tables, all_results, cox_rows, failed = {}, [], [], {}
    for gene, entrez_id in gene_ids.items():
        print(f'Correlating {gene}...', flush=True)
        try:
            table = build_patient_table(*data_for(entrez_id))
            table.to_csv(output_folder / 'patient_tables' / f'{gene}.csv', index=False)
            results = correlate_all(table, against=GENE_VARIABLES).drop(columns='q_value')
            all_results.append(results.assign(gene=gene))
            tables[gene] = table
        except Exception as error:
            failed[gene] = f'{type(error).__name__}: {error}'
            print(f'  FAILED: {failed[gene]}', flush=True)
            continue
        try:
            covariates = usable_covariates(table)
            summary, n, events = cox_analysis(table, covariates)
            cox_rows.append({'gene': gene, **summary.loc['expression_z'].to_dict(), 'n': n, 'deaths': events,
                             'adjusted_for': ' + '.join(covariates[1:]) or 'nothing'})
        except Exception as error:
            print(f'  adjusted Cox skipped: {type(error).__name__}: {error}', flush=True)

    genes = list(tables)
    if not genes:
        raise SystemExit('No gene could be analyzed.')

    ## Multiple-testing correction over every test of every gene
    results = add_q_values(pd.concat(all_results, ignore_index=True))
    results = results[['gene'] + [c for c in results.columns if c != 'gene']]
    cox = pd.DataFrame(cox_rows, columns=['gene', 'hazard_ratio', 'ci_lower', 'ci_upper', 'p_value',
                                          'n', 'deaths', 'adjusted_for']).set_index('gene')
    cox['q_value'] = stats.false_discovery_control(cox['p_value']) if len(cox) else np.nan
    cox = cox.sort_values('q_value')
    overview = gene_overview(genes, tables, results, cox)

    results.to_csv(output_folder / 'all_genes_results.csv', index=False)
    cox.to_csv(output_folder / 'cox_adjusted_expression.csv')
    overview.to_csv(output_folder / 'gene_overview.csv', index=False)
    with pd.ExcelWriter(output_folder / 'results.xlsx') as excel:
        overview.to_excel(excel, sheet_name='Gene overview', index=False)
        results[results['q_value'] < 0.05].to_excel(excel, sheet_name='Significant (q<0.05)', index=False)
        results.to_excel(excel, sheet_name='All tests', index=False)
        cox.to_excel(excel, sheet_name='Adjusted Cox (expression)')

    print('Plotting...', flush=True)
    plot_gene_heatmap(results, genes, output_folder / 'heatmap_genes_by_pair.png', study_id)
    significant = results.loc[results['q_value'] < 0.05, ['gene', 'varA', 'varB']]
    for gene, var_a, var_b in significant.itertuples(index=False, name=None):
        plot_pair(tables[gene], var_a, var_b, output_folder / 'plots' / f'{gene}__{var_a}__{var_b}.png', gene)

    samples = data_for(next(iter(gene_ids.values())))[0]
    patients_in_study = len({sample['patientId'] for sample in samples})
    print(write_summary(output_folder / 'summary.txt', study_id, genes, failed, results, cox,
                        len(tables[genes[0]]), patients_in_study))
    print(f'\nSaved to {output_folder}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Correlate genes with clinical variables in a cBioPortal study.')
    parser.add_argument('genes', nargs='*', help='gene symbols (default: data/gene_lists/genes.txt)')
    parser.add_argument('--study', default=DEFAULT_STUDY, help=f'study code (e.g. gbm) or full study ID (default: {DEFAULT_STUDY})')
    args = parser.parse_args()
    main(args.genes or read_gene_list(), cbioportal.study_id_from(args.study))
