"""Tables and text summaries of a correlation run."""
from datetime import datetime

import pandas as pd

from .correlation import MIN_GROUP_SIZE


def gene_overview(genes, tables, results, cox):
    """One row per gene: data available, number of significant pairs, adjusted expression hazard ratio."""
    rows = []
    for gene in genes:
        table = tables[gene]
        gene_results = results[results['gene'] == gene]
        row = {
            'gene': gene,
            'patients_with_expression': int(table['expression_z'].notna().sum()),
            'patients_mutated': int((table['mutated'] == 'Mutated').sum()),
            'patients_cna_altered': int(table['copy_number'].isin([-2, -1, 1, 2]).sum()),
            'pairs_tested': int(gene_results['p_value'].notna().sum()),
            'pairs_significant': int((gene_results['q_value'] < 0.05).sum()),
        }
        if gene in cox.index:
            row.update(cox.loc[gene, ['hazard_ratio', 'ci_lower', 'ci_upper', 'p_value', 'q_value']]
                       .add_prefix('expression_os_adjusted_').to_dict())
        rows.append(row)
    return pd.DataFrame(rows)


def write_summary(path, study_id, genes, failed, results, cox, patients_used, patients_in_study):
    """Readable summary of the run; written to `path` and returned as text."""
    significant = results[results['q_value'] < 0.05]
    cox_significant = cox[cox['q_value'] < 0.05]
    lines = [
        f'Correlation analysis of {len(genes)} genes, {study_id}',
        f'Run: {datetime.now().isoformat(timespec="seconds")}',
        '',
        f'Patients with a primary tumor sample (used): {patients_used} of {patients_in_study} in the study',
    ]
    if patients_used < 0.8 * patients_in_study:
        lines.append('  WARNING: most samples in this study are not primary tumors (e.g. metastatic); results cover only a subset.')
    lines += [
        f'Genes analyzed: {len(genes)}' + (f' (failed: {", ".join(f"{g} [{e}]" for g, e in failed.items())})' if failed else ''),
        f'Tests run: {results["p_value"].notna().sum()} (skipped: {results["p_value"].isna().sum()}, see note column)',
        f'Significant after Benjamini-Hochberg correction across ALL genes and pairs (q < 0.05): {len(significant)}',
    ]
    for _, row in significant.iterrows():
        lines.append(f"  {row['gene']}: {row['varA']} vs {row['varB']}: {row['test']}, q = {row['q_value']:.3g}, "
                     f"{row['effect_measure']} {row['effect_size']:.2f} {row['effect_detail']}".rstrip())
    adjusted_for = ', '.join(sorted(set(cox['adjusted_for']))) if len(cox) else 'not run'
    lines += ['', f'Adjusted Cox model per gene (expression_z + {adjusted_for}), expression hazard ratio for overall survival:',
              f'  significant genes (q < 0.05 across genes): {len(cox_significant)}']
    for gene, row in cox_significant.iterrows():
        lines.append(f"  {gene}: HR per 1 SD = {row['hazard_ratio']:.2f} "
                     f"(95% CI {row['ci_lower']:.2f}-{row['ci_upper']:.2f}), q = {row['q_value']:.3g}")
    lines += ['', 'Notes:',
              '- Exploratory, mostly unadjusted tests; correlation is not causation.',
              '- Only pairs involving a gene variable are tested; clinical-only pairs are the same for every gene.',
              '- Copy number vs expression of the same gene is expected to be significant for most genes (dosage).',
              '- Survival is always tested with censoring (log-rank / Cox), never by correlating raw months.',
              f'- Groups with fewer than {MIN_GROUP_SIZE} patients are dropped from a test; see the note column.']
    text = '\n'.join(lines)
    path.write_text(text + '\n', encoding='utf-8')
    return text
