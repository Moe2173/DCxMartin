"""Turn raw cBioPortal data into one table per gene: one row per patient, one column per variable."""
import numpy as np
import pandas as pd

from . import cbioportal

## Clinical attributes the patient table uses
CLINICAL_FIELDS = ['OS_MONTHS', 'OS_STATUS', 'PFS_MONTHS', 'PFS_STATUS', 'DSS_MONTHS', 'DSS_STATUS',
                   'AGE', 'SEX', 'RACE', 'AJCC_PATHOLOGIC_TUMOR_STAGE', 'BUFFA_HYPOXIA_SCORE']

## Sample types that count as the primary tumor (leukemias like LAML have no solid tumor)
PRIMARY_SAMPLE_TYPES = {'Primary Solid Tumor', 'Primary Blood Tumor'}


def fetch_patient_data(study_id, entrez_ids):
    """Fetch everything build_patient_table() needs, for all genes at once.
    Returns a function that gives build_patient_table()'s arguments for one gene."""
    entrez_ids = list(entrez_ids)
    print('Fetching samples...', flush=True)
    samples = cbioportal.get_samples(study_id)
    print(f'Fetching copy number ({len(entrez_ids)} genes)...', flush=True)
    copy_number = cbioportal.get_copy_number(study_id, entrez_ids)
    print('Fetching expression...', flush=True)
    expression_z = cbioportal.get_expression(study_id, 'z-score', '_rna_seq_v2_mrna_median_all_sample_Zscores', entrez_ids)
    expression_raw = cbioportal.get_expression(study_id, 'continuous', '_rna_seq_v2_mrna', entrez_ids)
    print('Fetching mutations...', flush=True)
    mutations = cbioportal.get_mutations(study_id, entrez_ids)
    sequenced_ids = cbioportal.get_sequenced_sample_ids(study_id)
    print('Fetching clinical data...', flush=True)
    clinical = cbioportal.get_clinical_data(study_id, CLINICAL_FIELDS)

    def data_for(entrez_id):
        return (samples, copy_number[entrez_id], expression_z[entrez_id], expression_raw[entrez_id],
                sequenced_ids, mutations[entrez_id], clinical)
    return data_for


def parse_number(value):
    """Turn API text into a number; anything unreadable, negative or infinite becomes NaN."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return np.nan
    return number if np.isfinite(number) and number >= 0 else np.nan


def parse_event(value):
    """'1:DECEASED' / '1:PROGRESSION' -> 1, '0:LIVING' / '0:CENSORED' -> 0, anything else -> NaN."""
    if isinstance(value, str) and value.startswith('1:'):
        return 1
    if isinstance(value, str) and value.startswith('0:'):
        return 0
    return np.nan


def parse_stage(value):
    """'STAGE IIIA' -> 3."""
    if not isinstance(value, str) or not value.upper().startswith('STAGE '):
        return np.nan
    roman = value.upper().replace('STAGE ', '').rstrip('ABC')
    return {'I': 1, 'II': 2, 'III': 3, 'IV': 4}.get(roman, np.nan)


def build_patient_table(samples, copy_number, expression_z, expression_raw, sequenced_ids, mutations, clinical):
    """One row per patient. Everything is joined by sample/patient ID, never by list order.
    Missing data stays NaN (a missing CNA call is NOT diploid)."""
    ## one primary tumor sample per patient: first sample ID alphabetically
    sample_of = {}
    for sample in sorted(samples, key=lambda s: s['sampleId']):
        if sample['sampleType'] in PRIMARY_SAMPLE_TYPES:
            sample_of.setdefault(sample['patientId'], sample['sampleId'])

    cna = {record['sampleId']: record['alteration'] for record in copy_number}
    mutation_types = {}
    for record in mutations:
        mutation_types.setdefault(record['sampleId'], set()).add(record['mutationType'])
    sequenced = set(sequenced_ids)

    rows = []
    for patient_id, sample_id in sorted(sample_of.items()):
        info = clinical.get(patient_id, {})
        if sample_id not in sequenced:
            mutated, mutation_type = np.nan, np.nan
        elif sample_id in mutation_types:
            mutated, mutation_type = 'Mutated', ';'.join(sorted(mutation_types[sample_id]))
        else:
            mutated, mutation_type = 'Wild-type', 'Wild-type'
        raw = expression_raw.get(sample_id)

        rows.append({
            'patientId': patient_id,
            'sampleId': sample_id,
            'copy_number': cna.get(sample_id, np.nan),
            'expression_z': expression_z.get(sample_id, np.nan),
            'expression_log2': np.log2(raw + 1) if raw is not None and raw >= 0 else np.nan,
            'mutated': mutated,
            'mutation_type': mutation_type,
            'os_months': parse_number(info.get('OS_MONTHS')),
            'os_event': parse_event(info.get('OS_STATUS')),
            'pfs_months': parse_number(info.get('PFS_MONTHS')),
            'pfs_event': parse_event(info.get('PFS_STATUS')),
            'dss_months': parse_number(info.get('DSS_MONTHS')),
            'dss_event': parse_event(info.get('DSS_STATUS')),
            'age': parse_number(info.get('AGE')),
            'sex': info.get('SEX', np.nan),
            'race': info.get('RACE', np.nan),
            'stage': parse_stage(info.get('AJCC_PATHOLOGIC_TUMOR_STAGE')),
            'hypoxia': pd.to_numeric(info.get('BUFFA_HYPOXIA_SCORE'), errors='coerce'),  # can be negative, so not parse_number
        })

    table = pd.DataFrame(rows)
    table['cna_group'] = table['copy_number'].map({-2: 'Deletion', -1: 'Deletion', 0: 'Diploid', 1: 'Gain/Amp', 2: 'Gain/Amp'})
    median = table['expression_z'].median()
    table['expression_group'] = pd.Series(np.where(table['expression_z'] >= median, 'High', 'Low'),
                                          dtype=object).where(table['expression_z'].notna())
    return table
