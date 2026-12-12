"""Everything that talks to the cBioPortal API (https://www.cbioportal.org/api).

No analysis happens here: functions fetch data and return it as plain Python dicts/lists.
"""
import requests

BASE = 'https://www.cbioportal.org/api'
CHUNK_SIZE = 50  # genes per API request
TIMEOUT = (10, 120)  # seconds: (connect, read)


## Small helpers so every request has a timeout and raises on errors
def get(path, **params):
    response = requests.get(f'{BASE}{path}', params=params, timeout=TIMEOUT)
    response.raise_for_status()
    return response.json()


def post(path, body, **params):
    response = requests.post(f'{BASE}{path}', json=body, params=params, timeout=TIMEOUT)
    response.raise_for_status()
    return response.json()


def study_id_from(name):
    """Accept a full study ID or a TCGA PanCancer code like 'gbm'."""
    return name if '_' in name else f'{name.lower()}_tcga_pan_can_atlas_2018'


def check_study_exists(study_id):
    """Exit with a readable message if the study ID is wrong."""
    response = requests.get(f'{BASE}/studies/{study_id}', timeout=TIMEOUT)
    if response.status_code == 404:
        raise SystemExit(f"Study '{study_id}' not found on cBioPortal. Check the study ID at https://www.cbioportal.org.")
    response.raise_for_status()


def find_studies(keyword):
    """Studies whose name contains the keyword, e.g. 'lung adenocarcinoma': [(studyId, name)]."""
    return [(study['studyId'], study['name']) for study in get('/studies')
            if keyword.lower() in study['name'].lower()]


def get_molecular_profile_ids(study_id):
    return {profile['molecularProfileId'] for profile in get(f'/studies/{study_id}/molecular-profiles')}


def get_sample_list_ids(study_id):
    return {sample_list['sampleListId'] for sample_list in get(f'/studies/{study_id}/sample-lists')}


def get_molecular_profile(study_id, alteration_type='COPY_NUMBER_ALTERATION', datatype='discrete', id_ends_with=None):
    """ID of a molecular profile of the study (default: discrete copy number).
    id_ends_with picks between profiles of the same type, e.g. the different z-score profiles."""
    for profile in get(f'/studies/{study_id}/molecular-profiles'):
        if profile['molecularAlterationType'] == alteration_type and profile['datatype'].lower() == datatype.lower():
            if id_ends_with is None or profile['molecularProfileId'].endswith(id_ends_with):
                return profile['molecularProfileId']
    raise ValueError(f'No {alteration_type}/{datatype} profile in {study_id}')


def get_sample_list(study_id, list_suffix='cna'):
    """ID of a sample list of the study (cna, sequenced, rna_seq_v2_mrna, ...)."""
    sample_list_id = f'{study_id}_{list_suffix}'
    if sample_list_id in get_sample_list_ids(study_id):
        return sample_list_id
    raise ValueError(f'No {list_suffix} sample list in {study_id}')


def get_clinical_attribute_ids(study_id):
    return {attribute['clinicalAttributeId'] for attribute in get(f'/studies/{study_id}/clinical-attributes')}


def get_gene_ids(symbols):
    """Map gene symbols to Entrez IDs: {symbol: entrezGeneId}, in the order given.
    Unknown symbols are reported and skipped."""
    genes = post('/genes/fetch', symbols, geneIdType='HUGO_GENE_SYMBOL')
    found = {gene['hugoGeneSymbol']: gene['entrezGeneId'] for gene in genes}
    missing = [symbol for symbol in symbols if symbol not in found]
    if missing:
        print(f'WARNING: not found in cBioPortal, skipped: {", ".join(missing)}', flush=True)
    return {symbol: found[symbol] for symbol in symbols if symbol in found}


def fetch_by_gene(path, body, entrez_ids, **params):
    """POST a gene-level fetch in chunks of genes and group the records by gene: {entrezGeneId: [records]}."""
    entrez_ids = list(entrez_ids)
    by_gene = {entrez_id: [] for entrez_id in entrez_ids}
    for start in range(0, len(entrez_ids), CHUNK_SIZE):
        chunk = entrez_ids[start:start + CHUNK_SIZE]
        for record in post(path, {**body, 'entrezGeneIds': chunk}, **params):
            by_gene[record['entrezGeneId']].append(record)
    return by_gene


def get_copy_number(study_id, entrez_ids, profile_id=None, sample_list_id=None):
    """GISTIC copy-number calls of the genes: {entrezGeneId: [records]}."""
    profile_id = profile_id or get_molecular_profile(study_id)
    sample_list_id = sample_list_id or get_sample_list(study_id, 'cna')
    return fetch_by_gene(f'/molecular-profiles/{profile_id}/discrete-copy-number/fetch',
                         {'sampleListId': sample_list_id}, entrez_ids, discreteCopyNumberEventType='ALL')


def get_expression(study_id, datatype, id_ends_with, entrez_ids):
    """mRNA expression of the genes for every sample with RNA-seq: {entrezGeneId: {sampleId: value}}."""
    profile_id = get_molecular_profile(study_id, 'MRNA_EXPRESSION', datatype, id_ends_with)
    body = {'sampleListId': get_sample_list(study_id, 'rna_seq_v2_mrna')}
    by_gene = fetch_by_gene(f'/molecular-profiles/{profile_id}/molecular-data/fetch', body, entrez_ids)
    return {entrez_id: {record['sampleId']: record['value'] for record in records}
            for entrez_id, records in by_gene.items()}


def get_mutations(study_id, entrez_ids, profile_id=None, sample_list_id=None):
    """Mutations of the genes: {entrezGeneId: [records]}."""
    profile_id = profile_id or get_molecular_profile(study_id, 'MUTATION_EXTENDED', 'maf')
    sample_list_id = sample_list_id or get_sample_list(study_id, 'sequenced')
    return fetch_by_gene(f'/molecular-profiles/{profile_id}/mutations/fetch',
                         {'sampleListId': sample_list_id}, entrez_ids)


def get_sequenced_sample_ids(study_id):
    """Samples that were sequenced, so "no mutation record" can be told apart from "never sequenced"."""
    return get(f'/sample-lists/{get_sample_list(study_id, "sequenced")}/sample-ids')


def get_samples(study_id):
    """Every sample (with its patient and tissue type)."""
    return get(f'/studies/{study_id}/samples', pageSize=100000)


def get_copy_number_segments(study_id):
    """Copy number segments of every sample in the study: [records].
    The endpoint wants a list of (study, sample) pairs; a sample-list ID returns nothing."""
    body = [{'studyId': study_id, 'sampleId': sample['sampleId']} for sample in get_samples(study_id)]
    return post('/copy-number-segments/fetch', body)


def get_clinical_data(study_id, fields):
    """Patient clinical data for the given attributes, in one request: {patientId: {attribute: value}}."""
    records = get(f'/studies/{study_id}/clinical-data', clinicalDataType='PATIENT', pageSize=100000)
    clinical = {}
    for record in records:
        if record['clinicalAttributeId'] in fields:
            clinical.setdefault(record['patientId'], {})[record['clinicalAttributeId']] = record['value']
    return clinical
