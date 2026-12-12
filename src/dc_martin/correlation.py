"""The correlation engine: picks the right statistical test for each pair of variables.

Works on a patient table (see patient_table.py); knows nothing about APIs or files.
"""
from itertools import combinations

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test
from scipy import stats

MIN_GROUP_SIZE = 10

## Every variable the engine can correlate, and its type.
## To add a variable: add a column in patient_table.build_patient_table() and one line here.
VARIABLES = {
    'copy_number': 'ordinal',          # -2..2 GISTIC call
    'cna_group': 'categorical',        # Deletion / Diploid / Gain/Amp
    'expression_z': 'continuous',      # mRNA z-score
    'mutated': 'categorical',          # Mutated / Wild-type
    'mutation_type': 'categorical',    # Missense_Mutation, ... / Wild-type
    'age': 'continuous',
    'sex': 'categorical',
    'race': 'categorical',
    'stage': 'ordinal',                # 1..4
    'overall_survival': 'survival',
    'pfs': 'survival',
    'dss': 'survival',                 # disease-specific survival (cancer deaths only)
    'hypoxia': 'continuous',           # Buffa hypoxia score
}

## Survival variables are two columns: time (months) and event (1 = death/progression, 0 = censored)
SURVIVAL_COLUMNS = {
    'overall_survival': ('os_months', 'os_event'),
    'pfs': ('pfs_months', 'pfs_event'),
    'dss': ('dss_months', 'dss_event'),
}

## Variables measured from the same data; correlating them with each other is trivial
SAME_SOURCE = [{'copy_number', 'cna_group'}, {'mutated', 'mutation_type'}]

## Variables that describe the gene. Only pairs involving one of these are tested;
## clinical-vs-clinical pairs (e.g. age vs stage) are the same for every gene.
GENE_VARIABLES = ['copy_number', 'cna_group', 'expression_z', 'mutated', 'mutation_type']

## Adjusted Cox model run for every gene: does expression matter after age, sex and stage?
## A covariate a study lacks (e.g. no stage in GBM, one sex in PRAD) is left out; see the adjusted_for column.
COX_COVARIATES = ['expression_z', 'age', 'sex', 'stage']
COX_MIN_COVERAGE = 0.8  # a covariate is used only if known for at least 80% of patients

## Put survival first, then categorical, so each combination of types is handled once
TYPE_ORDER = {'survival': 0, 'categorical': 1, 'continuous': 2, 'ordinal': 2}


def ordered_pair(var_a, var_b, types=VARIABLES):
    """Swap the pair if needed so survival comes first, then categorical."""
    if TYPE_ORDER[types[var_a]] > TYPE_ORDER[types[var_b]]:
        return var_b, var_a
    return var_a, var_b


def columns_of(var):
    """Columns that hold a variable (survival variables use two)."""
    return list(SURVIVAL_COLUMNS.get(var, (var,)))


def drop_small_groups(data, column):
    """Drop categories with too few patients; returns the data and the dropped categories."""
    counts = data[column].value_counts()
    small = sorted(counts[counts < MIN_GROUP_SIZE].index)
    return data[~data[column].isin(small)], small


def median_survival(data, time_col, event_col, group_col):
    """Median survival per group, as text."""
    parts = []
    for group, group_data in data.groupby(group_col):
        kmf = KaplanMeierFitter().fit(group_data[time_col], group_data[event_col])
        median = kmf.median_survival_time_
        parts.append(f'{group}: {median:.1f}' if np.isfinite(median) else f'{group}: not reached')
    return '; '.join(parts)


def correlate(table, var_a, var_b, types=VARIABLES):
    """Test one pair of variables; the test is chosen from the variable types."""
    row = {'varA': var_a, 'varB': var_b, 'test': '', 'n': 0, 'statistic': np.nan,
           'effect_measure': '', 'effect_size': np.nan, 'effect_detail': '', 'p_value': np.nan, 'note': ''}

    var_a, var_b = ordered_pair(var_a, var_b, types)
    type_a, type_b = types[var_a], types[var_b]

    if type_a == 'survival' and type_b == 'survival':
        row['note'] = 'both variables are survival outcomes'
        return row

    data = table[columns_of(var_a) + columns_of(var_b)].dropna()
    notes = []
    for var in (var_a, var_b):
        if types[var] == 'categorical':
            data, small = drop_small_groups(data, var)
            if small:
                notes.append(f'dropped {var} groups with <{MIN_GROUP_SIZE} patients: {", ".join(map(str, small))}')
    row['n'] = len(data)

    ## guardrails: enough patients, enough groups, something varies
    for var in (var_a, var_b):
        if types[var] == 'categorical' and data[var].nunique() < 2:
            notes.append(f'{var} has fewer than 2 groups with >={MIN_GROUP_SIZE} patients')
        elif types[var] in ('continuous', 'ordinal') and data[var].nunique() < 2:
            notes.append(f'{var} has only one value')
    if type_a == 'survival' and data[SURVIVAL_COLUMNS[var_a][1]].sum() == 0:
        notes.append('no events')
    if len(data) < MIN_GROUP_SIZE:
        notes.append(f'fewer than {MIN_GROUP_SIZE} patients')
    row['note'] = '; '.join(notes)
    if any(not note.startswith('dropped') for note in notes):
        return row

    if type_a == 'survival' and type_b == 'categorical':
        time_col, event_col = SURVIVAL_COLUMNS[var_a]
        result = multivariate_logrank_test(data[time_col], data[var_b], data[event_col])
        row.update(test='log-rank', statistic=result.test_statistic, p_value=result.p_value,
                   effect_measure='median months',
                   effect_detail=median_survival(data, time_col, event_col, var_b))

    elif type_a == 'survival':
        time_col, event_col = SURVIVAL_COLUMNS[var_a]
        model = data[[time_col, event_col, var_b]].copy()
        unit = '1 step'
        if type_b == 'continuous':
            model[var_b] = (model[var_b] - model[var_b].mean()) / model[var_b].std()
            unit = '1 SD'
        cox = CoxPHFitter().fit(model, time_col, event_col)
        summary = cox.summary.loc[var_b]
        row.update(test='Cox PH', statistic=summary['z'], p_value=summary['p'],
                   effect_measure=f'hazard ratio per {unit}', effect_size=summary['exp(coef)'],
                   effect_detail=f"95% CI {summary['exp(coef) lower 95%']:.2f}-{summary['exp(coef) upper 95%']:.2f}")

    elif type_a == 'categorical' and type_b == 'categorical':
        crosstab = pd.crosstab(data[var_a], data[var_b])
        chi2 = stats.chi2_contingency(crosstab, correction=False)[0]
        cramers_v = np.sqrt(chi2 / (len(data) * (min(crosstab.shape) - 1)))
        if crosstab.shape == (2, 2):
            odds_ratio, p = stats.fisher_exact(crosstab)
            row.update(test='Fisher exact', statistic=odds_ratio, p_value=p, effect_detail=f'odds ratio {odds_ratio:.2f}')
        else:
            chi2, p, dof, expected = stats.chi2_contingency(crosstab)
            row.update(test='chi-square', statistic=chi2, p_value=p)
            if (expected < 5).any():
                row['note'] = '; '.join(filter(None, [row['note'], 'some expected counts <5']))
        row.update(effect_measure="Cramer's V", effect_size=cramers_v)

    elif type_a == 'categorical':
        groups = {name: values[var_b] for name, values in data.groupby(var_a)}
        medians = '; '.join(f'{name}: {values.median():.2f}' for name, values in groups.items())
        if len(groups) == 2:
            (name_a, values_a), (name_b, values_b) = groups.items()
            u, p = stats.mannwhitneyu(values_a, values_b)
            rank_biserial = 1 - 2 * u / (len(values_a) * len(values_b))
            row.update(test='Mann-Whitney', statistic=u, p_value=p,
                       effect_measure=f'rank-biserial ({name_b} vs {name_a})', effect_size=rank_biserial)
        else:
            h, p = stats.kruskal(*groups.values())
            row.update(test='Kruskal-Wallis', statistic=h, p_value=p,
                       effect_measure='epsilon squared', effect_size=h / (len(data) - 1))
        row['effect_detail'] = f'median {var_b}: {medians}'

    else:
        rho, p = stats.spearmanr(data[var_a], data[var_b])
        row.update(test='Spearman', statistic=rho, p_value=p, effect_measure='rho', effect_size=rho)

    return row


def correlate_all(table, types=VARIABLES, against=None):
    """Correlate every pair of variables (or only pairs involving `against`), then add
    Benjamini-Hochberg q-values because many tests are run."""
    rows = []
    for var_a, var_b in combinations(types, 2):
        if {var_a, var_b} in SAME_SOURCE:
            continue
        if against and var_a not in against and var_b not in against:
            continue
        rows.append(correlate(table, var_a, var_b, types))

    results = pd.DataFrame(rows, columns=['varA', 'varB', 'test', 'n', 'statistic', 'effect_measure',
                                          'effect_size', 'effect_detail', 'p_value', 'note'])
    return add_q_values(results)


def add_q_values(results):
    """Benjamini-Hochberg q-values over every tested row (untested rows stay NaN), sorted best first.
    Run it once over ALL genes' results so the correction covers every test in the run."""
    results = results.copy()
    tested = results['p_value'].notna()
    results['q_value'] = np.nan
    if tested.any():
        results.loc[tested, 'q_value'] = stats.false_discovery_control(results.loc[tested, 'p_value'].astype(float))
    return results.sort_values(['q_value', 'p_value'], na_position='last').reset_index(drop=True)


def cox_analysis(table, covariates, survival='overall_survival', types=VARIABLES):
    """Cox model with several variables at once, e.g. does expression still matter after age, sex and stage?
    Continuous variables are per 1 SD, ordinal per 1 step, categorical vs. their first group."""
    time_col, event_col = SURVIVAL_COLUMNS[survival]
    data = table[[time_col, event_col] + covariates].dropna()
    for var in covariates:
        if types[var] == 'continuous':
            data[var] = (data[var] - data[var].mean()) / data[var].std()
    categorical = [var for var in covariates if types[var] == 'categorical']
    data = pd.get_dummies(data, columns=categorical, drop_first=True, dtype=float)

    cox = CoxPHFitter().fit(data, time_col, event_col)
    summary = cox.summary[['exp(coef)', 'exp(coef) lower 95%', 'exp(coef) upper 95%', 'p']]
    summary.columns = ['hazard_ratio', 'ci_lower', 'ci_upper', 'p_value']
    summary.index.name = 'variable'
    return summary, len(data), int(data[event_col].sum())


def usable_covariates(table, survival='overall_survival'):
    """Cox covariates this study can support: known for most of the patients who can enter the model
    (those with expression and survival) and not all the same value."""
    eligible = table.dropna(subset=['expression_z', *SURVIVAL_COLUMNS[survival]])
    usable = ['expression_z']
    for var in COX_COVARIATES[1:]:
        known = eligible[var].dropna()
        if len(known) >= COX_MIN_COVERAGE * len(eligible) and known.nunique() >= 2:
            usable.append(var)
    return usable
