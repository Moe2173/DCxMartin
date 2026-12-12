# DC_Martin

Cancer genomics analysis with data from [cBioPortal](https://www.cbioportal.org) (TCGA PanCancer studies):
correlate genes with clinical variables, and export their mutations and copy-number changes to Excel.

## Setup

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt   # installs the dc_martin package in editable mode
```

## Usage

```powershell
# Correlate every gene in data/gene_lists/genes.txt with clinical variables (TCGA LUAD)
python scripts/run_correlation.py
python scripts/run_correlation.py PTDSS1 BRAF --study gbm

# Export mutations and copy-number changes to Excel
python scripts/export_mutations.py
python scripts/export_mutations.py PTDSS1 --study skcm
```

Outputs go to `results/` (not committed to git).

## Tests

```powershell
python -m unittest discover -s tests
```

## Layout

| Path | What it holds |
|---|---|
| `src/dc_martin/` | Reusable code (the package) |
| `  config.py` | Default study and file locations |
| `  cbioportal.py` | Every call to the cBioPortal API |
| `  genes.py` | Reading gene lists |
| `  patient_table.py` | Raw API data → one row per patient |
| `  correlation.py` | Statistical tests (the correlation engine) |
| `  plots.py` | Survival curves, box plots, heatmap |
| `  reports.py` | Gene overview table and text summary |
| `  alterations.py` | Mutation/copy-number rows and the Excel export |
| `scripts/` | Command-line entry points; they only parse arguments and call the package |
| `tests/` | Offline unit tests |
| `data/gene_lists/` | Gene lists to analyze |
| `data/raw/` | Downloaded data files (not committed) |
| `results/` | Generated output (not committed) |
| `explorations/` | One-off scripts used to learn the cBioPortal and GDC APIs |
