"""Project-wide settings and file locations. Change defaults here, not inside the other modules."""
from pathlib import Path

## src/dc_martin/config.py -> parents[2] is the project folder
PROJECT_ROOT = Path(__file__).resolve().parents[2]

GENE_LIST_FILE = PROJECT_ROOT / 'data' / 'gene_lists' / 'genes.txt'
RESULTS_DIR = PROJECT_ROOT / 'results'
DATA_RAW_DIR = PROJECT_ROOT / 'data' / 'raw'  # downloaded data, cached (not in git)

## Copy number segments: cBioPortal's TCGA PanCancer coordinates are on hg19
GENOME_BUILD = 'hg19'
LOSS_THRESHOLD = -0.3     # a segment with seg_mean below this counts as lost (log2 ratio)
ARM_LOSS_FRACTION = 0.5   # an arm counts as lost when more than this fraction of its measured length is lost

DEFAULT_STUDY = 'luad_tcga_pan_can_atlas_2018'
