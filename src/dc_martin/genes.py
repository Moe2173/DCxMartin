"""Reading gene lists."""
from .config import GENE_LIST_FILE


def read_gene_list(path=GENE_LIST_FILE):
    """One symbol per line; blank lines and '#' comments are ignored; duplicates dropped."""
    genes = []
    for line in path.read_text(encoding='utf-8').splitlines():
        symbol = line.split('#')[0].strip()
        if symbol and symbol not in genes:
            genes.append(symbol)
    return genes
