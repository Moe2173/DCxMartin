from dc_martin.genome import load_gene_locations
from dc_martin.segments import load_segments, gene_copy_state, co_loss_table

segments = load_segments('meso_tcga_pan_can_atlas_2018')
genes = load_gene_locations(['NF2', 'PISD'])
states = gene_copy_state(segments, genes)
print(co_loss_table(states, 'NF2', 'PISD'))

## look at one of the exceptions yourself
print(segments[(segments['sample'] == 'TCGA-XT-AASU-01') & (segments['chrom'] == '22')])