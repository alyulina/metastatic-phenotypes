# makes the unclustered barcode counts used in two fig3 SI panels (fraction present vs size, min Hamming distance)
# input: the extracted barcodes from step 1 of ../../read-processing (sample_clIDs_rBC_extracted.txt, one line per read), which need the full raw reads
# output: reads per unique barcode, in the same format as ../../data/bc-counts-cleaned/
# contaminating barcodes are removed by exact match to the barcodes flagged in that sample (../../data/flagged_barcodes.tsv);
# sequencing-error variants of flagged barcodes are not removed, but they carry < 0.3% of the flagged reads

import os
import pandas as pd
from optparse import OptionParser

parser = OptionParser()

parser.add_option("-p",
                  "--path",
                  type="string",
                  help="path to extracted barcodes from step 1 of ../../read-processing (with a backslash at the end)",
                  dest="path")

(options, args) = parser.parse_args()
path_to_extracted = options.path
path_to_data = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../data/')
path_out = path_to_data + 'bc-counts-unclustered/'
os.makedirs(path_out, exist_ok=True)

# 3w F1 iv lung samples from exp. one and the three pre-injection samples
samples = [f'SK1_{i}' for i in list(range(25, 45)) + [61, 62, 63] + list(range(88, 94))]

flagged_bc = pd.read_csv(path_to_data + 'flagged_barcodes.tsv', sep='\t')
excluded_clIDs = ['AAGG'] # 7160c2 is left out of exp. one entirely, as in the cleaned counts

for sample in samples:
    flagged_here = set(flagged_bc.loc[flagged_bc['sample'] == sample, 'clID'] + '_' + flagged_bc.loc[flagged_bc['sample'] == sample, 'barcode'])

    clID_barcode__reads = {}
    with open(path_to_extracted + f'{sample}_clIDs_rBC_extracted.txt', 'r') as f:
        for line in f:
            _, clID, barcode = line.strip().split('\t')
            clID_barcode__reads.setdefault(f'{clID}_{barcode}', 0)
            clID_barcode__reads[f'{clID}_{barcode}'] += 1

    n_reads, n_removed = sum(clID_barcode__reads.values()), 0
    with open(path_out + f'{sample}_clIDs_rBC_unclustered_counts_cleaned.txt', 'w') as out:
        for clID_barcode, reads in sorted(clID_barcode__reads.items(), key=lambda x: -x[1]):
            if clID_barcode in flagged_here or clID_barcode.split('_')[0] in excluded_clIDs:
                n_removed += reads
                continue
            out.write(f'{clID_barcode}\t{reads}\n')

    print(f'{sample}: {n_reads:,} reads, {len(clID_barcode__reads):,} unique barcodes, {100 * n_removed / n_reads:.1f}% of reads removed')
