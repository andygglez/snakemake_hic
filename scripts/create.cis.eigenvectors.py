import cooler
import cooltools
import bioframe
import argparse
import pickle
import pandas as pd

parser = argparse.ArgumentParser()

parser.add_argument('--cooler', type=str)
parser.add_argument('--resolution', type=str)
parser.add_argument('--assembly_arms', type=str)
parser.add_argument('--reference_genome', type=str)
parser.add_argument('--out_expected_path', type=str)

args = parser.parse_args()

clr = cooler.Cooler(args.cooler+"::/resolutions/"+args.resolution)
assembly_arms = pd.read_csv(args.assembly_arms, sep='\t', names=['chrom', 'start', 'end', 'name'])

################################################### No borres este bloque
bins = clr.bins()[:]
reference_genome = bioframe.load_fasta(args.reference_genome)
gc_cov = bioframe.frac_gc(bins[['chrom', 'start', 'end']], reference_genome)
gc_cov = gc_cov.dropna()
#########################################################################

cis_eigs = cooltools.eigs_cis(
                            clr,
                            gc_cov,
                            view_df=assembly_arms,
                            n_eigs=3,
                            )

eigenvector = cis_eigs[1][['chrom','start','end','E1']]
eigenvector = eigenvector.dropna()

eigenvector.to_csv(args.out_expected_path, index=False, header=False, sep='\t')