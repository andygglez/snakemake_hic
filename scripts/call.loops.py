
import cooler
import cooltools
import bioframe
import pandas as pd
import argparse
import pickle

parser = argparse.ArgumentParser()

parser.add_argument('--cooler', type=str)
parser.add_argument('--resolution', type=str)
parser.add_argument('--assembly_arms', type=str)
parser.add_argument('--processors', type=int)
parser.add_argument('--out_expected_path', type=str)

args = parser.parse_args()

clr = cooler.Cooler(args.cooler+"::/resolutions/"+args.resolution)
assembly_arms = pd.read_csv(args.assembly_arms, sep='\t', names=['chrom', 'start', 'end', 'name'])

expected = cooltools.expected_cis(
    clr,
    view_df=assembly_arms,
    nproc=args.processors
)

dots = cooltools.dots(
    clr,
    expected=expected,
    view_df=assembly_arms,
    max_loci_separation=10_000_000,
    cluster_filtering=True,  # ignored when clustering is off
    nproc=args.processors,
)

dots.loc[dots['la_exp.donut.qval']<0.05, ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2']].to_csv(args.out_expected_path, index=False, header=False, sep='\t')