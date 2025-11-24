import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import cooler
import cooltools
from cooltools import insulation
import bioframe
import argparse

parser = argparse.ArgumentParser()

parser.add_argument('--cooler', type=str)
parser.add_argument('--resolution', type=int)
parser.add_argument('--chromSizes', type=str)
parser.add_argument('--save_path', type=str)

args = parser.parse_args()

resolution = args.resolution
clr = cooler.Cooler(args.cooler+"::/resolutions/"+str(args.resolution))
windows = [3*resolution]
insulation_table = insulation(clr, windows, verbose=True)

insulation_table = insulation_table.dropna()
insulation_table.to_csv(args.save_path+'insulation.table.csv', index=False)

chromSizes = pd.read_table(args.chromSizes, names=['chrom', 'length'])
chromSizes = pd.Series(chromSizes['length'].values, index=chromSizes['chrom'])

windows_number=3*resolution
insulation_df = insulation_table[['chrom', 'start', 'end', f'log2_insulation_score_{windows_number}']]
bioframe.to_bigwig(insulation_df, chromsizes=chromSizes, outpath=args.save_path+"log2.ins.bigWig")

##########################
def extract_TADs(insulation_table, is_boundary_col, max_TAD_length = 3_000_000):
    tads = bioframe.merge(insulation_table[insulation_table[is_boundary_col] == False])
    return tads[ (tads["end"] - tads["start"]) <= max_TAD_length].reset_index(drop=True)[['chrom','start','end']]

TADs_table = extract_TADs(insulation_table, f'is_boundary_{windows[0]}')
TADs_table.to_csv(args.save_path+".tads.bed", index=False, header=False, sep='\t')