import cooler
import cooltools
import bioframe
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import argparse

parser = argparse.ArgumentParser()

parser.add_argument('--cooler', type=str)
parser.add_argument('--resolution', type=str)
parser.add_argument('--cis_expected', type=str)
parser.add_argument('--assembly_arms', type=str)
parser.add_argument('--save_path', type=str)

args = parser.parse_args()

clr = cooler.Cooler(args.cooler+'::/resolutions/'+args.resolution)

sample = args.cooler.split("/")[-1]
sample = sample.replace("..mcool", "")

mm10_arms = pd.read_csv(args.assembly_arms, sep='\t', names=['chrom', 'start', 'end', 'name'])

cvd = pd.read_csv(args.cis_expected, sep='\t')
cvd.loc[cvd['dist'] < 2, 'balanced.avg.smoothed'] = np.nan

f, ax = plt.subplots(1,1, figsize=(8,6))

for region in mm10_arms['name']:
    if 'chrX' not in region and 'chrY' not in region:
        ax.loglog(
            cvd['dist_bp'].loc[cvd['region1']==region],
            cvd['balanced.avg.smoothed'].loc[cvd['region1']==region], label=region
        )
        ax.set(
            xlabel='separation, bp',
            ylabel='IC contact frequency')
        ax.set_aspect(1.0)
        ax.grid(lw=0.5)
        ax.legend(loc=(1.1,-0.05))

plt.savefig(args.save_path.replace("png", "ind.chromosomes.png"))


cvd_merged = cvd.drop_duplicates(subset=['dist'])[['dist_bp', 'balanced.avg.smoothed.agg']]

f, ax = plt.subplots()
ax.loglog(
    cvd_merged['dist_bp'],
    cvd_merged['balanced.avg.smoothed.agg'],
    '-', label=sample
)

ax.set(
    xlabel="separation (bp)",
    ylabel='IC contact frequency',
    xlim=(2e4,1.5e9)
)
plt.legend()
plt.grid()

plt.savefig(args.save_path)