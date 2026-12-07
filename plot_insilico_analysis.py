#!/usr/bin/env python

import sys

import numpy
from scipy.cluster.hierarchy import linkage, leaves_list
from skbio.stats.distance import DistanceMatrix
from skbio.tree import bme
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
from matplotlib.colors import ListedColormap

matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.sans-serif'] = 'Arial'
matplotlib.rcParams['font.family'] = 'sans-serif'

chrom = "III"
cer1_start = 8852597
cer1_stop = 8861361
window = 10000

def main():
    analysis_fname, pcr_status_fname, out_prefix = sys.argv[1:4]
    tmp = numpy.load(analysis_fname)
    write_stats(tmp, out_prefix)
    strains = tmp['strains']
    classification = {'plugging': 0, 'likely_plugging': 1, 'ambiguous': 2, 'likely_nonplugging': 3, 'nonplugging':4}
    status = {str(strains[i]): classification[str(tmp['status'][i])] for i in range(strains.shape[0])}
    strains, distances = cluster_vcf(tmp['genotypes'], tmp['positions'], strains)
    pcr_status = {line.split('\t')[1]: int(line.split('\t')[4]!='plugging') * 4 for line in open(pcr_status_fname)}

    n, m = 42, 52
    fig = plt.figure(figsize=(m/4, n/4))
    gs = GridSpec(nrows=n, ncols=m, hspace=0, wspace=0, figure=fig)
    status_cmap = ListedColormap(["#762A83", "#C2A5CF", 'yellow', "#A1D99B", "#006D2C"])

    ax1 = fig.add_subplot(gs[2:42, :40])
    ax1.imshow(distances, cmap='viridis', aspect='auto', interpolation='none')
    ax1.get_xaxis().set_visible(False)
    ax1.get_yaxis().set_visible(False)

    ax2 = fig.add_subplot(gs[0, :40])
    pcr_status_hm = numpy.full((1, strains.shape[0]), numpy.nan, numpy.float32)
    for i, strain in enumerate(strains):
        pcr_status_hm[0, i] = pcr_status.get(strain, numpy.nan)
    ax2.imshow(pcr_status_hm, cmap=status_cmap, aspect='auto', interpolation='none')
    ax2.get_xaxis().set_visible(False)
    ax2.get_yaxis().set_visible(False)
    ax2_1 = fig.add_subplot(gs[0, 41:])
    ax2_1.get_xaxis().set_visible(False)
    ax2_1.get_yaxis().set_visible(False)
    for spine in ax2_1.spines.values():
        spine.set_visible(False)
    ax2_1.text(1.005, 0.5, "PCR", verticalalignment='center', horizontalalignment='left', transform=ax2.transAxes)

    ax3 = fig.add_subplot(gs[1, :40])
    status_hm = numpy.full((1, strains.shape[0]), numpy.nan, numpy.float32)
    for i, strain in enumerate(strains):
        status_hm[0, i] = status.get(strain, numpy.nan)
    ax3.imshow(status_hm, cmap=status_cmap, aspect='auto', interpolation='none')
    ax3.get_xaxis().set_visible(False)
    ax3.get_yaxis().set_visible(False)
    ax3_1 = fig.add_subplot(gs[1, 41:])
    ax3_1.get_xaxis().set_visible(False)
    ax3_1.get_yaxis().set_visible(False)
    for spine in ax3_1.spines.values():
        spine.set_visible(False)
    ax3_1.text(1.005, 0.5, "Computational", verticalalignment='center', horizontalalignment='left', transform=ax3.transAxes)

    ax4 = fig.add_subplot(gs[16:33, 41:42])
    key_hm = numpy.arange(256).reshape(-1, 1)
    ax4.imshow(key_hm[::-1, :], cmap='viridis', aspect='auto', interpolation='none')
    ax4.get_xaxis().set_visible(False)
    ax4.get_yaxis().set_visible(False)
    ax4.text(1.15, 0.5, "SNV differences", verticalalignment='center', horizontalalignment='left', rotation=-90, transform=ax4.transAxes)
    ax4.text(1.15, 0, "0", verticalalignment='center', horizontalalignment='left', transform=ax4.transAxes)
    ax4.text(1.15, 1, f"{int(numpy.amax(distances))}", verticalalignment='center', horizontalalignment='left', transform=ax4.transAxes)

    ax5 = fig.add_subplot(gs[2:15, 41:])
    ax5.get_xaxis().set_visible(False)
    ax5.get_yaxis().set_visible(False)
    for spine in ax5.spines.values():
        spine.set_visible(False)
    ax5.set_xlim(0, 18)
    ax5.set_ylim(0, 12)
    rect = patches.Rectangle((0, 10), 1.5, 0.8, linewidth=0,facecolor=status_cmap(0))
    ax5.add_patch(rect)
    ax5.text(2., 10.4, 'Plugging', verticalalignment='center', horizontalalignment='left')
    rect = patches.Rectangle((0, 8), 1.5, 0.8, linewidth=0,facecolor=status_cmap(4))
    ax5.add_patch(rect)
    ax5.text(2., 8.4, 'Non-plugging', verticalalignment='center', horizontalalignment='left')
    rect = patches.Rectangle((0, 6), 1.5, 0.8, linewidth=0,facecolor=status_cmap(1))
    ax5.add_patch(rect)
    ax5.text(2., 6.7, 'Likely', verticalalignment='center', horizontalalignment='left')
    ax5.text(2., 6.0, 'Plugging', verticalalignment='center', horizontalalignment='left')
    rect = patches.Rectangle((0, 4), 1.5, 0.8, linewidth=0,facecolor=status_cmap(3))
    ax5.add_patch(rect)
    ax5.text(2., 4.7, 'Likely', verticalalignment='center', horizontalalignment='left')
    ax5.text(2., 4.0, 'Non-plugging', verticalalignment='center', horizontalalignment='left')
    rect = patches.Rectangle((0, 2), 1.5, 0.8, linewidth=0,facecolor=status_cmap(2))
    ax5.add_patch(rect)
    ax5.text(2., 2.4, 'Ambiguous', verticalalignment='center', horizontalalignment='left')

    plt.savefig(f"{out_prefix}.svg")

def cluster_vcf(genotypes, positions, strains):
    where = numpy.where(numpy.logical_or(positions < cer1_start, positions > cer1_stop))[0]
    positions = positions[where]
    genotypes = genotypes[:, where]
    distances = numpy.zeros((strains.shape[0], strains.shape[0]), numpy.float32)
    for i in  range(strains.shape[0]):
        for j in range(i + 1, strains.shape[0]):
            where = numpy.where(numpy.logical_and(genotypes[i, :] >= 0, genotypes[j, :] >= 0))[0]
            dist = numpy.sum(genotypes[i, where] != genotypes[j, where])
            distances[i, j] = dist
            distances[j, i] = dist
    genotypes = genotypes.astype(numpy.float32)
    genotypes[numpy.where(genotypes < 0)] = numpy.nan
    Z = linkage(distances[numpy.triu_indices(distances.shape[0], 1)], method='average')
    order = leaves_list(Z)
    strains = strains[order][::-1]
    distances = distances[order, :][:, order][::-1, ::-1]
    return strains, distances

def write_stats(data, out_prefix):
    output = open(f"{out_prefix}.tsv", 'w')
    output.write("Strain\tStatus\tEstimatedCer1Copies\tUpstreamCoverage\tCer1Coverage\tCer1JunctionCoverage\tCer1SpanningCoverage\n")
    copies = numpy.round(data['within'] / data['baseline']).astype(numpy.int32)
    junction = numpy.mean(data['readend'][:, window:window+100], axis=1)
    spanning = numpy.mean(data['coverage'][:, window + 1000:-(window + 1000)], axis=1)
    for i in range(data['strains'].shape[0]):
        output.write(f"{data['strains'][i]}\t{data['status'][i]}\t{copies[i]}\t{data['baseline'][i]:0.3f}\t{data['within'][i]:0.3f}\t{junction[i]}\t{spanning[i]}\n")
    output.close()



main()
