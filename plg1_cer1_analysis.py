#!/usr/bin/env python

import sys

import pysam
import numpy

chrom = "III"
upstream_start = 8840000
upstream_stop = 8850000
cer1_start = 8852597
cer1_stop = 8861461
window = 10000

def main():
    strain_list, bam_dir, vcf_fname, out_fname = sys.argv[1:5]
    strains = [strain.rstrip() for strain in open(strain_list)]
    name_size = max([len(name) for name in strains])
    strain_array = numpy.array(strains, f"U{name_size}")
    genotypes, positions = get_genotypes(vcf_fname, strain_array)
    baseline = numpy.zeros(len(strains), numpy.float32)
    within = numpy.zeros(len(strains), numpy.float32)
    coverage = numpy.zeros((len(strains), cer1_stop - cer1_start + window * 2), numpy.int32)
    re_coverage = numpy.zeros((len(strains), cer1_stop - cer1_start + window * 2), numpy.int32)
    for i in range(strain_array.shape[0]):
        bam = pysam.AlignmentFile(f"{bam_dir}/{strains[i]}.bam")
        baseline[i] = find_coverage(bam, upstream_start, upstream_stop)
        within[i] = find_coverage(bam, cer1_start + 1000, cer1_stop - 1000)
        cer1_coverage = find_cer1_coverage(bam, cer1_start - window, cer1_stop + window, cer1_start, cer1_stop)
        coverage[i, :] = cer1_coverage[0]
        re_coverage[i, :] = cer1_coverage[1]
    status = get_status(coverage, re_coverage)
    numpy.savez(out_fname, strains=strain_array, coverage=coverage, readend=re_coverage, status=status, baseline=baseline, within=within, genotypes=genotypes, positions=positions)

def find_coverage(bam, start, stop):
    coverage = numpy.zeros(stop - start, numpy.int32)
    reads = {}
    for read in bam.fetch(chrom, start, stop):
        if read.is_mapped and read.mate_is_mapped and read.reference_start < stop + 1000 and read.reference_end > start - 1000:
            reads.setdefault(read.query_name, [])
            reads[read.query_name].append(read)
    for name in reads.keys():
        if len(reads[name]) != 2:
            continue
        read0, read1 = reads[name]
        if read0.is_forward and not read1.is_forward:
            read_start = max(0, read0.reference_start - start)
            read_stop = min(coverage.shape[0], read1.reference_end - start)
        elif read1.is_forward and not read0.is_forward:
            read_start = max(0, read1.reference_start - start)
            read_stop = min(coverage.shape[0], read0.reference_end - start)
        else:
            continue
        coverage[read_start:read_stop] += 1
    return numpy.sum(coverage) / coverage.shape[0]

def find_cer1_coverage(bam, start, stop, cstart, cend):
    coverage = numpy.zeros(stop - start, numpy.int32)
    re_coverage = numpy.zeros(stop - start, numpy.int32)
    reads = {}
    for read in bam.fetch(chrom, start, stop):
        if read.is_mapped and read.mate_is_mapped and read.reference_start < stop + 1000 and read.reference_end > start - 1000 and not read.is_supplementary:
            reads.setdefault(read.query_name, [])
            reads[read.query_name].append(read)
    for name in reads.keys():
        if len(reads[name]) != 2:
            continue
        read0, read1 = reads[name]
        if read0.reference_start >= cstart - 29 and read0.reference_end <= cend + 29 and read1.reference_start >= cstart - 29 and read1.reference_end <= cend + 29:
            continue
        if abs(read0.template_length) > (cer1_stop - cer1_start + 1000):
            continue
        if read0.is_forward and not read1.is_forward and read0.reference_start < read1.reference_start:
            read_start = max(0, read0.reference_start - start)
            read_stop = min(coverage.shape[0], read1.reference_end - start)
            coverage[read_start:read_stop] += 1
        elif read1.is_forward and not read0.is_forward and read1.reference_start < read0.reference_start:
            read_start = max(0, read1.reference_start - start)
            read_stop = min(coverage.shape[0], read0.reference_end - start)
            coverage[read_start:read_stop] += 1
        read_start = max(0, read0.reference_start - start)
        read_stop = min(coverage.shape[0], read0.reference_end - start)
        re_coverage[read_start:read_stop] += 1
        read_start = max(0, read1.reference_start - start)
        read_stop = min(coverage.shape[0], read1.reference_end - start)
        re_coverage[read_start:read_stop] += 1
    return coverage, re_coverage

def get_genotypes(fname, strains):
    remap = {
        '0/0': 0,
        '1/1': 1,
    }
    data = []
    positions = []
    for line in open(fname):
        if line.startswith('#'):
            if line.startswith('#CHR'):
                vcf_strains = line.rstrip().split('\t')[9:]
            continue
        line = line.rstrip().split('\t')
        if len(line[3]) > 1 or len(line[4]) > 1:
            continue
        data.append([remap.get(x, -1) for x in line[9:]])
        positions.append(line[1])
    data = numpy.array(data, numpy.int32)
    data = data.T
    strain_index = {strain: i for i, strain in enumerate(vcf_strains)}
    order = numpy.zeros(strains.shape[0], numpy.int32)
    for i, strain in enumerate(strains):
        order[i] = strain_index.get(strain, -1)
    data = data[order, :]
    positions = numpy.array(positions, numpy.int32)
    return data, positions

def get_status(coverage, re_coverage):
    coverage = numpy.mean(coverage[:, window + 1000:-window - 1000], axis=1)
    readend = numpy.mean(re_coverage[:, window:window + 100], axis=1)
    status = numpy.full(coverage.shape[0], 'ambiguous', 'U18')
    status[numpy.logical_and(readend >= 1, coverage == 0)] = 'nonplugging'
    status[numpy.logical_and(readend == 0, coverage >= 1)] = 'plugging'
    status[numpy.logical_and(numpy.logical_or(readend > 0, coverage > 0),
           numpy.logical_and(status == 'ambiguous', readend > coverage))] = 'likely_nonplugging'
    status[numpy.logical_and(numpy.logical_or(readend > 0, coverage > 0),
           numpy.logical_and(status == 'ambiguous', readend < coverage))] = 'likely_plugging'
    return status

main()
