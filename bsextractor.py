#!/usr/bin/env python

import pysam # ver 0.22.0
import math
import os
import numpy as np
from typing import NamedTuple
# import array
from bsio import open_gzip, validate_output_paths, staged_text_outputs
import io
import sys
import re
from argparse import ArgumentParser, ArgumentTypeError

##

# 3-nucleotide context, CG/CHG/CHH etc.

CG_CONTEXT_FORWARD_HASH = {'CGA':'CG', 'CGT':'CG', 'CGC':'CG', 'CGG':'CG', # 4 CG
                           'CAG':'CHG', 'CTG':'CHG', 'CCG':'CHG',          # 3 CHG
                           'CAA':'CHH', 'CAT':'CHH', 'CAC':'CHH',          # 9 CHH
                           'CTA':'CHH', 'CTT':'CHH', 'CTC':'CHH',
                           'CCA':'CHH', 'CCT':'CHH', 'CCC':'CHH'
                           }

CG_CONTEXT_REVERSE_HASH = {'ACG':'CG', 'TCG':'CG', 'CCG':'CG', 'GCG':'CG', # 4 CG
                           'CAG':'CHG', 'CTG':'CHG', 'CGG':'CHG',          # 3 CHG
                           'AAG':'CHH', 'ATG':'CHH', 'AGG':'CHH',          # 9 CHH
                           'TAG':'CHH', 'TTG':'CHH', 'TGG':'CHH',
                           'GAG':'CHH', 'GTG':'CHH', 'GGG':'CHH'
                           }

# 2-nucleotide context of reverse strand

DI_CONTEXT_REVERSE_HASH = {'AG':'CT', 'TG':'CA', 'CG':'CG', 'GG':'CC'}


def as_bool(x: str):
    x = x.upper()
    if x in ["TRUE", "T", "YES", "Y"] : return True
    if x in ["FALSE", "F", "NO", "N"] : return False
    raise ArgumentTypeError('Expected true/false or yes/no')


# interval must be involved in single chr
class GenomicInterval(NamedTuple):
    chr: str
    chr_length: int
    start: int
    end: int

# `ref` includes ref bases from `start`-2 to `end`-2
class FaGenomicInterval(NamedTuple):
    chr: str
    start: int
    end: int
    bases: str


class GenomicIntervalGenerator:

    def __init__(self,
                 fa: pysam.FastaFile,
                 chrs,
                 start: int,
                 end: int,
                 step: int,
                 ) -> None:

        self.chrs = fa.references
        self.lens = fa.lengths
        if chrs == "all":
            self.chrs_selected = list(self.chrs)
        else:
            self.chrs_selected = chrs.split(",")

        self.start = start
        self.end = end
        self.step = step

        if step <= 0 or start < 0 or start >= end:
            raise ValueError('Require batch-size > 0 and 0 <= start < end')
        unknown = set(self.chrs_selected) - set(self.chrs)
        if unknown:
            raise ValueError('Unknown reference contigs: ' + ', '.join(sorted(unknown)))
        if not self.chrs:
            raise ValueError('Reference has no contigs')


    def __repr__(self):
        return f'GenomicIntervalGenerator({len(self.chrs)} contig(s) with step {self.step})'

    def __iter__(self) -> GenomicInterval:
        for (chr, len) in zip(self.chrs, self.lens):
            if chr not in self.chrs_selected:
                continue

            end2 = min(self.end, len)
            start = self.start
            end = start + self.step
            while start < end2:
                # if start < end2:
                end = min(end, end2)
                yield GenomicInterval(chr=chr, chr_length=len, start=start, end=end)
                start = end
                end += self.step
                # else:
                #     break

class MyFastaFile(pysam.FastaFile):

    def rich_fetch(self, intrv: GenomicInterval, padding:int) -> str:

        bases = self.fetch(reference=intrv.chr,
                           start=max(0, intrv.start-padding),
                           end=min(intrv.chr_length, intrv.end+padding)
                           ).upper()

        # replace non-ATCG letters to N
        bases = re.sub('[^ATCG]', 'N', bases)

        # padding N
        if intrv.start < padding:
            bases = "N"*(padding-intrv.start) + bases
        if intrv.end+padding > intrv.chr_length:
            bases = bases + "N"*(intrv.end+padding-intrv.chr_length)

        return bases


class Coverage(NamedTuple):
    watson: np.array
    crick: np.array


class Parameters(NamedTuple):
    fafile: str
    bamfile: str
    out_atcg: str
    out_cg: str
    out_bed: str
    chr: str
    start: int
    end: int
    step: int
    quality_threshold: int
    context_size: int
    coordinate_base: int  # 0/1-based
    swap_strand: bool # swap the counts of forward and reverse strands
    read_quality: int
    gzip_backend: str = "auto"

# def reverse_read(read) -> bool:
#     return read.is_reverse

# def forward_read(read) -> bool:
#     return not read.is_reverse

def check_read(forward_read: bool, read_quality: int):
    def valid_read(read: pysam.AlignedSegment):
        return (forward_read ^ read.is_reverse) and (not read.is_unmapped) and (not read.is_duplicate) and (not read.is_secondary) and (not read.is_supplementary) and (not read.is_qcfail) and (read.mapping_quality>=read_quality)
    return valid_read


class MyAlignmentFile(pysam.AlignmentFile):

    # def __init__(self, )

    def Watson_Crick_coverage(self, intrv: GenomicInterval,
                              params: Parameters
                              ) -> Coverage:
        cov_watson = self.count_coverage(contig=intrv.chr,
                                         start=intrv.start,
                                         stop=intrv.end,
                                         quality_threshold=params.quality_threshold,
                                         read_callback=check_read(forward_read=True, read_quality=params.read_quality)
                                         )
        cov_crick = self.count_coverage(contig=intrv.chr,
                                         start=intrv.start,
                                         stop=intrv.end,
                                         quality_threshold=params.quality_threshold,
                                         read_callback=check_read(forward_read=False, read_quality=params.read_quality)
                                         )

        # in some bams, the read strandness seem be reversly flaged in `FLAG`
        # parsed in read.is_reverse
        # for example gemBS

        if params.swap_strand:
            return Coverage(crick=np.array(cov_watson), watson=np.array(cov_crick))
        else:
            return Coverage(watson=np.array(cov_watson), crick=np.array(cov_crick))

def myOpenFile(file: str, gzip_backend="auto"):
    if file == '':
        return None
    if file == '-':
        outfile = sys.stdout
    elif file.endswith('.gz'):
        outfile = open_gzip(file, 'wt', backend=gzip_backend)
    else:
        outfile = io.open(file, 'wt')
    return outfile

def methylExtractor(params: Parameters) -> None:

    paths = [params.out_atcg, params.out_cg, params.out_bed]
    if not any(paths) or paths.count('-') > 1:
        raise ValueError('Specify at least one output, with at most one stdout output')
    if params.coordinate_base not in (0, 1) or params.context_size != 3:
        raise ValueError('coordinate-base must be 0 or 1 and context_size must be 3')
    if not isinstance(params.swap_strand, bool):
        raise ValueError('swap_strand must be a boolean')
    if params.quality_threshold < 0 or params.read_quality < 0:
        raise ValueError('Quality thresholds must be non-negative')
    validate_output_paths([params.fafile, params.fafile + '.fai', params.bamfile, params.bamfile + '.bai', params.bamfile + '.csi', os.path.splitext(params.bamfile)[0] + '.bai'], paths)
    with MyFastaFile(params.fafile) as fa, MyAlignmentFile(params.bamfile, 'rb') as bam:
        intervals = GenomicIntervalGenerator(fa, params.chr, params.start, params.end, params.step)
        if not bam.has_index():
            raise ValueError('BAM must have an index')
        bam_lengths = dict(zip(bam.references, bam.lengths))
        for chrom, length in zip(fa.references, fa.lengths):
            if chrom in intervals.chrs_selected and chrom in bam_lengths and length != bam_lengths[chrom]:
                raise ValueError('BAM/reference contig length mismatch: ' + chrom)
        with staged_text_outputs(paths, params.gzip_backend) as outputs:
            outfile_atcg, outfile_cg, outfile_bed = outputs
            if outfile_bed is not None:
                outfile_bed.write('track type=bedGraph\n')
            for intrv in intervals:
                if intrv.chr not in bam_lengths:
                    continue

                # context size
                consize = params.context_size
                # ref sequences
                bases = fa.rich_fetch(intrv, padding=consize-1).upper()


                covs = bam.Watson_Crick_coverage(intrv, params)
                cov_sum_W = np.sum(covs.watson, axis=0)
                cov_sum_C = np.sum(covs.crick, axis=0)

                # chr = intrv.chr
                # pos
                for i in range(intrv.end-intrv.start):
                    if cov_sum_W[i]+cov_sum_C[i] == 0:
                        continue

                    j = i+2
                    base = bases[j]
                    if base == 'C':

                        # CG/CHG/CHH
                        bases_con = bases[j:(j+consize)]
                        CG_context = 'CG' if bases_con[:2] == 'CG' else CG_CONTEXT_FORWARD_HASH.get(bases_con, '--')

                        # dinucleatide context CA/CT/...
                        dicontext = bases[j:(j+2)]
                        dicontext = '--' if 'N' in dicontext else dicontext
                        nCT = covs.watson[1,i]+covs.watson[3,i]
                        meth_ratio = covs.watson[1,i]/nCT if nCT>0 else math.nan

                        # write output files
                        if (outfile_cg is not None) and nCT>0:
                            outfile_cg.write(f'{intrv.chr}\t{base}\t{intrv.start+i+params.coordinate_base}\t{CG_context}\t{dicontext}\t{meth_ratio:.2f}\t{covs.watson[1,i]}\t{nCT}\n')
                        if (outfile_bed is not None) and nCT>0 and CG_context=='CG':
                            outfile_bed.write(f'{intrv.chr}\t{intrv.start+i}\t{intrv.start+i+1}\t{100*int(covs.watson[1,i])//int(nCT)}\n')

                    elif base == 'G':
                        bases_con = bases[(j-consize+1):(j+1)]
                        CG_context = 'CG' if bases_con[-2:] == 'CG' else CG_CONTEXT_REVERSE_HASH.get(bases_con, '--')

                        bases2 = bases[(j-1):(j+1)]
                        dicontext = '--' if 'N' in bases2 else DI_CONTEXT_REVERSE_HASH[bases2]

                        nGA = covs.crick[2,i]+covs.crick[0,i]
                        meth_ratio = covs.crick[2,i]/nGA if nGA>0 else math.nan

                        # write output files
                        if (outfile_cg is not None) and nGA>0:
                            outfile_cg.write(f'{intrv.chr}\t{base}\t{intrv.start+i+params.coordinate_base}\t{CG_context}\t{dicontext}\t{meth_ratio:.2f}\t{covs.crick[2,i]}\t{nGA}\n')
                        if (outfile_bed is not None) and nGA>0 and CG_context=='CG':
                            outfile_bed.write(f'{intrv.chr}\t{intrv.start+i}\t{intrv.start+i+1}\t{100*int(covs.crick[2,i])//int(nGA)}\n')
                    else:
                        CG_context = dicontext = "--"
                        meth_ratio = math.nan

                    # write files
                    # compatiable with ATCGmap file foramt

                    if outfile_atcg is not None:
                        outfile_atcg.write(f'{intrv.chr}\t{base}\t{intrv.start+i+params.coordinate_base}\t{CG_context}\t{dicontext}\t{covs.watson[0,i]}\t{covs.watson[3,i]}\t{covs.watson[1,i]}\t{covs.watson[2,i]}\t0\t{covs.crick[0,i]}\t{covs.crick[3,i]}\t{covs.crick[1,i]}\t{covs.crick[2,i]}\t0\t{meth_ratio:.2f}\n')



if __name__ == '__main__':


    # parse command line

    usage = 'Usage: methylExtrator -b sample.bam -g genome.fa [options]'
    desc = 'Extract ATCG (ATCGmap) and CG (CGmap/bedgraph) profiles from bam file'

    parser = ArgumentParser(description=desc)
    parser.add_argument('-b', '--bam-file', dest='in_bam', help='an input .bam file', type=str, required=True)
    parser.add_argument('-g', '--reference-genome', dest='in_fa', help='genome reference .fa file with index (.fai) in the same path', type=str, required=True)
    parser.add_argument('--output-atcgmap', dest='out_atcg', help='output of ATCGmap file', type=str, required=False, default='')
    parser.add_argument('--output-cgmap', dest='out_cg', help='output of CGmap file', type=str, required=False, default='')
    parser.add_argument('--output-bed', dest='out_bed', help='output of bedgraph file', type=str, required=False, default='')
    parser.add_argument('--chr', dest='chr', help='chromosomes/contigs', type=str, default='all')
    parser.add_argument('--start', dest='start', help='start coordinate of chromosomes/contigs', type=int, default=0)
    parser.add_argument('--end', dest='end', help='end coordinate of chromosomes/contigs', type=int, default=math.inf)
    parser.add_argument('--batch-size', dest='step', help='batch size of genomic intervals', type=int, default=2_000_000)

    parser.add_argument('--swap-strand', dest='swap_strand', help='swap read counts on two strands, true/false, or yes/no', type=as_bool, required=False, default='no')
    parser.add_argument('--base-quality', dest='base_quality', help='base sequencing quality threshold', type=int, default=0)
    parser.add_argument('--read-quality', dest='read_quality', help='read mapping quality threshold', type=int, default=0)
    parser.add_argument('--coordinate-base', dest='coordinate_base', help='0/1-based coordinate of output', type=int, choices=(0, 1), default=1)

    parser.add_argument('--gzip-backend', choices=('auto', 'isal', 'stdlib'), default='auto', help='gzip output compression backend')

    options = parser.parse_args()

    # check params
    assert sum(x == '-' for x in [options.out_atcg, options.out_cg, options.out_bed]) <= 1, 'can only set one output to stdout at most'

    params = Parameters(fafile=options.in_fa,
                        bamfile=options.in_bam,
                        out_atcg=options.out_atcg, # three types of outputs
                        out_cg=options.out_cg,
                        out_bed=options.out_bed,
                        chr=options.chr,  # 'all' for all chrs
                        start=options.start,
                        end=options.end,
                        # end=50_000_000,
                        step=options.step,
                        quality_threshold=options.base_quality, # base seq quality
                        read_quality=options.read_quality, # read mapping quality threshold
                        context_size=3, # size of CHG/...
                        coordinate_base=options.coordinate_base, # 0/1-based
                        gzip_backend=options.gzip_backend,
                        swap_strand=options.swap_strand  # swap counts of two strands
                        )
    methylExtractor(params)



