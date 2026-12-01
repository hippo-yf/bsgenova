#!/usr/bin/env python

import time
import sys
import os
import io
from bsio import open_gzip, validate_output_paths, publish_outputs
import re
from collections import namedtuple
from itertools import islice
from concurrent.futures import ProcessPoolExecutor
import sqlite3
import tempfile
from contextlib import ExitStack
from argparse import ArgumentParser, Namespace, SUPPRESS, ArgumentTypeError

import logging
logging.basicConfig(format='%(asctime)s - %(message)s')

# Each worker performs small (8 x 10) matrix products. Avoid nested BLAS
# thread pools by default; explicit user thread settings take precedence.
for _thread_variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_thread_variable, '1')

import pysam
import numpy as np

# from scipy.stats import multinomial
# dmultinom = multinomial.pmf
# from numba import jit

__version__ = '1.2.0'

def phredScore(x):
    # max score of 999
    # MAX_PHRED_SCORE = 2**10
    MAX_PHRED_SCORE = 999
    EPS = 10**(-MAX_PHRED_SCORE/10)
    phred = np.fmin(MAX_PHRED_SCORE, np.int32(np.around(-10*np.log10(np.fmax(EPS, x)))))
    return phred

class SNVparams:
    def __init__(self, args: Namespace):
        for name in ('mutation_rate', 'error_rate', 'methy_cg', 'methy_ncg', 'pvalue'):
            value = getattr(args, name)
            if not np.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(name + ' must be finite and between 0 and 1')
        if args.mutation_rate + args.error_rate >= 1:
            raise ValueError('mutation_rate + error_rate must be less than 1')
        if args.pvalue <= 0:
            raise ValueError('pvalue must be greater than zero')
        for name in ('min_depth', 'shrink_depth', 'batch_size', 'num_process', 'pool_upper_num'):
            if getattr(args, name) < 1:
                raise ValueError(name + ' must be positive')
        self.gzip_backend = getattr(args, "gzip_backend", "auto")
        self.infile = args.infile
        self.outprefix = args.outprefix
        self.sampleID = args.sampleID
        self.mutation_rate = args.mutation_rate/3
        self.error_rate = args.error_rate/3
        # total mismatch rate
        self.mis_rate = self.error_rate + self.mutation_rate
        self.methy_cg = args.methy_cg
        self.methy_ncg = args.methy_ncg
        self.min_depth = args.min_depth
        
        self.pvalue = args.pvalue
        self.shrink_depth = args.shrink_depth

        self.batch_size = args.batch_size
        self.num_process = args.num_process

        self.pool_lower_num = args.pool_lower_num
        self.pool_upper_num = args.pool_upper_num


    # def reset_param(self):
    #     self.mutation_rate = self.mutation_rate/3
    #     self.error_rate = self.error_rate/3
    #     self.mis_rate = self.error_rate + self.mutation_rate

    # transition prob of haploidy, likelihood

    def transA(self, pr):
        return (1-3*self.mutation_rate-3*self.error_rate, 2*self.mutation_rate-self.mutation_rate*pr+self.error_rate, self.mutation_rate*pr+self.error_rate, self.mutation_rate+self.error_rate)
    def transT(self, pr):
        return (self.mutation_rate+self.error_rate, 1-2*self.mutation_rate-self.mutation_rate*pr-3*self.error_rate, self.mutation_rate*pr+self.error_rate, self.mutation_rate+self.error_rate)
    def transC(self, pr):
        return (self.mutation_rate+self.error_rate, self.mutation_rate+self.error_rate+(1-3*self.mutation_rate-3*self.error_rate)*(1-pr), (1-3*self.mutation_rate-3*self.error_rate)*pr, self.mutation_rate+self.error_rate)
    def transG(self, pr):
        return (self.mutation_rate+self.error_rate, 2*self.mutation_rate-self.mutation_rate*pr+self.error_rate, self.mutation_rate*pr+self.error_rate, 1-3*self.mutation_rate-3*self.error_rate)

    def set_trans_prob(self):
            

        zeros4 = np.array([0]*4)

        pr_cg = self.methy_cg
        pr_ncg = self.methy_ncg

        # Watson strand

        self.P_AWs = {'CG': np.append(self.transA(pr_cg), zeros4), 
                'CH': np.append(self.transA(pr_ncg), zeros4)}
        self.P_TWs = {'CG': np.append(self.transT(pr_cg), zeros4), 
                'CH': np.append(self.transT(pr_ncg), zeros4)}
        self.P_CWs = {'CG': np.append(self.transC(pr_cg), zeros4), 
                'CH': np.append(self.transC(pr_ncg), zeros4)}
        self.P_GWs = {'CG': np.append(self.transG(pr_cg), zeros4), 
                'CH': np.append(self.transG(pr_ncg), zeros4)}

        # Crick strand

        self.P_ACs = {'CG': np.append(zeros4, self.transA(pr_cg)), 
                'CH': np.append(zeros4, self.transA(pr_ncg))}
        self.P_TCs = {'CG': np.append(zeros4, self.transT(pr_cg)), 
                'CH': np.append(zeros4, self.transT(pr_ncg))}
        self.P_CCs = {'CG': np.append(zeros4, self.transC(pr_cg)), 
                'CH': np.append(zeros4, self.transC(pr_ncg))}
        self.P_GCs = {'CG': np.append(zeros4, self.transG(pr_cg)), 
                'CH': np.append(zeros4, self.transG(pr_ncg))}

    # log p_i in multinomial distribution
    # likelihood, i.e. conditional probability

    def log_likelihood(self, pattern):
        P_AW = self.P_AWs[pattern]
        P_TW = self.P_TWs[pattern]
        P_CW = self.P_CWs[pattern]
        P_GW = self.P_GWs[pattern]
        P_AC = self.P_ACs[pattern]
        P_TC = self.P_TCs[pattern]
        P_CC = self.P_CCs[pattern]
        P_GC = self.P_GCs[pattern]
        
        probabilities = np.vstack([
            (P_AW+P_TC)/2, (P_TW+P_AC)/2, (P_CW+P_GC)/2, (P_GW+P_CC)/2, # A T C G
            (P_AW+P_CW+P_TC+P_GC)/4, # AC
            (P_AW+P_GW+P_TC+P_CC)/4, # AG
            (P_AW+P_TW+P_AC+P_TC)/4, # AT
            (P_CW+P_GW+P_CC+P_GC)/4, # CG
            (P_CW+P_TW+P_AC+P_GC)/4, # CT
            (P_GW+P_TW+P_AC+P_CC)/4  # GT
            # ], dtype=float).T) # dtype is introduced in Ver 1.24
            ]).T
        with np.errstate(divide="ignore"):
            return np.log(probabilities)

    def set_likelihood(self):
        self.loglik= {'CG': self.log_likelihood('CG'), 'CH': self.log_likelihood('CH')}

    def set_prior(self):

        # # STATUS
        # HOMO = ('A', 'T', 'C', 'G')
        # HETER = ('AC', 'AG', 'AT', 'CG', 'CT', 'GT')
        # STATUS = HOMO + HETER

        # prior
        p = self.mis_rate
        ps = np.array(((1-3*p)**2, p**2, 2*p*(1-3*p)))

        # 0-based
        priA = ps[np.array([1,2,2,2,3,3,3,2,2,2]) -1]
        priT = ps[np.array([2,1,2,2,2,2,3,2,3,3]) -1]
        priC = ps[np.array([2,2,1,2,3,2,2,3,3,2]) -1]
        priG = ps[np.array([2,2,2,1,2,3,2,3,2,3]) -1]

        self.priors = {'A': priA, 'T': priT, 'C': priC, 'G': priG}

    def set_allele_weights(self):
            
        ## allele frequencies of each genotype

        self.allele_weights = np.array(
            (1, 0, 0, 0, 0.5, 0.5, 0.5, 0  , 0  , 0  ,
            0, 1, 0, 0, 0,   0  , 0.5, 0  , 0.5, 0.5,
            0, 0, 1, 0, 0.5, 0  , 0  , 0.5, 0.5, 0  ,
            0, 0, 0, 1, 0  , 0.5, 0  , 0.5, 0  , 0.5
            ), 
            dtype='float32').reshape(4, 10)

    def set_out_files(self):
        # set default sample name

        # if self.outprefix is None or self.outprefix == "":
        if self.outprefix == '-':
            if self.infile == '-':
                # print('os.error')
                sys.exit("Must specify \"-o/--output-prefix\" when reading from stdin!")
            else:
                # dir = os.path.dirname(self.infile)
                filename = os.path.basename(self.infile)
                fn = re.split(r'\.', filename)[0]
                if self.sampleID == '-':
                    self.sampleID = fn # sample name
                self.outprefix = os.path.join('./', fn) # the current dir by default
        elif self.sampleID == '-':
            self.sampleID = os.path.basename(self.outprefix) # sample name        

        self.out_snv = self.outprefix + ".snv.gz"
        self.out_vcf = self.outprefix + ".vcf.gz"
        
        command = ' '.join(sys.argv).replace('\r', r'\r').replace('\n', r'\n').replace('\t', r'\t')
        ## vcf header
        self.VCF_HEADER = [
            '##fileformat=VCFv4.4\n',
            f'##fileDate=%s\n' % time.strftime("%Y%m%d", time.localtime()),
            f'##source=bsgenova (version {__version__}): {command}\n',
            '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples with Data">\n',
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Read Depth">\n',
            '##INFO=<ID=DPW,Number=1,Type=Integer,Description="Read Depth of Watson Strand">\n',
            '##INFO=<ID=DPC,Number=1,Type=Integer,Description="Read Depth of Crick Strand">\n',
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n',
            '##FILTER=<ID=q30,Description="Quality<30">\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality. the Phred score -10*log10 (1 -  max posterior probability). If you do not want ambiguous results, filter sites with low GQ values.">\n',
            '##FORMAT=<ID=GQH,Number=1,Type=Integer,Description="Genotype Quality of the homozygous/heterozygous class of the called GT. In some cases of single-stranded converge, we are sure there is a SNV, but we can not determine the genotype. So, we express the GQH as the Phred score -10*log10 (1 - posterior probability of homozygote/heterozygote), to indicate the quality of homozygote/heterozygote. This is somewhat different with SNV calling from WGS data.">\n',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Read Depth">\n',
            '##FORMAT=<ID=DPW,Number=1,Type=Integer,Description="Read Depth of Watson Strand">\n',
            '##FORMAT=<ID=DPC,Number=1,Type=Integer,Description="Read Depth of Crick Strand">\n',
            f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{self.sampleID}\n'
            ]

    def set_model_params(self):
        self.set_out_files()
        self.set_trans_prob()
        self.set_likelihood()
        self.set_prior()
        self.set_allele_weights()
        


def shrink_depth(depth, threshold = 60):

    k = threshold - np.sqrt(threshold)

    depth[depth > threshold] = np.round(np.sqrt(depth[depth > threshold]) + k)
    return depth

SNVResultsBatch = namedtuple('SNVResultsBatch', ['snv', 'vcf'])
PreparedBatch = namedtuple('PreparedBatch', ['chrs', 'refs', 'poss', 'patterns', 'reads'])


class LineFile:
    def __init__(self, filename: str, batchSize: int, gzip_backend="auto"):
        if batchSize <= 0:
            raise ValueError('batch size must be positive')
        if filename == "-":
            self.input = sys.stdin
        elif filename.endswith(".gz") :
            self.input = open_gzip(filename, 'rt', backend=gzip_backend)
        else :
            self.input = io.open(filename, 'r')
        self.batchSize = batchSize
        self.exhausted = False
    # def __iter__(self):
    #     return self
    def __next__(self):
        if self.exhausted:
            return None
        
        lines = []
        while len(lines) < self.batchSize:
            chunk = list(islice(self.input, self.batchSize - len(lines)))
            if not chunk:
                self.exhausted = True
                break
            lines.extend(line.rstrip('\r\n') for line in chunk if line.strip())
        return lines or None

    def close(self):
        if self.input is not sys.stdin and not self.input.closed:
            self.input.close()


# @jit(nopython=True)
def BS_SNV_Caller_batch(lines: list, params: SNVparams):

    if not isinstance(lines, PreparedBatch):
        if not lines:
            return None
        lines = prepare_batch(lines, 1, set(), None)

    depth = np.sum(lines.reads, axis=1)
    keep = (lines.refs != 'N') & (depth >= params.min_depth)
    if not keep.any():
        return None
    raw_reads = lines.reads[keep]
    depth = depth[keep]
    refs = lines.refs[keep]
    patterns = lines.patterns[keep]
    chrs_all = lines.chrs[keep]
    poss_all = lines.poss[keep]
    reads = raw_reads.copy()
    high = reads > params.shrink_depth
    if high.any():
        reads[high] = shrink_depth(reads[high], params.shrink_depth)

    BASES = np.array(['A', 'T', 'C', 'G'])
    N_rows = len(refs)

    is_CG = patterns == 'CG'

    ## posterior \prop likelihood (multinomial) \times prior

    post_mx = np.zeros((N_rows, 10))

    for pattern, selected in (('CG', is_CG), ('CH', ~is_CG)):
        loglik = params.loglik[pattern]
        if np.isfinite(loglik).all():
            post_mx[selected] = reads[selected] @ loglik
        else:
            # Zero observations contribute zero even when their probability is
            # zero; positive observations of impossible categories exclude a GT.
            impossible = np.isneginf(loglik)
            scores = reads[selected] @ np.where(impossible, 0, loglik)
            scores[(reads[selected] > 0).astype(np.int8) @ impossible.astype(np.int8) > 0] = -np.inf
            post_mx[selected] = scores

    prior_mx = np.zeros((N_rows, 10))
    for ref in BASES:
        prior_mx[refs == ref, :] = params.priors[ref]
    # Retain the established arithmetic for ordinary positive-probability data.
    # With zero priors, normalize only among hypotheses that are possible.
    if (prior_mx == 0).any():
        with np.errstate(divide='ignore'):
            post_mx += np.log(prior_mx)
        prior_mx = np.ones_like(prior_mx)
    maxima = np.max(post_mx, axis=1, keepdims=True)
    if not np.isfinite(maxima).all():
        raise ValueError('Observed counts are impossible under the selected model parameters')
    post_mx = np.exp(post_mx - maxima)

    # post prob and normalization

    post_mx *= prior_mx
    post_mx = post_mx / np.sum(post_mx, axis=1, keepdims=True)

        
    # prob of unmutation (same with ref) was
    # regarded as p.value

    p_value = np.zeros(N_rows, dtype=float)
    for i in range(len(BASES)):
        I = refs == BASES[i]
        p_value[I] = post_mx[I, i]

    # significant sites

    i_sig = p_value < params.pvalue

    # number of mutative sites
    n_sig = i_sig.sum()
    if n_sig == 0: return(None)

    # return singnificant sites only

    p_values = p_value[i_sig]
    chrs = chrs_all[i_sig]
    poss = poss_all[i_sig]
    reffs = refs[i_sig]
    
    # post prop of sig sites
    sig_post = post_mx[i_sig, :]
    # allele frequencies
    allele_freq = sig_post @ params.allele_weights.T

    # strand coverage
    DP_watson = np.sum(raw_reads[i_sig, :4], axis=1)
    DP_crick = np.sum(raw_reads[i_sig, 4:8], axis=1)
    depths = depth[i_sig]

    # probability of homozygote/heterozygote
    p_homozyte = np.sum(sig_post[:, :4], axis=1)
    p_heterzyte = np.sum(sig_post[:, 4:], axis=1)

    # max posterior probability
    # sure of certain genotype or not
    max_prop = np.max(sig_post, axis=1)
    k_max_post = np.argmax(sig_post, axis=1)

    # # .snv format output
    # res_snv = format_snv(chrs, poss, reffs, p_values, p_homozyte, allele_freq, DP_watson, DP_crick)

    # # .vcf format output
    # res_vcf = format_vcf(chrs, poss, reffs, p_values, p_homozyte, allele_freq, DP_watson, DP_crick)

    # res = SNVResultsBatch(chrs, poss, reffs, p_values, p_homozyte, allele_freq, DP_watson, DP_crick)
    # res.format_ouptput()

    res_snv = []
    for i in range(n_sig):
        res_snv.append('%s\t%s\t%s\t%.2e\t%.2e\t%.2e\t%.2e\t%.2e\t%.2e\t%.2e\t%.2e\t%d\t%d\n' % (
        chrs[i], poss[i], reffs[i],
        p_values[i], max_prop[i], 
        p_homozyte[i], p_heterzyte[i],
        allele_freq[i,0], allele_freq[i,1], allele_freq[i,2], allele_freq[i,3],
        DP_watson[i], DP_crick[i]
        ))

    ## vcf results

    # BASES_dict = {'A':0, 'T':1, 'C':2, 'G':3}

    # vcf_QUAL = np.fmin(MAX_PHRED_SCORE, np.int32(np.around(-10*np.log10(np.fmax(EPS, p_values)))))
    vcf_QUAL = phredScore(p_values)
    genotypes = ('AA', 'TT', 'CC', 'GG', 'AC', 'AG', 'AT', 'CG', 'CT', 'GT')
    # Confidence in the homozygous/heterozygous class of the called genotype.
    vcf_GQH = phredScore(np.where(k_max_post < 4, p_heterzyte, p_homozyte))

    # Sum the nine alternative posteriors directly (not 1-max, which loses
    # precision for confident calls), preserving their original order.
    alternatives = np.ones(sig_post.shape, dtype=bool)
    alternatives[np.arange(n_sig), k_max_post] = False
    vcf_GQs = phredScore(sig_post[alternatives].reshape(n_sig, 9).sum(axis=1))
    # Sort all three non-reference allele probabilities in one NumPy call.
    # Preserve the previous per-row argsort order, including tied frequencies.
    alt_mask = reffs[:, None] != BASES
    alt_freq = allele_freq[alt_mask].reshape(n_sig, 3)
    alt_bases = np.broadcast_to(BASES, (n_sig, 4))[alt_mask].reshape(n_sig, 3)
    alt_order = np.argsort(-alt_freq, axis=1)
    sorted_freq = np.take_along_axis(alt_freq, alt_order, axis=1).tolist()
    sorted_bases = np.take_along_axis(alt_bases, alt_order, axis=1).tolist()

    # Convert once to Python scalars: formatting thousands of tiny NumPy arrays
    # costs more than the three-allele bookkeeping itself.
    records = zip(chrs.tolist(), poss.tolist(), reffs.tolist(),
                  sorted_bases, sorted_freq, k_max_post.tolist(),
                  vcf_QUAL.tolist(), vcf_GQs.tolist(), vcf_GQH.tolist(),
                  depths.tolist(), DP_watson.tolist(), DP_crick.tolist())
    res_vcf = []
    for chrom, pos, ref, bases, frequencies, genotype, qual, gq, gqh, dp, dpw, dpc in records:
        called_genotype = genotypes[genotype]
        selected = [(base, freq) for base, freq in zip(bases, frequencies)
                    if freq > 0.05 or base in called_genotype]
        alt = ','.join(base for base, _ in selected) or '.'
        filter_value = 'q30' if qual < 30 else 'PASS'
        info = f'NS=1;DP={dp};DPW={dpw};DPC={dpc}'
        if selected:
            info += ';AF=' + ','.join('%.3f' % freq for _, freq in selected)
        alleles = [ref] + [base for base, _ in selected]
        gt = '/'.join(map(str, sorted(alleles.index(base) for base in called_genotype)))
        sample = f'{gt}:{gq}:{gqh}:{dp}:{dpw}:{dpc}'
        res_vcf.append(f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{filter_value}\t{info}\tGT:GQ:GQH:DP:DPW:DPC\t{sample}\n')

    return SNVResultsBatch(snv=res_snv, vcf=res_vcf)
    # return (res_snv, res_vcf)

def prepare_batch(lines, coordinate_base, contigs, reference_contigs):
    chrs, refs, poss, patterns, reads = [], [], [], [], []
    for line in lines:
        fields = line.split('\t')
        if len(fields) != 16:
            raise ValueError('ATCGmap rows must have 16 tab-separated columns')
        chrom = fields[0]
        # Validate each contig name once per batch, not once per site.
        if chrom not in contigs:
            if not chrom or re.search(r'[\s,<>"]', chrom):
                raise ValueError('Invalid contig name: ' + repr(chrom))
            if reference_contigs is not None and chrom not in reference_contigs:
                raise ValueError('Contig missing from reference FAI: ' + chrom)
            contigs.add(chrom)
        position = int(fields[2]) + (1 - coordinate_base)
        if position > 2**63 - 1:
            raise ValueError('Input position exceeds the supported integer range')
        if fields[3] not in ('CG', 'CH', 'CHG', 'CHH', '--'):
            raise ValueError('Unknown methylation context: ' + fields[3])
        if position < 1:
            raise ValueError('Input position must be >= its coordinate base; use --input-coordinate-base 0 for zero-based data')
        if reference_contigs is not None:
            if position > reference_contigs[chrom]:
                raise ValueError('Position exceeds reference contig length: ' + chrom)
        if fields[1] not in 'ATCGN' or len(fields[1]) != 1:
            raise ValueError('Reference base must be A, T, C, G or N')
        counts = (fields[5], fields[6], fields[7], fields[8],
                  fields[11], fields[10], fields[13], fields[12])
        chrs.append(chrom)
        refs.append(fields[1])
        poss.append(str(position))
        patterns.append(fields[3])
        reads.append(counts)
    counts = np.asarray(reads, dtype=np.int64).reshape(-1, 8)
    if (counts < 0).any():
        raise ValueError('Read counts must be non-negative')
    if (counts > 2147483647).any() or (counts.sum(axis=1) > 2147483647).any():
        raise ValueError('Read depth exceeds the VCF Integer range')
    return PreparedBatch(np.array(chrs), np.array(refs), np.array(poss),
                         np.array(patterns), counts)


def call_input_batch(lines, params, coordinate_base, reference_contigs):
    """Parse and call in the worker; return only contigs and variant records."""
    contigs = set()
    prepared = prepare_batch(lines, coordinate_base, contigs, reference_contigs)
    return contigs, BS_SNV_Caller_batch(prepared, params)


def BS_SNV_CAller(options: Namespace):
    """Spool variant results to disk, then write globally sorted BGZF output."""
    params = SNVparams(options)
    params.set_model_params()
    if params.num_process < 1 or params.pool_upper_num < 1:
        raise ValueError('num-process and pool-upper-num must be positive')
    if not params.sampleID or not params.sampleID.isprintable() or re.search(r'\s', params.sampleID):
        raise ValueError('Sample name must be nonempty and contain no whitespace')
    if getattr(options, 'keep_order', None) is not None:
        logging.warning('--keep-order is deprecated and ignored; output is always coordinate-sorted')

    validate_output_paths([params.infile, getattr(options, 'reference_fai', None)], [params.out_snv, params.out_vcf, params.out_vcf + ".tbi", params.out_vcf + ".csi"])
    reference_contigs = None
    if getattr(options, 'reference_fai', None):
        reference_contigs = {}
        with open(options.reference_fai) as handle:
            for line in handle:
                fields = line.rstrip().split('\t')
                if len(fields) < 2 or fields[0] in reference_contigs:
                    raise ValueError('Invalid or duplicate contig in reference FAI')
                length = int(fields[1])
                if length < 1 or not fields[0] or re.search(r'[\s,<>"]', fields[0]):
                    raise ValueError('Invalid contig name or length in reference FAI')
                reference_contigs[fields[0]] = length
        if not reference_contigs:
            raise ValueError('Reference FAI is empty')
    contigs = set()
    reader = LineFile(params.infile, params.batch_size, params.gzip_backend)
    output_dir = os.path.dirname(os.path.abspath(params.outprefix))
    try:
        with tempfile.TemporaryDirectory(prefix='.bsgenova-', dir=output_dir) as tempdir, ExitStack() as stack:
            db = sqlite3.connect(os.path.join(tempdir, 'variants.sqlite'))
            stack.callback(db.close)
            # This database is disposable staging data, never a recoverable
            # output. Skip durability fsyncs/journaling on the temporary store.
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA synchronous=OFF')
            # Larger pages reduce small random I/O on mounted filesystems.
            # Keep the page cache bounded (64 MiB), even for genome-wide runs.
            db.execute('PRAGMA page_size=65536')
            db.execute('PRAGMA cache_size=-65536')
            db.execute('PRAGMA temp_store=FILE')
            db.execute('CREATE TABLE variants (chrom TEXT, pos INTEGER, snv TEXT, vcf TEXT)')
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=params.num_process)) if params.num_process > 1 else None
            exhausted = False
            while not exhausted:
                jobs = []
                for _ in range(params.pool_upper_num * params.num_process if pool else 1):
                    lines = next(reader)
                    if lines is None:
                        exhausted = True
                        break
                    args = (lines, params, getattr(options, 'input_coordinate_base', 1), reference_contigs)
                    jobs.append(pool.submit(call_input_batch, *args)
                                if pool else call_input_batch(*args))
                for job in jobs:
                    batch_contigs, result = job.result() if pool else job
                    contigs.update(batch_contigs)
                    if result is not None:
                        db.executemany('INSERT INTO variants VALUES (?, ?, ?, ?)',
                                       ((vcf.split('\t', 2)[0], int(vcf.split('\t', 2)[1]), snv, vcf)
                                        for snv, vcf in zip(result.snv, result.vcf)))
            db.commit()
            # A disk-backed index avoids retaining all variant records in RAM.
            db.execute('CREATE INDEX variant_order ON variants (chrom, pos)')
            ordered_contigs = list(reference_contigs) if reference_contigs is not None else sorted(contigs)
            headers = params.VCF_HEADER[:-1] + [
                '##contig=<ID=%s%s>\n' % (chrom, ',length=%d' % reference_contigs[chrom]
                                           if reference_contigs is not None else '')
                for chrom in ordered_contigs
            ] + params.VCF_HEADER[-1:]
            # Stage complete outputs before replacing any previous successful run.
            staged_snv = os.path.join(tempdir, 'result.snv.gz')
            staged_vcf = os.path.join(tempdir, 'result.vcf.gz')
            with open_gzip(staged_snv, 'wt', backend=params.gzip_backend) as snv_out, pysam.BGZFile(staged_vcf, 'w') as vcf_out:
                vcf_out.write(''.join(headers).encode('utf-8'))
                for chrom in ordered_contigs:
                    for snv, vcf in db.execute('SELECT snv, vcf FROM variants WHERE chrom=? ORDER BY pos, rowid', (chrom,)):
                        snv_out.write(snv)
                        vcf_out.write(vcf.encode('utf-8'))
            publish_outputs([(staged_snv, params.out_snv), (staged_vcf, params.out_vcf)],
                            [params.out_vcf + '.tbi', params.out_vcf + '.csi'])
    finally:
        reader.close()


def as_bool(x: str):
    x = x.upper()
    if x in ["TRUE", "T", "YES", "Y"] : return True
    if x in ["FALSE", "F", "NO", "N"] : return False
    raise ArgumentTypeError('Expected true/false or yes/no')

if __name__ == '__main__':

    # parse command line
    
    usage = 'Usage: bsgenova.py -i sample.ATCGmap.gz [options]'
    desc = 'genotype/SNP calling from bisulfite-sequencing data'

    parser = ArgumentParser(description=desc)
    parser.add_argument('-i', '--atcg-file', dest='infile', help='an input .ATCGmap[.gz] file, default: read from stdin', type=str, required=False, default="-")
    parser.add_argument('-o', '--output-prefix', dest='outprefix', help='prefix of output files, a prefix.snv.gz and a prefix.vcf.gz will be returned, by default, the input basename before its first dot is used in the current directory', type=str, required=False, default='-')
    parser.add_argument('--sample-name', dest='sampleID', help='the sample name used in vcf file. by default, use the basename of output specified by --output-prefix', type=str, required=False, default='-')
    parser.add_argument('-m', '--mutation-rate', dest='mutation_rate', help='mutation rate of a haploid base', type=float, default=0.001)
    parser.add_argument('-e', '--error-rate', dest='error_rate', help='error rate that a base is mis-detected due to sequencing or mapping', type=float, default=0.03)
    parser.add_argument('-c', '--methy-cg', dest='methy_cg', help=' methylation rate of CpG-context cytosines', type=float, default=0.6)
    parser.add_argument('-n', '--methy-ch', dest='methy_ncg', help='methylation rate of non-CpG-context cytosines', type=float, default=0.01)
    parser.add_argument('-d', '--min-depth', dest='min_depth', help='sites with coverage depth less than this value will be skipped', type=int, default=10)
    parser.add_argument('-p', '--pvalue', dest='pvalue', help='p-value threshold', type=float, default=0.01)
    parser.add_argument('--shrink-depth', dest='shrink_depth', help='sites with coverage greater than this value will be shrunk by a square-root transform', type=int, default=60)
    parser.add_argument('--batch-size', dest='batch_size', help='a batch of sites will be processed at the same time', type=int, default=10000)
    parser.add_argument('-P', '--num-process', dest='num_process', help='number of processes in parallel', type=int, default=4)
    parser.add_argument('--pool-lower-num', dest='pool_lower_num', help='deprecated; retained for compatibility and ignored', type=int, default=10)
    parser.add_argument('--pool-upper-num', dest='pool_upper_num', help='upper number of batches in memory pool per process', type=int, default=30)
    parser.add_argument('--keep-order', dest='keep_order', help=SUPPRESS, type=as_bool, default=None)
    parser.add_argument('--gzip-backend', choices=('auto', 'isal', 'stdlib'), default='auto', help='gzip input/SNV compression backend; VCF always uses BGZF')
    parser.add_argument('--input-coordinate-base', type=int, choices=(0, 1), default=1, help='coordinate base of input ATCGmap; VCF and SNV output are always 1-based')
    parser.add_argument('--reference-fai', help='optional reference FASTA index: contig order, lengths and coordinate validation')
    parser.add_argument('-v', '--version', action='version', version='%(prog)s ' + __version__)

    options = parser.parse_args()

    BS_SNV_CAller(options)
