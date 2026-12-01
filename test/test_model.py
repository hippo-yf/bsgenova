"""Scalar probability oracle and numerical/input boundaries."""
import math
import unittest
import numpy as np
import bsgenova as caller
from test_regressions import params, row

BASES = "ATCG"
GENOTYPES = ("AA", "TT", "CC", "GG", "AC", "AG", "AT", "CG", "CT", "GT")
COMPLEMENT = dict(zip("ATCG", "TAGC"))


def scalar_posterior(ref, counts, methylation, p):
    # Independent scalar implementation of the existing approximate observation
    # model and its legacy prior weights; do not call caller likelihood helpers.
    m, e = p.mutation_rate, p.error_rate
    r = methylation
    transitions = {
        "A": (1-3*m-3*e, 2*m-m*r+e, m*r+e, m+e),
        "T": (m+e, 1-2*m-m*r-3*e, m*r+e, m+e),
        "C": (m+e, m+e+(1-3*m-3*e)*(1-r), (1-3*m-3*e)*r, m+e),
        "G": (m+e, 2*m-m*r+e, m*r+e, 1-3*m-3*e),
    }
    observed = [counts[i] for i in (0,1,2,3,5,4,7,6)]
    observed = [round(math.sqrt(n)+p.shrink_depth-math.sqrt(p.shrink_depth))
                if n > p.shrink_depth else n for n in observed]
    scores = []
    prior_p = m+e
    for a,b in GENOTYPES:
        mu = [(transitions[a][j]+transitions[b][j])/4 for j in range(4)]
        mu += [(transitions[COMPLEMENT[a]][j]+transitions[COMPLEMENT[b]][j])/4 for j in range(4)]
        prior = ((1-3*prior_p)**2 if a == b == ref else
                 2*prior_p*(1-3*prior_p) if a != b and ref in (a,b) else prior_p**2)
        score = math.log(prior) if prior else -math.inf
        for count, prob in zip(observed, mu):
            if count:
                score += count*math.log(prob) if prob else -math.inf
        scores.append(score)
    maximum = max(scores)
    if not math.isfinite(maximum):
        raise ValueError("Impossible observations")
    weights = [math.exp(score-maximum) for score in scores]
    return np.array([weight/sum(weights) for weight in weights])


def phred(prob):
    return min(999, round(-10*math.log10(max(10**-99.9, prob))))


class ModelTests(unittest.TestCase):
    def test_scalar_oracle_all_reference_bases_and_contexts(self):
        rng = np.random.default_rng(726)
        for overrides in ({}, {"methy_cg":0, "methy_ncg":1}, {"error_rate":0}, {"mutation_rate":0}):
            p = params(**overrides)
            lines, expected = [], {}
            for i in range(160):
                ref = BASES[i%4]
                context = ("CG", "CHG", "CHH", "--")[(i//4)%4]
                counts = rng.multinomial(int(rng.integers(10,500)), rng.dirichlet([.3]*8)).tolist()
                post = scalar_posterior(ref, counts, p.methy_cg if context == "CG" else p.methy_ncg, p)
                line = row(ref, counts, i+1).split("\t")
                line[3] = context
                lines.append("\t".join(line))
                if post[BASES.index(ref)] < p.pvalue:
                    expected[i+1] = (ref, counts, post)
            result = caller.BS_SNV_Caller_batch(lines, p)
            self.assertEqual(len(result.vcf), len(expected))
            for vcf, snv in zip(result.vcf, result.snv):
                fields = vcf.strip().split("\t")
                ref, counts, post = expected[int(fields[1])]
                sample = fields[9].split(":")
                alleles = [ref]+fields[4].split(",")
                genotype = ''.join(sorted(alleles[int(x)] for x in sample[0].split('/')))
                k = int(post.argmax())
                self.assertEqual(genotype, GENOTYPES[k])
                self.assertEqual(int(fields[5]), phred(post[BASES.index(ref)]))
                self.assertEqual(int(sample[1]), phred(sum(post[j] for j in range(10) if j != k)))
                self.assertEqual(int(sample[2]), phred(sum(post[4:]) if k < 4 else sum(post[:4])))
                self.assertEqual(list(map(int,sample[3:])), [sum(counts),sum(counts[:4]),sum(counts[4:])])
                af = [sum(prob*gt.count(base)/2 for gt,prob in zip(GENOTYPES,post)) for base in BASES]
                details = snv.split()
                np.testing.assert_allclose(list(map(float,details[7:11])), af, rtol=.006, atol=1e-300)

    def test_observation_probabilities_sum_to_one(self):
        for rate in (0,.6,1):
            p = params(methy_cg=rate)
            self.assertTrue((np.exp(p.loglik['CG']) >= 0).all())
            np.testing.assert_allclose(np.exp(p.loglik['CG']).sum(axis=0), np.ones(10))
            np.testing.assert_allclose(p.allele_weights.sum(axis=0), np.ones(10))

    def test_zero_methylation_does_not_drop_valid_variant(self):
        with np.errstate(all='raise'):
            result = caller.BS_SNV_Caller_batch([row(counts=(0,20,0,0,0,20,0,0))], params(methy_cg=0))
        self.assertIsNotNone(result)
        self.assertNotIn('nan', result.vcf[0])

    def test_zero_error_and_mutation_impossible_counts_raise(self):
        p = params(error_rate=0, mutation_rate=0)
        self.assertIsNone(caller.BS_SNV_Caller_batch([row(counts=(20,0,0,0,20,0,0,0))],p))
        with self.assertRaisesRegex(ValueError,'impossible'):
            caller.BS_SNV_Caller_batch([row()],p)

    def test_each_of_ten_genotypes_on_both_strands(self):
        p=params(shrink_depth=100000)
        probabilities=np.exp(p.loglik['CG'])
        for k,genotype in enumerate(GENOTYPES):
            ref='A' if genotype=='GG' else 'G'
            model_counts=np.round(probabilities[:,k]*10000).astype(int)
            input_counts=model_counts[[0,1,2,3,5,4,7,6]]
            result=caller.BS_SNV_Caller_batch([row(ref,input_counts)],p)
            self.assertIsNotNone(result)
            fields=result.vcf[0].split('\t')
            alleles=[ref]+fields[4].split(',')
            self.assertEqual(''.join(sorted(alleles[int(i)] for i in fields[9].split(':')[0].split('/'))),genotype)

    def test_parameter_ranges(self):
        invalid = [(key,value) for key in ('mutation_rate','error_rate','methy_cg','methy_ncg','pvalue')
                   for value in (-.1,1.1,float('nan'),float('inf'))]
        invalid += [(key,0) for key in ('min_depth','shrink_depth','batch_size','num_process','pool_upper_num','pvalue')]
        for key,value in invalid:
            with self.subTest(key=key,value=value), self.assertRaises(ValueError):
                params(**{key:value})
        with self.assertRaises(ValueError):
            params(error_rate=.6,mutation_rate=.5)

    def test_phred_and_depth_shrink_boundaries(self):
        np.testing.assert_array_equal(caller.phredScore(np.array([1,.1,.001,0,1e-100])), [0,10,30,999,999])
        counts = np.array([0,1,59,60,61,1000])
        values = caller.shrink_depth(counts.copy(),60)
        np.testing.assert_array_equal(values[:4],counts[:4])
        self.assertTrue((np.diff(values)>=0).all())
        self.assertTrue((values<=counts).all())

    def test_malformed_rows_and_vcf_integer_overflow(self):
        base = row().split('\t')
        changes = [(0,''),(0,'chr 1'),(1,'R'),(1,'AA'),(2,'1.5'),(2,str(2**70)),(3,'typo'),(5,'-1')]
        for index,value in changes:
            fields=base.copy(); fields[index]=value
            with self.subTest(index=index,value=value), self.assertRaises(ValueError):
                caller.prepare_batch(['\t'.join(fields)],1,set(),None)
        for counts in ((2147483648,0,0,0,0,0,0,0),(2147483647,1,0,0,0,0,0,0)):
            with self.assertRaisesRegex(ValueError,'VCF Integer'):
                caller.prepare_batch([row(counts=counts)],1,set(),None)
        with self.assertRaises(ValueError):
            caller.prepare_batch(['\t'.join(base[:-1])],1,set(),None)
