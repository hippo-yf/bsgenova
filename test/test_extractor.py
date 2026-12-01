"""Synthetic indexed BAM/FASTA tests with independently known methylation."""
import gzip
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import pysam
import bsextractor as extractor


def make_fixture(directory, sequence='CGNCAGCATTGCG', filtered=False, extra_contig=False, mismatch=False):
    directory=Path(directory)
    fasta=directory/'ref.fa'
    fasta.write_text('>chr1\n'+sequence+'\n'+('>missing\nCG\n' if extra_contig else ''))
    pysam.faidx(str(fasta))
    bam=directory/'reads.bam'
    header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':len(sequence)+int(mismatch)}]}
    with pysam.AlignmentFile(str(bam),'wb',header=header) as handle:
        reads=[(0,sequence,60,'I'),(0,sequence.replace('C','T'),60,'I'),
               (16,sequence,60,'I'),(16,sequence.replace('G','A'),60,'I')]
        if filtered:
            reads += [(flag,sequence,60,'I') for flag in (256,512,1024,2048)]
            reads += [(0,sequence,9,'I'),(0,sequence,60,'!')]
        for index,(flag,query,mq,quality) in enumerate(reads):
            read=pysam.AlignedSegment(); read.query_name='r'+str(index)
            read.query_sequence=query; read.flag=flag; read.reference_id=0
            read.reference_start=0; read.mapping_quality=mq; read.cigar=[(0,len(sequence))]
            read.query_qualities=pysam.qualitystring_to_array(quality*len(sequence)); handle.write(read)
    pysam.index(str(bam))
    return fasta,bam


def configuration(directory, fasta, bam, **changes):
    directory=Path(directory)
    values=dict(fafile=str(fasta),bamfile=str(bam),out_atcg=str(directory/'counts.txt'),
                out_cg=str(directory/'methyl.txt'),out_bed=str(directory/'methyl.bed'),
                chr='all',start=0,end=float('inf'),step=2,quality_threshold=20,
                context_size=3,coordinate_base=1,swap_strand=False,read_quality=10,gzip_backend='auto')
    values.update(changes)
    return extractor.Parameters(**values)


def context_oracle(sequence, index):
    base=sequence[index]
    if base=='C':
        flank=sequence[index:index+3]
    elif base=='G':
        flank=sequence[max(0,index-2):index+1][::-1].translate(str.maketrans('ATCGN','TAGCN'))
    else:
        return '--'
    if flank.startswith('CG'): return 'CG'
    if len(flank)<3 or any(b not in 'ATCG' for b in flank): return '--'
    return 'CHG' if flank[2]=='G' else 'CHH'


class ExtractorTests(unittest.TestCase):
    def test_contexts_strands_quality_filters_and_batch_invariance(self):
        sequence='CGNCAGCATTGCG'
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp,sequence,filtered=True)
            expected=None
            for step in (1,2,3,100):
                p=configuration(tmp,fasta,bam,step=step)
                extractor.methylExtractor(p)
                files=[Path(path).read_text() for path in (p.out_atcg,p.out_cg,p.out_bed)]
                if expected is not None: self.assertEqual(files,expected)
                expected=files
            rows=[line.split('\t') for line in files[0].splitlines()]
            self.assertEqual([int(r[2])-1 for r in rows],[i for i,b in enumerate(sequence) if b!='N'])
            for r in rows:
                index=int(r[2])-1; base=sequence[index]
                self.assertEqual(r[3],context_oracle(sequence,index))
                forward=[int(x) for x in r[5:9]]; reverse=[int(x) for x in r[10:14]]
                expected_w=[0]*4; expected_c=[0]*4
                for b in (base, 'T' if base=='C' else base): expected_w['ATCG'.index(b)]+=1
                for b in (base, 'A' if base=='G' else base): expected_c['ATCG'.index(b)]+=1
                self.assertEqual(forward,expected_w); self.assertEqual(reverse,expected_c)
                if base in 'CG': self.assertEqual(r[15],'0.50')
            cg=[line.split('\t') for line in files[1].splitlines()]
            self.assertEqual(len(cg),sum(b in 'CG' for b in sequence))
            self.assertTrue(all(r[5:]==['0.50','1','2'] for r in cg))
            bed=[line.split('\t') for line in files[2].splitlines()[1:]]
            self.assertEqual([int(r[1]) for r in bed],[i for i in range(len(sequence)) if context_oracle(sequence,i)=='CG'])
            self.assertTrue(all(int(r[2])==int(r[1])+1 and r[3]=='50' for r in bed))

    def test_two_base_and_unknown_flank_cpg(self):
        for sequence in ('CG','NCGN','CGN','NCG'):
            with self.subTest(sequence=sequence), tempfile.TemporaryDirectory() as tmp:
                fasta,bam=make_fixture(tmp,sequence)
                p=configuration(tmp,fasta,bam,step=1)
                extractor.methylExtractor(p)
                rows=[line.split('\t') for line in Path(p.out_cg).read_text().splitlines()]
                self.assertEqual(len(rows),2)
                self.assertTrue(all(r[3]=='CG' for r in rows))
                self.assertEqual(len(Path(p.out_bed).read_text().splitlines()),3)

    def test_range_coordinates_and_swap(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp)
            p=configuration(tmp,fasta,bam,start=1,end=10,coordinate_base=0)
            extractor.methylExtractor(p)
            original=[line.split('\t') for line in Path(p.out_atcg).read_text().splitlines()]
            self.assertTrue(all(1<=int(r[2])<10 for r in original))
            extractor.methylExtractor(p._replace(swap_strand=True,coordinate_base=1))
            swapped=[line.split('\t') for line in Path(p.out_atcg).read_text().splitlines()]
            for before,after in zip(original,swapped):
                self.assertEqual(int(after[2]),int(before[2])+1)
                self.assertEqual(before[5:10],after[10:15])
                self.assertEqual(before[10:15],after[5:10])

    def test_missing_bam_contig_is_empty_not_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp,extra_contig=True)
            p=configuration(tmp,fasta,bam,chr='missing')
            extractor.methylExtractor(p)
            self.assertEqual(Path(p.out_atcg).read_text(),'')

    def test_invalid_options_and_mismatched_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp)
            p=configuration(tmp,fasta,bam)
            invalid=[dict(chr='unknown'),dict(start=-1),dict(start=10,end=5),dict(step=0),
                     dict(coordinate_base=2),dict(context_size=2),dict(read_quality=-1),dict(quality_threshold=-1),
                     dict(out_atcg='',out_cg='',out_bed=''),dict(out_atcg='-',out_cg='-'),
                     dict(out_atcg=p.out_cg),dict(out_atcg=str(fasta)),dict(out_bed=str(bam))]
            for changes in invalid:
                with self.subTest(changes=changes), self.assertRaises(ValueError):
                    extractor.methylExtractor(p._replace(**changes))
            Path(str(bam)+'.bai').unlink()
            with self.assertRaises(ValueError): extractor.methylExtractor(p)
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp,mismatch=True)
            with self.assertRaisesRegex(ValueError,'mismatch'):
                extractor.methylExtractor(configuration(tmp,fasta,bam))

    def test_stdout_is_not_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp,'CG')
            stream=io.StringIO()
            with patch('sys.stdout',stream):
                extractor.methylExtractor(configuration(tmp,fasta,bam,out_atcg='-',out_cg='',out_bed=''))
            self.assertFalse(stream.closed)
            self.assertEqual(len(stream.getvalue().splitlines()),2)

    def test_failed_extraction_preserves_existing_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp)
            p=configuration(tmp,fasta,bam)
            for path in (p.out_atcg,p.out_cg,p.out_bed): Path(path).write_text('original')
            with patch.object(extractor.MyAlignmentFile,'Watson_Crick_coverage',side_effect=OSError('read error')):
                with self.assertRaisesRegex(OSError,'read error'): extractor.methylExtractor(p)
            for path in (p.out_atcg,p.out_cg,p.out_bed): self.assertEqual(Path(path).read_text(),'original')
            self.assertEqual(list(Path(tmp).glob('.bsextractor-*')),[])

    def test_bedgraph_integer_percentage_has_no_float_off_by_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta,bam=make_fixture(tmp,'CG')
            with pysam.AlignmentFile(str(bam),'wb',header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':2}]}) as handle:
                for strand in (0,16):
                    for i in range(100):
                        read=pysam.AlignedSegment(); read.query_name=str(strand)+'_'+str(i)
                        read.query_sequence=('CG' if i<29 else 'TG') if strand==0 else ('CG' if i<57 else 'CA')
                        read.flag=strand; read.reference_id=0; read.reference_start=0
                        read.mapping_quality=60; read.cigar=[(0,2)]; read.query_qualities=pysam.qualitystring_to_array('II')
                        handle.write(read)
            pysam.index(str(bam))
            p=configuration(tmp,fasta,bam)
            extractor.methylExtractor(p)
            values=[int(line.split('\t')[3]) for line in Path(p.out_bed).read_text().splitlines()[1:]]
            self.assertEqual(values,[29,57])

    def test_extractor_to_caller_pipeline(self):
        import subprocess
        import sys
        with tempfile.TemporaryDirectory() as tmp:
            # Ten forward/reverse reads support C rather than the reference A.
            fasta,bam=make_fixture(tmp,'AAA')
            with pysam.AlignmentFile(str(bam),'wb',header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':3}]}) as handle:
                for i in range(20):
                    read=pysam.AlignedSegment(); read.query_name=str(i); read.query_sequence='CCC'
                    read.flag=16 if i%2 else 0; read.reference_id=0; read.reference_start=0
                    read.mapping_quality=60; read.cigar=[(0,3)]; read.query_qualities=pysam.qualitystring_to_array('III')
                    handle.write(read)
            pysam.index(str(bam))
            p=configuration(tmp,fasta,bam,out_cg='',out_bed='',coordinate_base=0)
            extractor.methylExtractor(p)
            script=Path(extractor.__file__).with_name('bsgenova.py')
            prefix=Path(tmp)/'called'
            run=subprocess.run([sys.executable,str(script),'-i',p.out_atcg,'-o',str(prefix),'-P','2','--input-coordinate-base','0'],
                               capture_output=True,text=True,timeout=30)
            self.assertEqual(run.returncode,0,run.stderr)
            pysam.tabix_index(str(prefix)+'.vcf.gz',preset='vcf',force=True)
            with pysam.VariantFile(str(prefix)+'.vcf.gz') as handle:
                records=list(handle.fetch('chr1',0,3))
                self.assertEqual([r.pos for r in records],[1,2,3])
                self.assertTrue(all(r.ref=='A' and r.alts==('C',) for r in records))
                self.assertTrue(all(r.samples[0]['GT']==(1,1) and r.info['DP']==20 for r in records))

    def test_primary_read_filters(self):
        read=pysam.AlignedSegment(); read.mapping_quality=20
        for flag in (4,256,512,1024,2048):
            read.flag=flag
            self.assertFalse(extractor.check_read(True,10)(read))
        read.flag=0
        self.assertTrue(extractor.check_read(True,20)(read))
        self.assertFalse(extractor.check_read(False,20)(read))
        read.flag=16
        self.assertTrue(extractor.check_read(False,20)(read))
        self.assertFalse(extractor.check_read(False,21)(read))
