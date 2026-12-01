import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import test_regressions
from test_regressions import row, ROOT


class CLITests(unittest.TestCase):
    def test_invalid_options_fail_before_replacing_outputs(self):
        harness=test_regressions.RegressionTests()
        with tempfile.TemporaryDirectory() as tmp:
            run,prefix=harness.run_caller(tmp,'single',row()+'\n')
            self.assertEqual(run.returncode,0,run.stderr)
            original=Path(str(prefix)+'.vcf.gz').read_bytes()
            for flags in (['--methy-cg','nan'],['--error-rate','-1'],['--pvalue','0'],['--batch-size','0'],
                          ['--shrink-depth','0'],['--sample-name','bad name'],['--keep-order','treu']):
                with self.subTest(flags=flags):
                    run,_=harness.run_caller(tmp,'single',row()+'\n',flags)
                    self.assertNotEqual(run.returncode,0)
                    self.assertEqual(Path(str(prefix)+'.vcf.gz').read_bytes(),original)

    def test_empty_fai_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            fai=Path(tmp)/'empty.fai'; fai.write_text('')
            run,_=test_regressions.RegressionTests().run_caller(tmp,'single','',['--reference-fai',str(fai)])
            self.assertNotEqual(run.returncode,0)
            self.assertIn('empty',run.stderr)

    def test_abrupt_worker_exit_fails_without_hanging(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp); source=tmp/'input'; source.write_text(row()+'\n')
            prefix=tmp/'failed'
            helper=tmp/'crash_test.py'
            helper.write_text("import sys, os\nfrom argparse import Namespace\nsys.path.insert(0,"+repr(str(ROOT))+")\nimport bsgenova\ndef crash(*args):\n    os._exit(7)\nif __name__ == '__main__':\n    bsgenova.call_input_batch=crash\n    options=Namespace(infile="+repr(str(source))+",outprefix="+repr(str(prefix))+",sampleID='s',mutation_rate=.001,error_rate=.03,methy_cg=.6,methy_ncg=.01,min_depth=10,pvalue=.01,shrink_depth=60,batch_size=1,num_process=2,pool_lower_num=1,pool_upper_num=1)\n    bsgenova.BS_SNV_CAller(options)\n")
            run=subprocess.run([sys.executable,str(helper)],capture_output=True,text=True,timeout=15)
            self.assertNotEqual(run.returncode,0)
            self.assertIn('BrokenProcessPool',run.stderr)
            self.assertFalse(Path(str(prefix)+'.vcf.gz').exists())
            self.assertEqual(list(tmp.glob('.bsgenova-*')),[])

    def test_spawn_multiprocessing(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp); source=tmp/'input'; source.write_text(row(pos=2)+'\n'+row()+'\n')
            prefix=tmp/'spawn'
            helper=tmp/'spawn_test.py'
            helper.write_text("import sys, multiprocessing\nfrom argparse import Namespace\nsys.path.insert(0,"+repr(str(ROOT))+")\nimport bsgenova\nif __name__ == '__main__':\n    multiprocessing.set_start_method('spawn')\n    options=Namespace(infile="+repr(str(source))+",outprefix="+repr(str(prefix))+",sampleID='s',mutation_rate=.001,error_rate=.03,methy_cg=.6,methy_ncg=.01,min_depth=10,pvalue=.01,shrink_depth=60,batch_size=1,num_process=2,pool_lower_num=1,pool_upper_num=1)\n    bsgenova.BS_SNV_CAller(options)\n")
            run=subprocess.run([sys.executable,str(helper)],capture_output=True,text=True,timeout=30)
            self.assertEqual(run.returncode,0,run.stderr)
            with gzip.open(str(prefix)+'.vcf.gz','rt') as handle:
                records=[line.split('\t') for line in handle if not line.startswith('#')]
            self.assertEqual([r[1] for r in records],['1','2'])
