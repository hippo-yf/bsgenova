import io
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from argparse import ArgumentTypeError
import bsio
import bsgenova
import bsextractor


class IOSafetyTests(unittest.TestCase):
    def test_duplicate_input_symlink_and_hardlink_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'input'; source.write_text('original')
            with self.assertRaises(ValueError): bsio.validate_output_paths([str(source)],[str(source)])
            with self.assertRaises(ValueError): bsio.validate_output_paths([],['same','./same'])
            for kind in ('symlink','hardlink'):
                alias=Path(tmp)/kind
                if kind=='symlink': alias.symlink_to(source)
                else: os.link(source,alias)
                with self.assertRaises(ValueError): bsio.validate_output_paths([str(source)],[str(alias)])

    def test_publish_rolls_back_files_and_indexes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp)
            pairs=[]
            for index in (1,2):
                staged=tmp/('stage'+str(index)); staged.write_text('new'+str(index))
                target=tmp/('target'+str(index)); target.write_text('old'+str(index))
                pairs.append((str(staged),str(target)))
            index=tmp/'target2.tbi'; index.write_text('old index')
            replace=os.replace
            def fail_second(source,dest):
                if source==pairs[1][0]: raise OSError('injected publication failure')
                return replace(source,dest)
            with patch('os.replace',side_effect=fail_second):
                with self.assertRaisesRegex(OSError,'injected'):
                    bsio.publish_outputs(pairs,[str(index)])
            for number,(_,target) in enumerate(pairs,1): self.assertEqual(Path(target).read_text(),'old'+str(number))
            self.assertEqual(index.read_text(),'old index')
            self.assertEqual(list(tmp.glob('.bs-backup-*')),[])

    def test_publish_failure_without_previous_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp=Path(tmp); staged=tmp/'stage'; staged.write_text('new')
            target=tmp/'target'
            with self.assertRaises(FileNotFoundError):
                bsio.publish_outputs([(str(staged),str(target)),(str(tmp/'absent'),str(tmp/'second'))])
            self.assertFalse(target.exists())

    def test_stdin_is_not_closed_and_trailing_unused_column_preserved(self):
        stream=io.StringIO('chr1\tA\t1\tCG\t--\t0\t0\t20\t0\t0\t0\t0\t20\t0\t0\t\n')
        with patch('sys.stdin',stream):
            reader=bsgenova.LineFile('-',1)
            lines=next(reader)
            self.assertEqual(len(lines[0].split('\t')),16)
            reader.close()
        self.assertFalse(stream.closed)

    def test_blank_only_and_crlf_input(self):
        for text in ('', '\n\r\n  \n', 'a\r\nb\r\n\r\nc\r\n'):
            stream=io.StringIO(text)
            with patch('sys.stdin',stream):
                reader=bsgenova.LineFile('-',2)
                actual=[]
                while True:
                    batch=next(reader)
                    if batch is None: break
                    actual.extend(batch)
                reader.close()
            self.assertEqual(actual, ['a','b','c'] if text.startswith('a') else [])

    def test_boolean_options_reject_typos(self):
        for convert in (bsgenova.as_bool,bsextractor.as_bool):
            for value in ('True','yes','Y','t'): self.assertIs(convert(value),True)
            for value in ('False','no','N','f'): self.assertIs(convert(value),False)
            with self.assertRaises(ArgumentTypeError): convert('treu')
