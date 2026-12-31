"""Standalone checks for the published inputs, receipt reader and Letter."""
from contextlib import redirect_stdout
import csv
import hashlib
import io
from pathlib import Path
import re
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.error import URLError
import zipfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import fetch_data as fetch
import check_models
import importance
import package_latex
import restore_models as models


class Receipts(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.data = b'reference pixels'
        self.entry = dict(file='data/ztf/cutouts/01234567891234.fits',
                          url='https://irsa.ipac.caltech.edu/example',
                          bytes=str(len(self.data)),
                          sha256=hashlib.sha256(self.data).hexdigest())

    def test_selection(self):
        blocks = fetch.plan()
        self.assertEqual({k: len(v) for k,v in blocks.items()}, {
            'ancillary':8, 'images_r.zip':63, 'images_g.zip':24, 'images_other.zip':517})
        images = [r for k,b in blocks.items() if k != 'ancillary' for r in b.values()]
        self.assertEqual(len({r['file'] for r in images}),604)
        self.assertEqual(sum(int(r['bytes']) for r in images),227404800)
        self.assertEqual(sum(int(r['bytes']) for r in blocks['ancillary'].values()),1688939)
        # Include checks against real pixels when the optional archives exist.
        for name, entries in blocks.items():
            if name != 'ancillary' and (fetch.DATA/name).is_file():
                fetch.verify_block(fetch.DATA/name, entries)

    def test_gaia_epoch_tables(self):
        ancillary = fetch.plan()['ancillary']
        tables = []
        for name in ('J1249_phot.csv','J1249_ccd.csv'):
            path = fetch.DATA/name
            fetch.validate(path.read_bytes(),ancillary[name])
            with path.open(encoding='utf-8-sig',newline='') as stream:
                data = list(csv.DictReader(stream))
            self.assertEqual(len(data),73)
            self.assertEqual({r['source_id'] for r in data},{'1516661563350890752'})
            index = {r['transit_id']:r for r in data}
            self.assertEqual(len(index),73)
            tables.append(index)
        self.assertEqual(set(tables[0]),set(tables[1]))
        with (fetch.DATA/'transits.csv').open(newline='') as stream:
            event = list(csv.DictReader(stream))
        self.assertEqual(len(event),12)
        for row in event:
            original = tables[0][row['transit']]
            self.assertAlmostEqual(float(original['g_flux']),float(row['g']),places=7)
            self.assertAlmostEqual(float(original['g_flux_error']),float(row['g_raw_e']),places=7)

    def test_invalid_ledger(self):
        entries = fetch.rows('origins.csv')
        pairs = fetch.rows('color_pairs.csv')
        index = next(i for i,r in enumerate(entries) if r['file'] in fetch.ANCILLARY)
        for key,val in [('url','http://irsa.ipac.caltech.edu/example'),
                        ('url','https://example.com/file'), ('bytes','0'),
                        ('sha256','invalid'),('status','HTTP_404')]:
            edited = entries.copy()
            edited[index] = dict(edited[index], **{key:val})
            with patch.object(fetch,'rows',side_effect=[edited,pairs]):
                with self.assertRaises(ValueError):
                    fetch.plan()
        with patch.object(fetch,'rows',return_value=entries+entries[:1]):
            with self.assertRaisesRegex(ValueError,'Duplicate'):
                fetch.plan()

    def test_local_mirror_never_downloads(self):
        product = self.root/self.entry['file']
        with patch.object(fetch,'urlopen',side_effect=AssertionError('unexpected network')):
            with self.assertRaises(FileNotFoundError):
                fetch.read_product(self.entry,self.root)
            fetch.save(product,self.data)
            self.assertEqual(fetch.read_product(self.entry,self.root),self.data)
            for bad in (self.data[:-1], b'X'+self.data[1:]):
                fetch.save(product,bad)
                with self.assertRaisesRegex(ValueError,'Different archive bytes'):
                    fetch.read_product(self.entry,self.root)

    def test_retry_and_cache(self):
        response = io.BytesIO(self.data)
        response.geturl = lambda:self.entry['url']
        with patch.object(fetch,'ROOT',self.root), patch.object(fetch.time,'sleep'), \
             patch.object(fetch,'urlopen',side_effect=[URLError('test'),response]) as web:
            self.assertEqual(fetch.read_product(self.entry),self.data)
            self.assertEqual(fetch.read_product(self.entry),self.data)
            self.assertEqual(web.call_count,2)
            cache = self.root/'tmp/receipts'/self.entry['sha256']
            cache.write_bytes(b'X'+self.data[1:])
            with self.assertRaisesRegex(ValueError,'Different archive bytes'):
                fetch.read_product(self.entry)
            self.assertEqual(web.call_count,2)

    def test_zip_members_and_bytes(self):
        path = self.root/'images.zip'
        key = Path(self.entry['file']).name
        block = {key:self.entry}
        for name,data in [(key,self.data), ('extra.fits',self.data), (key,b'changed')]:
            with zipfile.ZipFile(path,'w') as out:
                out.writestr(name,data)
            if name == key and data == self.data:
                fetch.verify_block(path,block)
            else:
                with self.assertRaises(ValueError):
                    fetch.verify_block(path,block)


class CurveRecovery(unittest.TestCase):
    def test_solver_startup_and_resume(self):
        # Distinct labels let us trace the order without loading a lens solver.
        x = np.arange(256*7,dtype=float).reshape(256,7)
        chosen = np.arange(130)
        scores = np.zeros(256)
        nodes = SimpleNamespace(t=np.arange(3.),collapse=lambda v:v.copy())
        calls = []

        def curves(draws,times,tol):
            calls.append(draws.copy())
            return np.full((len(draws),len(times)),2.)

        def run():
            importance.fine(901,x,scores,scores,scores,np.ones_like(scores),chosen)

        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), \
             patch.object(importance,'ROOT',Path(tmp)), patch.object(importance,'RES',Path(tmp)), \
             patch.object(importance,'Event'), patch.object(importance,'Nodes',return_value=nodes), \
             patch.object(importance,'gap_grid',return_value=np.arange(2.)), \
             patch.object(importance,'Binary') as pilot, \
             patch.object(importance,'physical',side_effect=lambda u,wide:u), \
             patch.object(importance,'mag',side_effect=curves):
            folder = Path(tmp)/'tmp/importance_901'
            folder.mkdir(parents=True)
            (folder/'fine_0.npz').write_bytes(b'obsolete cold-start data')
            run()
            pilot.return_value.values.assert_called_once()
            np.testing.assert_array_equal(pilot.return_value.values.call_args.args[0],x[-16:])
            np.testing.assert_array_equal(np.vstack(calls),x[chosen])
            with np.load(Path(tmp)/'importance_901.npz') as results:
                np.testing.assert_array_equal(results['baseline'],np.ones((130,3)))
                np.testing.assert_array_equal(results['gap'],np.ones((130,2)))
            calls.clear()
            pilot.reset_mock()
            run()
            self.assertFalse(calls)
            pilot.assert_not_called()
            (folder/'fine_warm16_128.npz').unlink()
            run()
            pilot.assert_not_called()
            self.assertEqual(len(calls),2)
            np.testing.assert_array_equal(calls[0],x[chosen[112:128]])
            np.testing.assert_array_equal(calls[1],x[chosen[128:]])


class Publication(unittest.TestCase):
    def test_saved_model_sets(self):
        inputs = ROOT/'data/particles'
        self.assertEqual(len(models.FILES),26)
        ledger = check_models.read_ledger()
        self.assertEqual(set(ledger),set(models.FILES))
        for name,arrays in ledger.items():
            self.assertEqual(len(arrays),15 if name.startswith('curves_') else 10)
            for member,(size,digest) in arrays.items():
                self.assertTrue(member.endswith('.npy') and size>0)
                self.assertRegex(digest,r'^[0-9a-f]{64}$')
        self.assertEqual({p.name for p in inputs.glob('*.npz')},
                         {name.replace('curves_','smc_') for name in models.FILES})

    def test_references(self):
        tex = ROOT/'manuscript'
        with (ROOT/'checks/references.csv').open(newline='') as fp:
            rows = list(csv.DictReader(fp))
        ledger = {r['key']:(r['year'],r['link']) for r in rows}
        self.assertEqual(len(ledger),len(rows))
        self.assertEqual(len(ledger),36)
        self.assertTrue(all(r['role'] and r['source'] and r['check_url'].startswith('https://')
                            for r in rows))
        bib = (tex/'references.tex').read_text().replace(r'\%', '%')
        refs = re.findall(r'\\bibitem\[.*?\((\d{4})\)\]\{(\w+)\}.*?\\href\{([^}]+)\}',bib)
        self.assertEqual(len(refs),bib.count(r'\bibitem'))
        self.assertEqual(len(refs),len(ledger))
        self.assertEqual({k:(y,url) for y,k,url in refs},ledger)
        text = '\n'.join((tex/page).read_text() for page in ('article.tex','limits.tex'))
        groups = re.findall(r'\\cite[tp](?:\[[^]]*\])*\{([^}]+)\}',text)
        self.assertEqual({k.strip() for g in groups for k in g.split(',')},set(ledger))

    def test_editable_source_package(self):
        package_latex.verify()

    def test_letter_inputs(self):
        for name in ['Gaia_GW190521','Gaia_GW190521_lines']:
            wrapper = (ROOT/'manuscript'/(name+'.tex')).read_text()
            self.assertIn(r'\input{article}',wrapper)
            proof = (ROOT/'output/pdf'/(name+'.pdf')).read_bytes()
            self.assertTrue(proof.startswith(b'%PDF-') and proof.rstrip().endswith(b'%%EOF'))
        for number in range(1,5):
            with zipfile.ZipFile(ROOT/'figure_data'/('fig%d.zip'%number)) as archive:
                self.assertIsNone(archive.testzip())
                self.assertIn('ReadMe.txt',archive.namelist())
        self.assertEqual(len((ROOT/'figure_data/tab1.txt').read_text().splitlines()),9)


if __name__ == '__main__':
    unittest.main()
