"""Audit post-hoc descriptions of the saved endpoints and legacy input digest."""
import csv, hashlib, unittest
from pathlib import Path
from diagnostics import derive, OUT
class Diagnostics(unittest.TestCase):
    def test_retention_and_shots(self):
        with (OUT/'diagnostics.csv').open() as f:
            saved=list(csv.DictReader(f))
        self.assertEqual(saved,[{k:str(v) for k,v in r.items()} for r in derive()])
        for r in saved:
            self.assertEqual(int(r['ever'])-int(r['lost']), int(r['success']))
        with (OUT/'runs.csv').open() as f:
            rs=list(csv.DictReader(f))
        self.assertEqual(sum(int(r['circuits']) for r in rs),138720)
        uni=[r for r in rs if (r['method'],r['mode'],r['noise'],r['budget'])==('ancilla','221','0','1566720')]
        self.assertEqual(sum(r['final_k']=='0' and r['success']=='0' for r in uni),5)
        self.assertEqual(sum(r['final_k']=='0' for r in uni),11)
    def test_archived_original(self):
        original=(OUT.parent/'legacy'/'Kerr-Ringdown.zip').read_bytes()
        self.assertEqual(hashlib.sha256(original).hexdigest(),
                         '045f66a6917c46a70a44764bb296982a27a73a5826f8a766cb55f6d4bb5d02d6')
