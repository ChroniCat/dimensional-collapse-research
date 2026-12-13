"""Check the committed playback and guard against swapping a frame or an event."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest
import shutil

from validation.audit_round4 import viewer


class Playback(unittest.TestCase):
    def test_viewer(self):
        viewer(Path(__file__).resolve().parents[1]/'results')

    def test_reject_corruption(self):
        src = Path(__file__).resolve().parents[1]/'results'
        with TemporaryDirectory() as root:
            folder = Path(root)
            for path in src.glob('falling_normal_*.csv'):
                shutil.copyfile(path, folder/path.name)
            page = (src/'fracture.html').read_text(encoding='utf-8')
            original = page.split('const d=', 1)[1].split(';', 1)[0]
            for damage in ('time', 'coordinate', 'link'):
                data = json.loads(original)
                if damage == 'time':
                    data['times'][6][0] += .01
                elif damage == 'coordinate':
                    data['samples']['2']['xyz'][7][-1][0] += 10000
                else:
                    data['samples']['2']['breaks'][0] += 1
                (folder/'fracture.html').write_text(
                    page.replace(original, json.dumps(data)), encoding='utf-8')
                with self.assertRaises(ValueError, msg=damage):
                    viewer(folder)
