"""Check an offline rebuild, the injection of the event and equal SVG scaling."""

import csv
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

from experiments import fall, observer


class Observer(unittest.TestCase):
    def test_standalone(self):
        with TemporaryDirectory() as root:
            folder = Path(root)
            fall.run(folder)
            observer.run(folder)
            page = (folder / 'fall.html').read_text(encoding='utf-8')
            self.assertNotIn('__DATA__', page)
            self.assertNotIn('<script src=', page)
            data = json.loads(re.search(r'const data=(.+);', page).group(1))
            with (folder / 'thick_focus.csv').open() as file:
                for row in csv.DictReader(file):
                    values = data[row['initial']]
                    self.assertEqual(len(values), 102)
                    self.assertTrue(all(b[0] > a[0] for a, b in zip(values, values[1:])))
                    hit, = [v for v in values if v[2] == 0]
                    self.assertEqual(hit[0], float(row['proper']))
                    self.assertEqual(hit[4], float(row['compact']))
                    self.assertLess(values[-1][2], 0)
            tree = ET.parse(folder / 'fall.svg')
            ellipses = tree.findall('.//{http://www.w3.org/2000/svg}ellipse')
            self.assertEqual(len(ellipses), 5)
            R = float(ellipses[0].attrib['rx'])
            self.assertEqual(float(ellipses[0].attrib['ry']), R)
            self.assertAlmostEqual(float(ellipses[-1].attrib['rx'])/R, data['0.9'][-1][3])
            self.assertAlmostEqual(float(ellipses[-1].attrib['ry'])/R, data['0.9'][-1][4])
