"""Ensure that the joint audit catches changes in clocks, modes and geometry."""
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import unittest

from validation.audit_round5 import axis, critical


class RoundFiveAudit(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        data = Path(__file__).resolve().parents[1]/'results'
        for name in ('axis_orbit', 'axis_beam', 'axis_modes', 'critical_fall', 'window_pressure'):
            copyfile(data/(name+'.csv'), self.folder/(name+'.csv'))

    def change(self, name, position, key, val):
        path = self.folder/(name+'.csv')
        rows = path.read_text(encoding='utf8').splitlines()
        cells = rows[position].split(',')
        cells[rows[0].split(',').index(key)] = val
        rows[position] = ','.join(cells)
        path.write_text('\n'.join(rows)+'\n', encoding='utf8')

    def test_return_time(self):
        axis(self.folder)
        self.change('axis_orbit', 84, 'tau', '-3.14159265359')
        with self.assertRaisesRegex(ValueError, 'ordered orbit'):
            axis(self.folder)

    def test_radial_mode(self):
        self.change('axis_modes', 1, 'half', '0.76')
        with self.assertRaisesRegex(ValueError, 'mode half'):
            axis(self.folder)

    def test_relative_pressure(self):
        critical(self.folder)
        self.change('window_pressure', -1, 'classical', '0.9')
        with self.assertRaisesRegex(ValueError, 'Ricci anisotropy'):
            critical(self.folder)
