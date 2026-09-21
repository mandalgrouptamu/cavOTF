import configparser
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np
from cavotf.config import _load_physics
from cavotf.dynamics import apply_physics_overrides, make_param
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'cavotf/resources/DFTB_clean'))
import dftb
from funcLM import param

CELL = (78.228387655643715, 14.707145294364102, 9.036518515423753)

def physics(cell=None):
    config = configparser.ConfigParser()
    config.optionxform = str
    config.read('input.txt.example')
    config.remove_option('physics', 'cell')
    if cell is not None:
        config['physics']['cell'] = cell
    return _load_physics(config)

class CellTests(unittest.TestCase):
    def test_legacy_default(self):
        cfg = physics()
        self.assertEqual(cfg.cell, (10., 10., 10.))
        self.assertEqual(param().box, cfg.cell)
        np.testing.assert_allclose(dftb._build_atoms('H', [[0, 0, 0]], 10).cell, np.eye(3)*10)

    def test_config_to_atoms(self):
        for value in (', '.join(map(str, CELL)), ' '.join(map(str, CELL))):
            cfg = physics(value)
            for factory in (param, lambda: param()):
                obj = make_param(factory, cfg)
                apply_physics_overrides(obj, cfg)
                atoms = dftb._build_atoms('H', [[0, 0, 0]], obj.box)
                np.testing.assert_allclose(atoms.cell, np.diag(CELL))
                self.assertTrue(atoms.pbc.all())

    def test_invalid_cells(self):
        for value in ('', '10', '10 20', '1 2 3 4', '0 1 2', '-1 2 3', 'nan 2 3', 'inf 2 3', 'a b c'):
            with self.subTest(value=value), self.assertRaises(ValueError):
                physics(value)
        for value in (0, -1, float('nan'), [1, 2], [1, 2, 0], np.eye(3)):
            with self.subTest(value=value), self.assertRaises(ValueError):
                dftb.cell_lengths(value)

    def test_aimnet2_paths(self):
        with patch.object(dftb, '_CALCULATOR_BACKEND', 'aimnet2'), patch.object(dftb, '_aimnet2_calculator'), patch.object(dftb, '_aimnet2_forces_charges', return_value=(None,None)) as f, patch.object(dftb, '_aimnet2_autograd_dipole_gradient') as g:
            dftb.caldftb('H', [[0,0,0]], CELL)
            dftb.getdµ(1, np.zeros(3), 0, 'H', CELL, method='autograd')
            for call in (f.call_args, g.call_args):
                np.testing.assert_allclose(call.args[0].cell, np.diag(CELL))
                self.assertTrue(call.args[0].pbc.all())
