from pathlib import Path
import tempfile
import unittest

import numpy as np
from ase import Atoms
from ase.calculators.singlepoint import SinglePointCalculator
from ase.io import read

from cavotf.trajectory import write_charge_frame


class ChargeTrajectoryTests(unittest.TestCase):
    def test_round_trip_preserves_charges_coordinates_cell_and_frame_alignment(self):
        # A water crossing the long periodic boundary must remain unwrapped.
        atoms = Atoms("OHH", positions=[[99.8, 2, 3], [100.7, 2, 3], [99.5, 2.9, 3]],
                      cell=[100, 10, 10], pbc=True)
        atoms.calc = SinglePointCalculator(atoms, charges=np.zeros(3))
        charges = np.array([-0.82, 0.41, 0.41])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "WaterMD_Cavity.xyz"
            write_charge_frame(path, atoms, charges, step=1, time_fs=0.3)
            atoms.positions += [0.1, 0, 0]
            write_charge_frame(path, atoms, charges * 0.9, step=6, time_fs=1.8)
            frames = read(path, index=":", format="extxyz")
            self.assertEqual(len(frames), 2)
            self.assertIn("Properties=species:S:1:pos:R:3:charge:R:1", path.read_text())
            for frame, factor, step, time in zip(frames, [1, 0.9], [1, 6], [0.3, 1.8]):
                np.testing.assert_allclose(frame.get_charges(), charges * factor)
                np.testing.assert_allclose(frame.cell, atoms.cell)
                self.assertTrue(frame.pbc.all())
                self.assertGreater(frame.positions[1, 0], 100)
                self.assertEqual(frame.info["step"], step)
                self.assertAlmostEqual(frame.info["time_fs"], time)
                self.assertEqual(frame.info["charge_units"], "e")
            np.testing.assert_allclose(frames[1].positions, atoms.positions)
            np.testing.assert_allclose(frames[0].positions, atoms.positions - [0.1, 0, 0])
            self.assertNotIn("charges", atoms.arrays)
            self.assertNotIn("step", atoms.info)

    def test_invalid_charges_do_not_create_output(self):
        atoms = Atoms("H")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "WaterMD_Cavity.xyz"
            for charges in ([], [0, 0], [[0]], [np.nan], [np.inf]):
                with self.subTest(charges=charges), self.assertRaises(ValueError):
                    write_charge_frame(path, atoms, charges, step=1, time_fs=0.3)
            self.assertFalse(path.exists())
