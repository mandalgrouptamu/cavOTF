import configparser
from pathlib import Path
import sys
import unittest

from cavotf.config import _load_physics
from cavotf.dynamics import apply_physics_overrides, make_param
from cavotf.timing import ATOMIC_TIME_PER_FS, steps_for_duration

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cavotf/resources/DFTB_clean"))
from funcLM import param


def physics(value=None):
    parser = configparser.ConfigParser()
    parser.optionxform = str
    parser.read(Path(__file__).resolve().parents[1] / "input.txt.example")
    parser.remove_option("physics", "totaltime")
    if value is not None:
        parser["physics"]["totaltime"] = value
    return _load_physics(parser)


class TotalTimeTests(unittest.TestCase):
    def test_default_is_unchanged(self):
        self.assertEqual(physics().totaltime, 6000)
        self.assertEqual(param().steps, 20000)

    def test_duration_reaches_parameter_and_legacy_override_paths(self):
        for value, expected in (("6000 # simulation time in fs", 20000),
                                ("3000", 10000), ("12000", 40000),
                                ("0.9", 3), ("1", 3)):
            cfg = physics(value)
            for factory in (param, lambda: param()):
                with self.subTest(value=value, factory=factory):
                    obj = make_param(factory, cfg)
                    apply_physics_overrides(obj, cfg)
                    self.assertEqual(obj.steps, expected)
                    self.assertEqual(obj.totaltime, cfg.totaltime)
                    self.assertEqual(obj.dt, 0.3 * ATOMIC_TIME_PER_FS)
                    self.assertEqual(obj.thermal_steps, cfg.thermal_steps)
            self.assertEqual(param(physics=cfg).steps, expected)

    def test_override_respects_custom_template_timestep(self):
        obj = param()
        obj.dt = 0.5 * ATOMIC_TIME_PER_FS
        apply_physics_overrides(obj, physics("3000"))
        self.assertEqual(obj.steps, 6000)

    def test_reject_invalid_duration(self):
        for value in ("0", "-1", "nan", "inf", "0.1", "bad", ""):
            with self.subTest(value=value), self.assertRaises(ValueError):
                physics(value)
        for value in (0, -1, float("nan"), float("inf")):
            with self.subTest(dt=value), self.assertRaises(ValueError):
                steps_for_duration(6000, value)
