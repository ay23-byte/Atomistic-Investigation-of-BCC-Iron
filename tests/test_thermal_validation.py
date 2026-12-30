import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

spec = importlib.util.spec_from_file_location(
    "thermal_validation", Path(__file__).resolve().parents[1] / "analysis" / "06b_thermal_validation.py"
)
validation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validation)


class ThermalValidationTests(unittest.TestCase):
    def test_independent_and_correlated_samples(self):
        rng = np.random.default_rng(42)
        noise = rng.normal(size=500)
        correlated = np.cumsum(noise)
        self.assertGreater(validation.effective_samples(noise), 200)
        self.assertLess(validation.effective_samples(correlated), 50)
        self.assertEqual(validation.diagnostics(np.ones(500))["flags"], "")

    def test_rdf_rejects_incomplete_and_accepts_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "rdf.dat"
            rows = ["# synthetic RDF fixture"]
            for step in [40000, 50000, 60000, 70000, 80000]:
                rows.append(f"{step} 400")
                rows.extend(f"{i+1} {(i+0.5)*0.02:.3f} 1 {i*0.1:.3f}" for i in range(400))
            path.write_text("\n".join(rows))
            self.assertEqual(validation.read_rdf(path).shape, (5, 400, 4))
            path.write_text("\n".join(rows[:-1]))
            with self.assertRaises(ValueError):
                validation.read_rdf(path)

    def test_thermal_data_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "thermal.dat"
            data = np.zeros((501, 9))
            data[:, 0] = np.arange(30000, 80001, 100)
            data[:, 1] = 300
            data[:, 3] = 27000
            data[:, 4] = 7.5
            data[:, 5] = 3
            data[:, 6] = -4
            data[:, 7] = 0.1
            data[:, 8] = -3.9
            np.savetxt(path, data)
            self.assertEqual(validation.read_thermal(path).shape, (500, 8))
            data[0, 0] = 10
            np.savetxt(path, data)
            with self.assertRaises(ValueError):
                validation.read_thermal(path)


if __name__ == "__main__":
    unittest.main()
