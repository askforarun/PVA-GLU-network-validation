import hashlib
import tempfile
import unittest
from pathlib import Path

from run_energy_equivalence import (
    make_rerun_mdp,
    parse_lammps_potential,
    parse_xvg_energy_terms,
)


class MakeRerunMdpTests(unittest.TestCase):
    def test_bundled_mdp_is_pinned_to_simulation_input(self):
        mdp = Path(__file__).with_name("minimize_21step_gromacs.mdp")
        self.assertEqual(
            hashlib.sha256(mdp.read_bytes()).hexdigest(),
            "99ffe0f3b34e30d7a58db7369100499b59f07e9de1bb6c965478c4c7e3bf5169",
        )

    def test_preserves_simulation_physics_and_overrides_run_controls(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "simulation.mdp"
            output = root / "rerun.mdp"
            source.write_text(
                "integrator = steep\n"
                "nsteps = 10000\n"
                "emtol = 1000\n"
                "emstep = 0.0001\n"
                "coulombtype = PME\n"
                "rcoulomb = 1.0\n"
                "vdwtype = Cut-off\n"
                "rvdw = 1.0\n"
                "DispCorr = EnerPres\n"
                "nstenergy = 100\n"
            )

            digest = make_rerun_mdp(source, output)
            result = output.read_text()

            self.assertEqual(len(digest), 64)
            self.assertIn("coulombtype = PME", result)
            self.assertIn("DispCorr = EnerPres", result)
            self.assertIn("integrator = md", result)
            self.assertIn("nsteps = 1", result)
            self.assertIn("nstenergy = 1", result)
            self.assertNotIn("emtol", result)
            self.assertNotIn("emstep", result)


class EnergyTermParsingTests(unittest.TestCase):
    def test_lammps_terms_include_pair_and_molecular_closure_terms(self):
        log = (
            "Step E_bond E_angle E_dihed E_impro E_vdwl E_coul E_long "
            "E_tail E_pair E_mol PotEng\n"
            "0 1 2 3 0 -4 5 -6 -0.5 -5 6 1\n"
        )
        terms = parse_lammps_potential(log)
        self.assertEqual(terms["E_pair"], -5.0)
        self.assertEqual(terms["E_mol"], 6.0)
        self.assertEqual(terms["PotEng"], 1.0)

    def test_gromacs_xvg_terms_are_read_by_legend(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "terms.xvg"
            path.write_text(
                '@ s0 legend "Bond"\n'
                '@ s1 legend "Potential"\n'
                "0.0 12.5 -3.25\n"
            )
            self.assertEqual(
                parse_xvg_energy_terms(path),
                {"Bond": 12.5, "Potential": -3.25},
            )


if __name__ == "__main__":
    unittest.main()
