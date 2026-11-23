"""Physical geometry regressions for disconnected SMILES fragments."""
import sys
import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pipeline as p
from structure_fragments import interfragment_contacts
from export_counterion_versions import make_versions


class FragmentGeometryTests(unittest.TestCase):
    def build(self, smiles, charge=0, **settings):
        return p._build_3d_artifacts(
            {"id": "salt-test", "smiles": smiles, "charge": charge, "multiplicity": 1},
            {"conformers": 2, "embedding_threads": 1, **settings},
        )

    def test_current_salts_preserve_graph_and_clearance(self):
        for record in p.read_molecules(p.SCRIPT_DIR / "molecules.csv"):
            expected = Chem.MolFromSmiles(record["smiles"])
            if len(Chem.GetMolFrags(expected)) == 1:
                continue
            with self.subTest(record=record["id"]):
                xyz, sdf, connectivity, meta = p._build_3d_artifacts(record, {"conformers": 2})
                actual = Chem.MolFromMolBlock(sdf.split("$$$$")[0], removeHs=False)
                self.assertIsNotNone(actual)
                # RDKit assigns an octahedral tag from 3D even for six
                # indistinguishable F ligands. It is not molecular chirality.
                for atom in actual.GetAtoms():
                    if atom.GetSymbol() == "P" and atom.GetDegree() == 6:
                        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                self.assertEqual(Chem.MolToSmiles(Chem.RemoveHs(actual)), Chem.MolToSmiles(expected))
                self.assertGreaterEqual(interfragment_contacts(actual)["minimum_interfragment_vdw_gap_angstrom"], 0.499)
                self.assertEqual(int(xyz.splitlines()[0]), len(connectivity.splitlines()))
                self.assertEqual(meta["fragment_count"], 2)
                self.assertIn("MMFF94s", meta["preoptimization_force_field"])

    def test_fragment_order_multiple_ions_and_determinism(self):
        smiles = "[Cl-].C[N+](C)(C)CC[N+](C)(C)C.[Cl-]"
        a = self.build(smiles, fragment_vdw_gap_angstrom=1.0)
        b = self.build(smiles, fragment_vdw_gap_angstrom=1.0)
        self.assertEqual(a, b)
        self.assertEqual(a[3]["fragment_count"], 3)
        self.assertGreaterEqual(a[3]["minimum_interfragment_vdw_gap_angstrom"], 1.0)

    def test_pf6_geometry_is_octahedral(self):
        _, sdf, _, meta = self.build("C[N+](C)(C)C.F[P-](F)(F)(F)(F)F")
        molecule = Chem.MolFromMolBlock(sdf.split("$$$$")[0], removeHs=False)
        coords = np.array(molecule.GetConformer().GetPositions())
        phosphorus = next(a for a in molecule.GetAtoms() if a.GetSymbol() == "P")
        vectors = np.array([coords[a.GetIdx()] - coords[phosphorus.GetIdx()] for a in phosphorus.GetNeighbors()])
        np.testing.assert_allclose(np.linalg.norm(vectors, axis=1), 1.60, atol=0.001)
        dot_products = (vectors / 1.60) @ (vectors / 1.60).T
        self.assertEqual(sum(np.isclose(dot_products[np.triu_indices(6, 1)], -1, atol=0.001)), 3)
        self.assertIn("ideal-octahedral-PF6", meta["preoptimization_force_field"])

    def test_reject_charge_mismatch_and_invalid_clearance(self):
        with self.assertRaisesRegex(p.PipelineError, "formal charge"):
            self.build("C[N+](C)(C)C", charge=0)
        for gap in (-1, float("nan")):
            with self.assertRaisesRegex(p.PipelineError, "fragment_vdw_gap"):
                self.build("C[N+](C)(C)C.[Cl-]", fragment_vdw_gap_angstrom=gap)

    def test_contact_checker_detects_overlapping_fragments(self):
        molecule = Chem.MolFromSmiles("[Na+].[Cl-]")
        molecule.AddConformer(Chem.Conformer(2))
        contacts = interfragment_contacts(molecule)
        self.assertEqual(contacts["minimum_interfragment_distance_angstrom"], 0)
        self.assertLess(contacts["minimum_interfragment_vdw_gap_angstrom"], 0)

    def test_csv_versions_preserve_inner_salts_and_update_charge(self):
        with tempfile.TemporaryDirectory() as directory:
            full, stripped = make_versions(p.SCRIPT_DIR / "molecules.csv", Path(directory))
            rows = p.read_molecules(stripped)
            original = p.read_molecules(full)
            self.assertEqual(len(rows), 11)
            self.assertEqual(len(original), 11)
            changed = {"Cy746", "IR780", "Cy997", "methylene blue", "nile blue"}
            for before, after in zip(original, rows):
                self.assertEqual(after["charge"], 1 if after["source_id"] in changed else 0)
                mol = Chem.MolFromSmiles(after["smiles"])
                self.assertEqual(len(Chem.GetMolFrags(mol)), 1)
                if after["source_id"] not in changed:
                    self.assertEqual(before["smiles"], after["smiles"])
                self.assertEqual(after["charge"], Chem.GetFormalCharge(mol))

    def test_csv_export_refuses_unrecognized_mixtures(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "mixture.csv"
            with source.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["id", "smiles"])
                writer.writerow(["mixture", "CCO.O"])
            with self.assertRaisesRegex(ValueError, "review fragments manually"):
                make_versions(source, Path(directory) / "output")


if __name__ == "__main__":
    unittest.main()
