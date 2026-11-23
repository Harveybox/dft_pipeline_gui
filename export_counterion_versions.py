"""Export full-salt and counterion-free CSVs without neutralizing chromophores."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def make_versions(source: Path, output_dir: Path) -> tuple[Path, Path]:
    with source.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    if not {"id", "smiles"}.issubset(fields):
        raise ValueError("CSV requires id and smiles")
    for name in ("charge", "multiplicity", "formula", "structure_note"):
        if name not in fields:
            fields.append(name)
    known = {Chem.MolToSmiles(Chem.MolFromSmiles(smi))
             for smi in ("[Cl-]", "[Br-]", "[I-]", "F[P-](F)(F)(F)(F)F", "[B-](F)(F)(F)F")}
    full_rows, stripped_rows = [], []
    for row in rows:
        molecule = Chem.MolFromSmiles(row["smiles"])
        if molecule is None:
            raise ValueError(f"Invalid SMILES: {row['id']}")
        charge = Chem.GetFormalCharge(molecule)
        if row.get("charge", "") and int(row["charge"]) != charge:
            raise ValueError(f"CSV/SMILES charge mismatch: {row['id']}")
        full = dict(row, charge=charge, formula=rdMolDescriptors.CalcMolFormula(molecule),
                    multiplicity=row.get("multiplicity") or "1")
        fragments = Chem.GetMolFrags(molecule, asMols=True)
        retained, removed = [], []
        for fragment in fragments:
            smi = Chem.MolToSmiles(fragment, isomericSmiles=True)
            (removed if smi in known else retained).append(smi)
        # This utility deliberately fails on ambiguous mixtures. Never infer
        # the chromophore by size or remove charges from an inner salt.
        if len(retained) != 1:
            raise ValueError(f"Expected exactly one chromophore for {row['id']}; review fragments manually")
        stripped = dict(full)
        chromophore = Chem.MolFromSmiles(retained[0])
        stripped.update(smiles=retained[0], charge=Chem.GetFormalCharge(chromophore),
                        formula=rdMolDescriptors.CalcMolFormula(chromophore))
        note = row.get("structure_note") or ""
        if removed:
            for old, new in (("保留PF6负离子", "不含PF6对离子"),
                             ("保留I负离子", "不含I对离子"),
                             ("保留BF4负离子", "不含BF4对离子"),
                             ("保留Cl负离子", "不含Cl对离子"),
                             ("保留Cl", "不含Cl对离子")):
                note = note.replace(old, new)
        stripped["structure_note"] = note.rstrip("。；") + (
            "；本文件采用去对离子模型：已移除 " + "; ".join(removed)
            + f"；以本行电荷/分子式为准，charge={stripped['charge']}；未做中和或改变质子化。"
            if removed else "；本分子无独立对离子，保留原有电荷分布及质子化形式。"
        )
        for entry in (full, stripped):
            mol = Chem.AddHs(Chem.MolFromSmiles(entry["smiles"]))
            electrons = sum(a.GetAtomicNum() for a in mol.GetAtoms()) - int(entry["charge"])
            if (electrons - (int(entry["multiplicity"]) - 1)) % 2:
                raise ValueError(f"Electron count/multiplicity mismatch: {row['id']}")
        full_rows.append(full)
        stripped_rows.append(stripped)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = (output_dir / "molecules_with_counterions.csv", output_dir / "molecules_without_counterions.csv")
    for path, entries in zip(paths, (full_rows, stripped_rows)):
        if path.resolve() == source.resolve():
            raise ValueError("Output must not overwrite source CSV")
        with path.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(entries)
    return paths


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).with_name("molecules.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    for path in make_versions(args.source, args.output_dir):
        print(path.resolve())
