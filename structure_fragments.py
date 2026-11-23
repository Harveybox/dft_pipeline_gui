"""Generate disconnected SMILES fragments and pack them without atom clashes.

Packing supplies a reproducible initial geometry, not an equilibrium ion pair.
No interfragment force-field energy is used to rank these placements.
"""

from __future__ import annotations

import hashlib
import itertools
import math
from typing import Any


def interfragment_contacts(molecule, conf_id: int = -1) -> dict[str, float | None]:
    """Measure the closest distance and smallest van der Waals surface gap."""
    import numpy as np
    from rdkit import Chem

    fragments = Chem.GetMolFrags(molecule)
    coordinates = np.asarray(molecule.GetConformer(conf_id).GetPositions())
    if not np.isfinite(coordinates).all():
        raise ValueError("Non-finite coordinates in generated structure")
    radii = np.array([Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum())
                      for a in molecule.GetAtoms()])
    distance, gap = math.inf, math.inf
    for left, right in itertools.combinations(fragments, 2):
        a, b = list(left), list(right)
        distances = np.linalg.norm(coordinates[a, None, :] - coordinates[b][None, :, :], axis=2)
        distance = min(distance, float(distances.min()))
        gap = min(gap, float((distances - radii[a, None] - radii[b][None, :]).min()))
    return {
        "minimum_interfragment_distance_angstrom": distance if math.isfinite(distance) else None,
        "minimum_interfragment_vdw_gap_angstrom": gap if math.isfinite(gap) else None,
    }


def _ideal_counterion(fragment):
    """Rigid PF6-/BF4- templates avoid unreliable hypervalent UFF typing."""
    import numpy as np

    atoms = list(fragment.GetAtoms())
    if sum(a.GetFormalCharge() for a in atoms) != -1:
        return None
    for symbol, count, length in (("P", 6, 1.60), ("B", 4, 1.40)):
        centers = [a for a in atoms if a.GetSymbol() == symbol]
        if len(centers) != 1 or len(atoms) != count + 1:
            continue
        center = centers[0]
        neighbors = list(center.GetNeighbors())
        if (len(neighbors) != count or any(a.GetSymbol() != "F" or a.GetDegree() != 1 for a in neighbors)
                or any(b.GetBondTypeAsDouble() != 1 for b in fragment.GetBonds())):
            continue
        vectors = ([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
                   if count == 6 else [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)])
        coords = np.zeros((len(atoms), 3))
        for atom, vector in zip(neighbors, vectors):
            direction = np.array(vector, dtype=float)
            coords[atom.GetIdx()] = length * direction / np.linalg.norm(direction)
        return coords, "ideal-octahedral-PF6" if count == 6 else "ideal-tetrahedral-BF4"
    return None


def build_fragment_conformer(molecule, settings: dict[str, Any], seed: int) -> dict[str, Any]:
    """Optimize fragments independently, preserving atom order, and combine them.

    Every cross-fragment atom pair must have at least the requested surface gap.
    Templates are only initial geometries; Gaussian may subsequently relax them.
    """
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem

    gap = float(settings.get("fragment_vdw_gap_angstrom", 0.5))
    if not math.isfinite(gap) or gap < 0:
        raise ValueError("fragment_vdw_gap_angstrom must be finite and non-negative")
    mappings: list[tuple[int, ...]] = []
    fragments = Chem.GetMolFrags(molecule, asMols=True, fragsMolAtomMapping=mappings)
    conformer_count = max(1, int(settings.get("conformers", 8)))
    threads = int(settings.get("embedding_threads", 1))
    pieces, details = [], []
    for index, (fragment, mapping) in enumerate(zip(fragments, mappings)):
        ideal = _ideal_counterion(fragment)
        energy, status, generated = 0.0, 0, 1
        if fragment.GetNumAtoms() == 1:
            coords = np.zeros((1, 3))
            field = "single-atom"
        elif ideal is not None:
            coords, field = ideal
        else:
            params = AllChem.ETKDGv3()
            params.randomSeed = (int(hashlib.sha256(f"{seed}:fragment:{index}".encode()).hexdigest()[:8], 16)
                                 & 0x7FFFFFFF) or 1
            params.numThreads = threads
            params.useSmallRingTorsions = True
            ids = list(AllChem.EmbedMultipleConfs(fragment, numConfs=conformer_count, params=params))
            if not ids:
                raise ValueError(f"ETKDGv3 failed for fragment {index + 1}")
            if AllChem.MMFFHasAllMoleculeParams(fragment):
                results = AllChem.MMFFOptimizeMoleculeConfs(fragment, numThreads=threads, mmffVariant="MMFF94s")
                field = "MMFF94s"
            elif AllChem.UFFHasAllMoleculeParams(fragment):
                results = AllChem.UFFOptimizeMoleculeConfs(fragment, numThreads=threads)
                field = "UFF"
            else:
                raise ValueError(f"No MMFF94s/UFF parameters for fragment {index + 1}")
            finite = [i for i, (s, e) in enumerate(results) if s in (0, 1) and math.isfinite(e)]
            converged = [i for i in finite if results[i][0] == 0]
            if not finite:
                raise ValueError(f"No finite force-field result for fragment {index + 1}")
            best = min(converged or finite, key=lambda i: results[i][1])
            status, energy = results[best]
            coords = np.array(fragment.GetConformer(ids[best]).GetPositions())
            generated = len(ids)
        coords = coords - coords.mean(axis=0)
        if not np.isfinite(coords).all():
            raise ValueError(f"Non-finite coordinates for fragment {index + 1}")
        radii = np.array([Chem.GetPeriodicTable().GetRvdw(a.GetAtomicNum()) for a in fragment.GetAtoms()])
        pieces.append((coords, radii, mapping))
        details.append({
            "atom_indices_1based": [i + 1 for i in mapping],
            "formal_charge": Chem.GetFormalCharge(fragment),
            "method": field, "conformers_generated": generated,
            "force_field_converged": status == 0 if field in {"MMFF94s", "UFF"} else None,
            "internal_energy_kcal_mol": float(energy) if field in {"MMFF94s", "UFF"} else None,
        })

    # Keep the largest heavy-atom fragment at the origin. Place the others on
    # 26 deterministic rays. The outer root of every pair's exclusion sphere
    # gives a provably collision-free translation; choose the shortest ray.
    order = sorted(range(len(fragments)), key=lambda i: fragments[i].GetNumHeavyAtoms(), reverse=True)
    directions = [np.array(v, dtype=float) / np.linalg.norm(v)
                  for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
    placed_coords, placed_radii = None, None
    final = np.empty((molecule.GetNumAtoms(), 3))
    for index in order:
        coords, radii, mapping = pieces[index]
        if placed_coords is not None:
            relative = coords[None, :, :] - placed_coords[:, None, :]
            required = placed_radii[:, None] + radii[None, :] + gap
            candidates = []
            for direction in directions:
                projection = relative @ direction
                perpendicular_sq = np.maximum(0, (relative * relative).sum(axis=2) - projection ** 2)
                discriminant = required ** 2 - perpendicular_sq
                roots = np.where(discriminant >= 0,
                                 -projection + np.sqrt(np.maximum(0, discriminant)), -np.inf)
                distance = max(0.0, float(roots.max())) + 1e-5
                candidates.append((distance, direction))
            distance, direction = min(candidates, key=lambda item: item[0])
            coords = coords + distance * direction
        final[list(mapping)] = coords
        placed_coords = coords if placed_coords is None else np.concatenate((placed_coords, coords))
        placed_radii = radii if placed_radii is None else np.concatenate((placed_radii, radii))

    conformer = Chem.Conformer(molecule.GetNumAtoms())
    conformer.Set3D(True)
    for index, point in enumerate(final):
        conformer.SetAtomPosition(index, point)
    molecule.RemoveAllConformers()
    molecule.AddConformer(conformer, assignId=True)
    contacts = interfragment_contacts(molecule)
    measured = contacts["minimum_interfragment_vdw_gap_angstrom"]
    if measured is not None and measured < gap - 1e-6:
        raise ValueError(f"Fragment packing failed clearance check: {measured:.6f} < {gap:.6f} angstrom")
    return {
        "fragment_count": len(fragments), "fragments": details,
        "fragment_placement": "independent-conformers+vdw-clearance-packing",
        "fragment_vdw_gap_angstrom": gap, **contacts,
        "conformers_generated": max(d["conformers_generated"] for d in details),
        "preoptimization_force_field": "fragment-wise: " + " + ".join(d["method"] for d in details),
        "preoptimization_energy_kcal_mol": sum(d["internal_energy_kcal_mol"] or 0 for d in details),
        "preoptimization_energy_scope": "sum-of-fragment-internal-energies; excludes-ion-pair-interactions",
        "placement_is_equilibrium_ion_pair": False,
    }
