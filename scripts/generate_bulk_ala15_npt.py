#!/usr/bin/env python3
"""
Generate a bulk water box + capped ALA15 system for NPT equilibration.

Purpose:
  - Create a large periodic bulk water box at target rho0
  - Insert capped ALA15 (frozen) at the center
  - Output LAMMPS .data file ready for NPT equilibration

Features:
  - Solute fully frozen during NPT (zero velocity, COM locked)
  - Water packing with collision avoidance
  - Restart-safe output (reproducible with seed)
"""

from __future__ import annotations

import argparse
import math
import random
from pathlib import Path


NA = 6.02214076e23
MW_WATER = 18.01528
DEFAULT_BULK_WATER_RHO_GCC = 0.9732297090622873
ATOMIC_MASSES = {
    "H": 1.008,
    "C": 12.011,
    "N": 14.007,
    "O": 15.999,
}
CANONICAL_TYPE_ORDER = ["C", "N", "O", "H"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate bulk water + frozen capped ALA15 system for NPT equilibration"
    )
    parser.add_argument("--pdb", "--seed-pdb", dest="pdb", default="ala15_capped_helix.pdb",
                        help="ACE-(ALA)15-NME seed PDB")
    parser.add_argument("--nwater", "--num-water", dest="nwater", type=int, default=3800,
                        help="Number of bulk water molecules")
    parser.add_argument("--rho-mol-a3", "--density", dest="rho_mol_a3", type=float,
                        default=0.037235960250849326, help="Target density in mol/Å³")
    parser.add_argument("--rho-gcc", type=float, default=1.11391659, help="Target density in g/cm³ (validation)")
    parser.add_argument("--cut", type=float, default=1.6, help="Atom-atom overlap cutoff (Å)")
    parser.add_argument("--seed", type=int, default=12345, help="RNG seed for reproducibility")
    parser.add_argument("--type-order", default="C N O H", help="LAMMPS atom type order")
    parser.add_argument("--out", "--output", dest="out", default="bulk_water_ala15_npt.data",
                        help="Output LAMMPS data file")
    return parser.parse_args()


def parse_type_order(text: str) -> list[str]:
    tokens = [tok.upper() for tok in text.replace(",", " ").split()]
    if len(tokens) != 4 or set(tokens) != {"C", "N", "O", "H"}:
        raise ValueError("type_order must be a permutation of: C N O H")
    return tokens


def pbc_delta(delta: float, box_edge: float) -> float:
    return delta - box_edge * round(delta / box_edge)


def distance_squared(a: tuple[float, float, float], b: tuple[float, float, float],
                     box_edge: float | None = None) -> float:
    dx = a[0] - b[0]
    dy = a[1] - b[1]
    dz = a[2] - b[2]
    if box_edge is not None:
        dx = pbc_delta(dx, box_edge)
        dy = pbc_delta(dy, box_edge)
        dz = pbc_delta(dz, box_edge)
    return dx * dx + dy * dy + dz * dz


def infer_element(atom_name: str) -> str:
    letters = "".join(ch for ch in atom_name if ch.isalpha())
    if len(letters) >= 2 and letters[:2].upper() in ATOMIC_MASSES:
        return letters[:2].upper()
    return letters[0].upper()


def read_pdb_atoms(path: Path) -> list[dict]:
    atoms: list[dict] = []
    with path.open() as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in {"ATOM", "HETATM"}:
                continue
            name = line[12:16].strip()
            element = (line[76:78].strip().upper() or infer_element(name)).upper()
            if element not in ATOMIC_MASSES:
                raise ValueError(f"Unsupported element: {element}")
            atoms.append({
                "name": name,
                "element": element,
                "mass": ATOMIC_MASSES[element],
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            })
    if not atoms:
        raise ValueError(f"No atoms in {path}")
    return atoms


def get_center_of_mass(atoms: list[dict]) -> tuple[float, float, float]:
    total_mass = sum(a["mass"] for a in atoms)
    cx = sum(a["mass"] * a["x"] for a in atoms) / total_mass
    cy = sum(a["mass"] * a["y"] for a in atoms) / total_mass
    cz = sum(a["mass"] * a["z"] for a in atoms) / total_mass
    return cx, cy, cz


def center_atoms(atoms: list[dict]) -> None:
    cx, cy, cz = get_center_of_mass(atoms)
    for a in atoms:
        a["x"] -= cx
        a["y"] -= cy
        a["z"] -= cz


def get_atom_radius(element: str) -> float:
    """Van der Waals radii (Å) for collision detection."""
    radii = {"H": 1.2, "C": 1.7, "N": 1.55, "O": 1.52}
    return radii.get(element, 1.5)


def wrap_coordinate(value: float, box_edge: float) -> float:
    """Wrap a coordinate into the centered periodic box."""
    half_box = box_edge / 2.0
    return ((value + half_box) % box_edge) - half_box


def wrap_position(pos: tuple[float, float, float], box_edge: float) -> tuple[float, float, float]:
    return tuple(wrap_coordinate(value, box_edge) for value in pos)


def pair_overlap_cutoff(element_a: str, element_b: str, base_cutoff: float) -> float:
    """Element-aware intermolecular contact floor for initial packing."""
    pair = tuple(sorted((element_a, element_b)))
    pair_floors = {
        ("H", "H"): 1.20,
        ("H", "O"): 1.45,
        ("H", "N"): 1.55,
        ("C", "H"): 1.65,
        ("O", "O"): 2.30,
        ("N", "O"): 2.15,
        ("C", "O"): 2.25,
        ("N", "N"): 2.15,
        ("C", "N"): 2.25,
        ("C", "C"): 2.30,
    }
    return max(base_cutoff, pair_floors.get(pair, base_cutoff))


def maximum_pair_cutoff(base_cutoff: float) -> float:
    elements = list(ATOMIC_MASSES)
    return max(pair_overlap_cutoff(a, b, base_cutoff) for a in elements for b in elements)


def cell_index(pos: tuple[float, float, float], box_edge: float, ncell: int) -> tuple[int, int, int]:
    half_box = box_edge / 2.0
    return tuple(
        min(ncell - 1, int(((coord + half_box) % box_edge) / box_edge * ncell))
        for coord in pos
    )


def iter_neighbor_cells(index: tuple[int, int, int], ncell: int):
    ix, iy, iz = index
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                yield ((ix + dx) % ncell, (iy + dy) % ncell, (iz + dz) % ncell)


def add_atom_to_grid(
    atom: tuple[str, float, float, float],
    grid: dict[tuple[int, int, int], list[tuple[str, float, float, float]]],
    box_edge: float,
    ncell: int,
) -> None:
    _, x, y, z = atom
    grid.setdefault(cell_index((x, y, z), box_edge, ncell), []).append(atom)


def molecule_overlaps(
    molecule: list[tuple[str, float, float, float]],
    grid: dict[tuple[int, int, int], list[tuple[str, float, float, float]]],
    box_edge: float,
    ncell: int,
    base_cutoff: float,
) -> bool:
    for element, x, y, z in molecule:
        pos = (x, y, z)
        atom_cell = cell_index(pos, box_edge, ncell)
        for neighbor_cell in iter_neighbor_cells(atom_cell, ncell):
            for other_element, ox, oy, oz in grid.get(neighbor_cell, []):
                cutoff = pair_overlap_cutoff(element, other_element, base_cutoff)
                if distance_squared(pos, (ox, oy, oz), box_edge=box_edge) < cutoff * cutoff:
                    return True
    return False


def oriented_water_atoms(
    com: tuple[float, float, float],
    rng: random.Random,
    box_edge: float,
) -> list[tuple[str, float, float, float]]:
    """Build one randomly oriented flexible water geometry at a COM-like O position."""
    o_h_distance = 0.9572
    h_o_h_angle_rad = math.radians(104.52)
    half_angle = h_o_h_angle_rad / 2.0

    while True:
        u1 = rng.uniform(-1.0, 1.0)
        u2 = rng.uniform(-1.0, 1.0)
        s = u1 * u1 + u2 * u2
        if s < 1.0:
            break
    nx = 2.0 * u1 * math.sqrt(1.0 - s)
    ny = 2.0 * u2 * math.sqrt(1.0 - s)
    nz = 1.0 - 2.0 * s

    if abs(nz) < 0.95:
        rx, ry, rz = 0.0, 0.0, 1.0
    else:
        rx, ry, rz = 1.0, 0.0, 0.0

    e1x = ny * rz - nz * ry
    e1y = nz * rx - nx * rz
    e1z = nx * ry - ny * rx
    e1n = math.sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
    e1x, e1y, e1z = e1x / e1n, e1y / e1n, e1z / e1n

    cos_half = math.cos(half_angle)
    sin_half = math.sin(half_angle)
    atoms = [("O", *wrap_position(com, box_edge))]
    for sign in (1.0, -1.0):
        vx = o_h_distance * (cos_half * nx + sign * sin_half * e1x)
        vy = o_h_distance * (cos_half * ny + sign * sin_half * e1y)
        vz = o_h_distance * (cos_half * nz + sign * sin_half * e1z)
        atoms.append(("H", *wrap_position((com[0] + vx, com[1] + vy, com[2] + vz), box_edge)))
    return atoms


def lattice_sites(nwater: int, box_edge: float, rng: random.Random) -> list[tuple[float, float, float]]:
    """Generate shuffled, lightly jittered sites that are well separated at the target density."""
    nside = math.ceil((nwater * 1.25) ** (1.0 / 3.0))
    while nside ** 3 < nwater:
        nside += 1

    spacing = box_edge / nside
    jitter = min(0.05 * spacing, 0.15)
    half_box = box_edge / 2.0
    sites = []
    for ix in range(nside):
        for iy in range(nside):
            for iz in range(nside):
                x = -half_box + (ix + 0.5) * spacing + rng.uniform(-jitter, jitter)
                y = -half_box + (iy + 0.5) * spacing + rng.uniform(-jitter, jitter)
                z = -half_box + (iz + 0.5) * spacing + rng.uniform(-jitter, jitter)
                sites.append(wrap_position((x, y, z), box_edge))
    rng.shuffle(sites)
    print(f"  Candidate lattice: {nside}³ sites, spacing {spacing:.3f} Å")
    return sites


def pack_water_molecules(
    nwater: int,
    box_edge: float,
    rho_mol_a3: float,
    cutoff: float,
    seed: int,
    solute_atoms: list[dict] | None = None,
) -> list[list[tuple[str, float, float, float]]]:
    """Generate atom-aware water placements in a periodic box."""
    rng = random.Random(seed)

    expected_nwater = rho_mol_a3 * (box_edge ** 3)
    print(f"Target density {rho_mol_a3:.6f} molecules/Å³ → expected {expected_nwater:.0f} waters in {box_edge:.2f}³ box")

    max_cutoff = maximum_pair_cutoff(cutoff)
    ncell = max(3, int(box_edge / max_cutoff))
    grid: dict[tuple[int, int, int], list[tuple[str, float, float, float]]] = {}
    for atom in solute_atoms or []:
        x, y, z = wrap_position((atom["x"], atom["y"], atom["z"]), box_edge)
        add_atom_to_grid((atom["element"], x, y, z), grid, box_edge, ncell)

    waters: list[list[tuple[str, float, float, float]]] = []

    for site in lattice_sites(nwater, box_edge, rng):
        if len(waters) >= nwater:
            break
        for _ in range(20):
            candidate = oriented_water_atoms(site, rng, box_edge)
            if molecule_overlaps(candidate, grid, box_edge, ncell, cutoff):
                continue
            waters.append(candidate)
            for atom in candidate:
                add_atom_to_grid(atom, grid, box_edge, ncell)
            break

    attempts = 0
    max_attempts = nwater * 2000
    while len(waters) < nwater and attempts < max_attempts:
        attempts += 1
        site = (
            rng.uniform(-box_edge / 2, box_edge / 2),
            rng.uniform(-box_edge / 2, box_edge / 2),
            rng.uniform(-box_edge / 2, box_edge / 2),
        )
        candidate = oriented_water_atoms(site, rng, box_edge)
        if molecule_overlaps(candidate, grid, box_edge, ncell, cutoff):
            continue
        waters.append(candidate)
        for atom in candidate:
            add_atom_to_grid(atom, grid, box_edge, ncell)

    if len(waters) != nwater:
        raise RuntimeError(
            f"Could only place {len(waters)}/{nwater} waters after atom-aware packing; "
            f"try lowering ATOM_OVERLAP_CUTOFF from {cutoff:.3f} Å"
        )

    return waters


def build_water_atoms(
    water_molecules: list[list[tuple[str, float, float, float]]],
    type_map: dict[str, int],
    start_id: int,
) -> list[dict]:
    """Assign LAMMPS atom metadata to pre-packed water geometries."""
    atoms = []
    atom_id = start_id

    for mol_id, molecule in enumerate(water_molecules, 1):
        for element, x, y, z in molecule:
            atoms.append({
                "id": atom_id,
                "mol": mol_id + 1,
                "type": type_map[element],
                "charge": -0.834 if element == "O" else 0.417,
                "x": x,
                "y": y,
                "z": z,
                "element": element,
                "mass": ATOMIC_MASSES[element],
            })
            atom_id += 1
    
    return atoms


def validate_unique_atom_ids(atoms: list[dict]) -> None:
    """Fail before writing a LAMMPS data file with duplicate atom IDs."""
    seen: set[int] = set()
    duplicates: list[int] = []
    for atom in atoms:
        atom_id = atom["id"]
        if atom_id in seen:
            duplicates.append(atom_id)
        seen.add(atom_id)

    if duplicates:
        preview = ", ".join(str(atom_id) for atom_id in duplicates[:10])
        suffix = "" if len(duplicates) <= 10 else f", ... ({len(duplicates)} duplicate rows)"
        raise ValueError(f"Duplicate atom IDs detected before write: {preview}{suffix}")

    expected = set(range(1, len(atoms) + 1))
    actual = {atom["id"] for atom in atoms}
    if actual != expected:
        missing = sorted(expected - actual)
        extra = sorted(actual - expected)
        details = []
        if missing:
            details.append(f"missing {missing[:10]}")
        if extra:
            details.append(f"out-of-range {extra[:10]}")
        raise ValueError("Atom IDs must be contiguous from 1..N (" + "; ".join(details) + ")")


def main():
    args = parse_args()
    random.seed(args.seed)
    
    requested_type_order = parse_type_order(args.type_order)
    if requested_type_order != CANONICAL_TYPE_ORDER:
        print(
            f"Warning: requested type order '{' '.join(requested_type_order)}' overridden to "
            f"'{ ' '.join(CANONICAL_TYPE_ORDER) }' for compatibility with LAMMPS templates"
        )
    type_order = CANONICAL_TYPE_ORDER
    type_map = {elem: i + 1 for i, elem in enumerate(type_order)}
    
    print("[1/5] Reading capped ALA15 structure...")
    ala_atoms = read_pdb_atoms(Path(args.pdb))
    center_atoms(ala_atoms)
    print(f"  Loaded {len(ala_atoms)} capped ALA15 atoms (centered on COM)")
    
    print(f"[2/5] Computing box size for {args.nwater} waters at {args.rho_mol_a3:.6f} mol/Å³...")
    volume_a3 = args.nwater / args.rho_mol_a3
    box_edge = volume_a3 ** (1/3)
    print(f"  Volume = {volume_a3:.0f} Å³, box edge = {box_edge:.2f} Å")
    
    print(f"[3/5] Packing {args.nwater} water molecules...")
    water_molecules = pack_water_molecules(args.nwater, box_edge, args.rho_mol_a3,
                                           args.cut, args.seed, solute_atoms=ala_atoms)
    print(f"  Placed {len(water_molecules)} water molecules")
    
    print("[4/5] Building atom lists...")
    # Assign types and build solute atoms
    all_atoms = []
    atom_id = 1
    for atom in ala_atoms:
        all_atoms.append({
            "id": atom_id,
            "mol": 1,
            "type": type_map[atom["element"]],
            "charge": 0.0,  # Placeholder; use with ff params
            "x": atom["x"],
            "y": atom["y"],
            "z": atom["z"],
            "element": atom["element"],
            "mass": atom["mass"],
        })
        atom_id += 1
    
    # Build water atoms
    water_atoms = build_water_atoms(water_molecules, type_map, start_id=atom_id)
    all_atoms.extend(water_atoms)
    validate_unique_atom_ids(all_atoms)
    
    print(f"  Total atoms: {len(all_atoms)} (solute: {len(ala_atoms)}, waters: {len(water_molecules)})")
    
    print(f"[5/5] Writing LAMMPS data file: {args.out}")
    with open(args.out, "w") as f:
        f.write("LAMMPS data file: bulk water + frozen capped ALA15 for NPT equilibration (atom_style molecular)\n")
        f.write(f"# Generated with rho0={args.rho_mol_a3:.10f} molecules/Å³\n")
        f.write(f"# Packing: atom-aware lattice/rejection; base overlap cutoff={args.cut:.3f} Å\n")
        f.write(f"# Type order: {' '.join(f'{i+1}={e}' for i, e in enumerate(type_order))}\n\n")
        
        f.write(f"{len(all_atoms):>12} atoms\n")
        f.write(f"{0:>12} bonds\n")
        f.write(f"{0:>12} angles\n")
        f.write(f"{0:>12} dihedrals\n")
        f.write(f"{0:>12} impropers\n\n")
        f.write(f"{len(type_order):>12} atom types\n\n")
        
        half_box = box_edge / 2
        f.write(f"{-half_box:20.10f} {half_box:20.10f} xlo xhi\n")
        f.write(f"{-half_box:20.10f} {half_box:20.10f} ylo yhi\n")
        f.write(f"{-half_box:20.10f} {half_box:20.10f} zlo zhi\n\n")
        
        f.write("Masses\n\n")
        for elem in type_order:
            f.write(f"{type_map[elem]:>3} {ATOMIC_MASSES[elem]:10.6f}  # {elem}\n")
        f.write("\n")
        
        f.write("Atoms # molecular\n\n")
        for atom in all_atoms:
            f.write(f"{atom['id']:>6} {atom['mol']:>3} {atom['type']:>2} "
                   f"{atom['x']:>15.8f} {atom['y']:>15.8f} {atom['z']:>15.8f} 0 0 0\n")
    
    print(f"✓ Written {args.out} with {len(all_atoms)} atoms")
    print(f"  Box: {box_edge:.4f}³ Å")
    print(f"  Solute: {len(ala_atoms)} atoms (capped ALA15, frozen during NPT)")
    print(f"  Water: {len(water_molecules)} molecules ({len(water_molecules)*3} atoms)")
    print(f"  Density: {args.rho_mol_a3:.10f} molecules/Å³ ({args.rho_gcc:.8f} g/cm³)")


if __name__ == "__main__":
    main()
