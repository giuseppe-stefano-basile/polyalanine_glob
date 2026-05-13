#!/usr/bin/env python3
"""Validate the capped ALA15 starting helix geometry without external packages."""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path


MASSES = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--max-r", type=float, default=14.5)
    parser.add_argument("--report", required=True)
    return parser.parse_args()


def infer_element(name: str, element: str) -> str:
    element = element.strip().upper()
    if element:
        return element
    letters = "".join(ch for ch in name if ch.isalpha())
    return letters[0].upper()


def read_atoms(path: Path) -> list[dict]:
    atoms: list[dict] = []
    for line in path.read_text().splitlines():
        if line[:6].strip() not in {"ATOM", "HETATM"}:
            continue
        name = line[12:16].strip()
        element = infer_element(name, line[76:78])
        if element not in MASSES:
            raise ValueError(f"Unsupported element {element!r} in {path}")
        atoms.append(
            {
                "name": name,
                "resname": line[17:20].strip(),
                "resid": int(line[22:26]),
                "element": element,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    if not atoms:
        raise ValueError(f"No atoms found in {path}")
    return atoms


def vsub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(a: tuple[float, float, float]) -> float:
    return math.sqrt(dot(a, a))


def scale(a: tuple[float, float, float], s: float) -> tuple[float, float, float]:
    return (a[0] * s, a[1] * s, a[2] * s)


def dihedral(p0, p1, p2, p3) -> float:
    b0 = vsub(p0, p1)
    b1 = vsub(p2, p1)
    b2 = vsub(p3, p2)
    b1n = scale(b1, 1.0 / norm(b1))
    v = vsub(b0, scale(b1n, dot(b0, b1n)))
    w = vsub(b2, scale(b1n, dot(b2, b1n)))
    x = dot(v, w)
    y = dot(cross(b1n, v), w)
    return math.degrees(math.atan2(y, x))


def circular_mean(values: list[float]) -> float:
    sx = sum(math.sin(math.radians(v)) for v in values)
    cx = sum(math.cos(math.radians(v)) for v in values)
    return math.degrees(math.atan2(sx, cx))


def main() -> None:
    args = parse_args()
    pdb = Path(args.pdb)
    atoms = read_atoms(pdb)

    total_mass = sum(MASSES[a["element"]] for a in atoms)
    com = tuple(sum(MASSES[a["element"]] * a[k] for a in atoms) / total_mass for k in ("x", "y", "z"))
    rmax = max(math.dist((a["x"], a["y"], a["z"]), com) for a in atoms)
    counts = defaultdict(int)
    for atom in atoms:
        counts[atom["element"]] += 1

    residues: dict[int, dict[str, tuple[float, float, float]]] = defaultdict(dict)
    resnames: dict[int, str] = {}
    for atom in atoms:
        residues[atom["resid"]][atom["name"]] = (atom["x"], atom["y"], atom["z"])
        resnames[atom["resid"]] = atom["resname"]

    ala_resids = [resid for resid, resname in sorted(resnames.items()) if resname == "ALA"]
    phis: list[float] = []
    psis: list[float] = []
    for resid in ala_resids:
        prev_res = residues.get(resid - 1, {})
        this_res = residues[resid]
        next_res = residues.get(resid + 1, {})
        if {"N", "CA", "C"} <= set(this_res) and "C" in prev_res:
            phis.append(dihedral(prev_res["C"], this_res["N"], this_res["CA"], this_res["C"]))
        if {"N", "CA", "C"} <= set(this_res) and "N" in next_res:
            psis.append(dihedral(this_res["N"], this_res["CA"], this_res["C"], next_res["N"]))

    lines = [
        f"pdb={pdb}",
        f"atoms={len(atoms)}",
        "elements=" + " ".join(f"{elem}:{counts[elem]}" for elem in sorted(counts)),
        f"mass_com=({com[0]:.6f}, {com[1]:.6f}, {com[2]:.6f})",
        f"rmax_A={rmax:.6f}",
        f"clearance_inside_R20_A={20.0 - rmax:.6f}",
        f"ala_residues={len(ala_resids)}",
        f"phi_mean_deg={circular_mean(phis):.3f}",
        f"psi_mean_deg={circular_mean(psis):.3f}",
    ]
    Path(args.report).write_text("\n".join(lines) + "\n")

    if len(ala_resids) != 15:
        raise SystemExit("Expected 15 ALA residues")
    if set(counts) != {"C", "H", "N", "O"}:
        raise SystemExit("Unexpected element set")
    if rmax > args.max_r:
        raise SystemExit(f"Solute rmax {rmax:.3f} A exceeds limit {args.max_r:.3f} A")


if __name__ == "__main__":
    main()
