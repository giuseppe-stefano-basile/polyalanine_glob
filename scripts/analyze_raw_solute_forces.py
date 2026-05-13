#!/usr/bin/env python3
"""Summarize raw MACE solute forces from NPBC/PBC chunk dumps."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", required=True)
    parser.add_argument("--out", default=None)
    return parser.parse_args()


def iter_dump_frames(paths: list[Path]):
    for path in paths:
        with path.open() as f:
            while True:
                line = f.readline()
                if not line:
                    break
                if not line.startswith("ITEM: TIMESTEP"):
                    continue
                step = int(f.readline().strip())
                f.readline()
                natoms = int(f.readline().strip())
                f.readline()
                f.readline(); f.readline(); f.readline()
                header = f.readline().split()[2:]
                cols = {name: i for i, name in enumerate(header)}
                rows = []
                for _ in range(natoms):
                    parts = f.readline().split()
                    if int(parts[cols["mol"]]) == 1:
                        fx = float(parts[cols["f_raw[1]"]])
                        fy = float(parts[cols["f_raw[2]"]])
                        fz = float(parts[cols["f_raw[3]"]])
                        rows.append((fx, fy, fz))
                yield path, step, rows


def summarize_mode(root: Path, mode: str) -> list[dict]:
    paths = sorted((root / "runs" / mode / "chunks").glob("chunk_*/*_raw_forces.dump"))
    rows = []
    for path, step, forces in iter_dump_frames(paths):
        if not forces:
            continue
        net = [sum(f[i] for f in forces) for i in range(3)]
        sq = sum(fx * fx + fy * fy + fz * fz for fx, fy, fz in forces)
        rows.append(
            {
                "mode": mode,
                "dump": str(path),
                "step": step,
                "n_solute_atoms": len(forces),
                "rms_force_eV_A": math.sqrt(sq / len(forces)),
                "net_fx_eV_A": net[0],
                "net_fy_eV_A": net[1],
                "net_fz_eV_A": net[2],
                "net_fnorm_eV_A": math.sqrt(sum(v * v for v in net)),
            }
        )
    return rows


def main() -> None:
    args = parse_args()
    root = Path(args.repo_root).resolve()
    out = Path(args.out) if args.out else root / "analysis" / "raw_solute_force_summary.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = summarize_mode(root, "npbc") + summarize_mode(root, "pbc")
    fieldnames = [
        "mode",
        "dump",
        "step",
        "n_solute_atoms",
        "rms_force_eV_A",
        "net_fx_eV_A",
        "net_fy_eV_A",
        "net_fz_eV_A",
        "net_fnorm_eV_A",
    ]
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {out} ({len(rows)} frames)")


if __name__ == "__main__":
    main()
