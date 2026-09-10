import math
import argparse


def build_triangular_lattice(nx, ny, a):
    """
    Build atom coordinates and connectivity for a triangular lattice.

    Parameters
    ----------
    nx : int
        Number of atoms per row.
    ny : int
        Number of rows.
    a : float
        Lattice spacing in x-direction for same-row neighbors.

    Returns
    -------
    atoms : list of tuples
        [(atom_id, x, y, z), ...]
    """
    dy = math.sqrt(3.0) * 0.5 * a

    # Map (row, col) -> atom_id
    idx = {}
    atoms = []
    atom_id = 1

    # Coordinates: even rows at x = start + c*a, odd rows shifted by +a/2
    # Use centered coordinates so the system is centered around (0,0).
    x_min = -0.5 * ((nx - 1) * a + 0.5 * a)
    y_min = -0.5 * ((ny - 1) * dy)

    for r in range(ny):
        row_shift = 0.5 * a if (r % 2 == 1) else 0.0
        y = y_min + r * dy
        for c in range(nx):
            x = x_min + row_shift + c * a
            idx[(r, c)] = atom_id
            atoms.append((atom_id, x, y, 0.0))
            atom_id += 1
    return atoms


def write_lammps_data(
    filename,
    atoms,
    nx,
    ny,
    a,
    mass=0.00785398,
    atom_type=1,
    zlo=-0.5,
    zhi=0.5,
    # Extra atom columns to mimic your format:
    # id type x y z 1 0.10000000 1.00000000 0.0 0.0 0.0 0.0
    atom_extra=(0.10000000, 1.00000000, 0.0, 0.0, 0.0, 0.0),
):
    xs = [a_[1] for a_ in atoms]
    ys = [a_[2] for a_ in atoms]

    # Add half-spacing padding like your sample bounds style
    dx = math.sqrt(3.0) * 0.25 * a
    dy = 2 * dx
    xlo = min(xs) - 0.5 * dx
    xhi = max(xs) + 0.5 * dx
    ylo = min(ys) - 0.5 * dy
    yhi = max(ys) + 0.5 * dy

    with open(filename, "w") as f:
        f.write("LAMMPS data file for triangular dipole spring network\n\n")
        f.write(f"{len(atoms)} atoms\n")
        f.write("0 angles\n")
        f.write("0 dihedrals\n")
        f.write("0 impropers\n\n")

        f.write("1 atom types\n")

        f.write(f"{xlo:.8f} {xhi:.8f} xlo xhi\n")
        f.write(f"{ylo:.8f} {yhi:.8f} ylo yhi\n")
        f.write(f"{zlo:.8f} {zhi:.8f} zlo zhi\n\n")

        f.write("Masses\n\n")
        f.write(f"{atom_type} {mass:.8f}\n\n")

        f.write("Atoms\n\n")
        for atom_id, x, y, z in atoms:
            e = atom_extra
            f.write(
                f"{atom_id} {atom_type} "
                f"{x:.8f} {y:.8f} {z:.8f} "
                f"{e[0]:.8f} {e[1]:.8f} "
                f"{e[2]:.1f} {e[3]:.1f} {e[4]:.1f} {e[5]:.1f}\n"
            )


def main():
    parser = argparse.ArgumentParser(
        description="Generate triangular lattice LAMMPS data file."
    )
    parser.add_argument("--nx", type=int, default=10, help="atoms per row")
    parser.add_argument("--ny", type=int, default=10, help="number of rows")
    parser.add_argument("--a", type=float, default=1.0, help="length of one relaxed bond")
    parser.add_argument("--mass", type=float, default=0.00785398, help="atom mass")
    parser.add_argument("--out", type=str, default="triangular_network.data", help="output file")
    parser.add_argument("--zlo", type=float, default=-0.5, help="z lower bound")
    parser.add_argument("--zhi", type=float, default=0.5, help="z upper bound")
    args = parser.parse_args()

    if args.nx < 2 or args.ny < 2:
        raise ValueError("nx and ny must both be >= 2")

    atoms = build_triangular_lattice(args.nx, args.ny, args.a)
    write_lammps_data(
        filename=args.out,
        atoms=atoms,
        nx=args.nx,
        ny=args.ny,
        a=args.a,
        mass=args.mass,
        zlo=args.zlo,
        zhi=args.zhi,
    )

    print(f"Wrote {args.out}")
    print(f"Atoms: {len(atoms)}")


if __name__ == "__main__":
    main()


