"""Parse the hexagonal 8x8 DFPT mesh archived by Lin et al."""
import re
from math import isfinite, sqrt

_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
_POINT = re.compile(r"q\s*=\s*\(\s*(" + _NUMBER + r")\s+(" + _NUMBER
                    + r")\s+(" + _NUMBER + r")\s*\)")
_FREQUENCY = re.compile(r"freq\s*\(\s*(\d+)\s*\)\s*=\s*(" + _NUMBER + r")\s*\[THz\]")


def _mesh_point(point):
    x, y, z = map(float, point)
    coords = (8*x, 8*(-x/2 + sqrt(3)*y/2))
    if not all(isfinite(v) for v in (*coords, z)):
        raise ValueError("nonfinite wavevector")
    rounded = tuple(round(v) for v in coords)
    if abs(z) > 1e-8 or any(abs(a-b) > 1e-6 for a, b in zip(coords, rounded)):
        raise ValueError("wavevector outside the 8x8x1 mesh")
    return tuple(v % 8 for v in rounded)


def parse_star(text):
    """Expand one QE dynamical-matrix star using its listed Cartesian q points."""
    parts = text.split("Diagonalizing the dynamical matrix")
    if len(parts) != 2:
        raise ValueError("expected one diagonalization section")
    raw, diagonal = parts
    points = [_mesh_point(p) for p in _POINT.findall(raw)]
    representative = [_mesh_point(p) for p in _POINT.findall(diagonal)]
    if not points or len(set(points)) != len(points):
        raise ValueError("empty or duplicate wavevector star")
    if len(representative) != 1 or representative[0] not in points:
        raise ValueError("unexpected representative wavevector")
    matches = _FREQUENCY.findall(diagonal)
    if [int(i) for i, _ in matches] != list(range(1, 10)):
        raise ValueError("expected nine ordered phonon branches")
    values = tuple(float(v) for _, v in matches)
    if not all(isfinite(v) for v in values):
        raise ValueError("nonfinite frequency")
    return dict.fromkeys(points, values)


def gamma_zero_mesh(mesh):
    """Replace only the three Gamma translation modes with their zero limit."""
    gamma = mesh.get((0, 0), ())
    if len(gamma) != 9 or any(abs(v) > .25 for v in gamma[:3]):
        raise ValueError("unexpected Gamma acoustic modes")
    if any(len(row) != 9 or not all(isfinite(v) for v in row)
           for row in mesh.values()):
        raise ValueError("invalid phonon branches")
    result = dict(mesh)
    result[(0, 0)] = (0, 0, 0) + tuple(gamma[3:])
    if any(v < 0 for row in result.values() for v in row):
        raise ValueError("negative nontranslation mode")
    return result
