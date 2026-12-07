"""Shared helpers for hand-built CSG GDML (derived from ucn/make_gdml.py's G / Chain classes).

Differences to make_gdml.py:
  * numbers are written with 12 significant digits (".12g"), not 6, so STEP values survive exactly;
  * genericPolycone, torus, general rotations (from 3x3 matrices);
  * every solid carries a frame transform F (4x4): solid frame -> part frame, so placements can be
    composed as  T_instance @ F  without hand-tracking offsets (the "solids are not centred on the part
    origin" gotcha of the enclosure work).
"""
import math
import numpy as np

FMT = ".12g"

def f(x):
    v = float(x)
    if abs(v) < 1e-12: v = 0.0
    return format(v, FMT)

# ------------------------------------------------------------------ rotations
def rot_to_gdml_angles(A, physvol=True):
    """GDML angles (deg) such that Geant4's GDML reader produces the ACTUAL (object) rotation A.
    G4GDMLReadDefine::GetRotationMatrix builds M = Rz(c) Ry(b) Rx(a) (rotateX, then rotateY, then rotateZ).
    Measured with Geant4 11.3.2 (extraction/README, rotation test):
      <physvol>                      : object rotation = M^-1  -> decompose M = A^T
      boolean second / multiUnionNode: object rotation = M     -> decompose M = A
    (a +30 deg 'y' angle tilts a boolean cutter's z axis towards +x, but a physvol's towards -x)."""
    M = np.asarray(A, float).T if physvol else np.asarray(A, float)
    # M = Rz(c) Ry(b) Rx(a)  ->  M[2,0] = -sin b
    sb = -M[2, 0]
    sb = max(-1.0, min(1.0, sb))
    b = math.asin(sb)
    if abs(math.cos(b)) > 1e-12:
        a = math.atan2(M[2, 1], M[2, 2])
        c = math.atan2(M[1, 0], M[0, 0])
    else:  # gimbal lock
        a = math.atan2(-M[1, 2], M[1, 1]); c = 0.0
    deg = [math.degrees(v) for v in (a, b, c)]
    return [0.0 if abs(v) < 1e-12 else v for v in deg]

def _R(axis, deg):
    t = math.radians(deg); c, s = math.cos(t), math.sin(t)
    if axis == "x": return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    if axis == "y": return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])

def angles_to_rot(a, b, c, physvol=True):
    """inverse of rot_to_gdml_angles (for self-tests)"""
    M = _R("z", c) @ _R("y", b) @ _R("x", a)
    return M.T if physvol else M

# rotation that maps the solid's local z axis onto a given unit direction d (part frame)
def rot_z_to(d):
    d = np.asarray(d, float); d = d / np.linalg.norm(d)
    z = np.array([0, 0, 1.0])
    if np.allclose(d, z): return np.eye(3)
    if np.allclose(d, -z): return np.diag([1.0, -1.0, -1.0])
    v = np.cross(z, d); s = np.linalg.norm(v); c = float(np.dot(z, d))
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K * ((1 - c) / s ** 2)

def T4(R=None, t=(0, 0, 0)):
    M = np.eye(4)
    if R is not None: M[:3, :3] = R
    M[:3, 3] = t
    return M

# ------------------------------------------------------------------ solids
class G:
    def __init__(self, prefix=""):
        self.solids = []; self.n = 0; self.prefix = prefix
    def name(self, base):
        self.n += 1; return f"{self.prefix}{base}_{self.n}"
    def add(self, xml): self.solids.append(xml)

    # primitives, centred on their own origin
    def box(self, base, dx, dy, dz):
        n = self.name(base)
        self.add(f'<box name="{n}" x="{f(dx)}" y="{f(dy)}" z="{f(dz)}" lunit="mm"/>'); return n
    def tube(self, base, r, dz, rmin=0):
        n = self.name(base)
        self.add(f'<tube name="{n}" rmin="{f(rmin)}" rmax="{f(r)}" z="{f(dz)}" startphi="0" deltaphi="360" aunit="deg" lunit="mm"/>')
        return n
    def torus(self, base, rtor, rmax, rmin=0):
        n = self.name(base)
        self.add(f'<torus name="{n}" rmin="{f(rmin)}" rmax="{f(rmax)}" rtor="{f(rtor)}" startphi="0" deltaphi="360" aunit="deg" lunit="mm"/>')
        return n
    def generic_polycone(self, base, rz):
        """rz: list of (r, z) points of a closed contour (G4GenericPolycone)."""
        n = self.name(base)
        s = f'<genericPolycone name="{n}" startphi="0" deltaphi="360" aunit="deg" lunit="mm">'
        for r, z in rz:
            s += f'<rzpoint r="{f(r)}" z="{f(z)}"/>'
        s += '</genericPolycone>'
        self.add(s); return n

    def _placement_xml(self, tag, pos, R, physvol=False):
        s = f'<position name="{tag}_p" x="{f(pos[0])}" y="{f(pos[1])}" z="{f(pos[2])}" unit="mm"/>'
        if R is not None and not np.allclose(R, np.eye(3), atol=1e-15):
            a = rot_to_gdml_angles(R, physvol)
            s += f'<rotation name="{tag}_r" x="{f(a[0])}" y="{f(a[1])}" z="{f(a[2])}" unit="deg"/>'
        return s

    def boolean(self, op, base, a, b, pos=(0, 0, 0), R=None):
        n = self.name(base)
        s = f'<{op} name="{n}"><first ref="{a}"/><second ref="{b}"/>'
        s += self._placement_xml(n, pos, R)
        s += f'</{op}>'
        self.add(s); return n

    def multiunion(self, base, nodes):
        """nodes: list of (solid, pos, R or None)"""
        n = self.name(base); s = f'<multiUnion name="{n}">'
        for i, (sol, pos, R) in enumerate(nodes):
            s += f'<multiUnionNode name="{n}_n{i}"><solid ref="{sol}"/>'
            s += self._placement_xml(f"{n}_n{i}", pos, R)
            s += '</multiUnionNode>'
        s += '</multiUnion>'
        self.add(s); return n


class Solid:
    """A GDML solid name plus F: 4x4 transform from the solid's own frame to the part frame."""
    def __init__(self, name, F=None):
        self.name = name; self.F = np.eye(4) if F is None else F


def place_in(parent: Solid, child_F):
    """position + rotation of a child (given by its frame in PART coordinates) inside the parent
    solid's frame, as needed by G.boolean / G.multiunion."""
    M = np.linalg.inv(parent.F) @ child_F
    return M[:3, 3], M[:3, :3]


# ------------------------------------------------------------------ GDML writer
def write_gdml(fname, g, materials_xml, lvs, world_name, world_half, world_mat, placements):
    """lvs: list of (lv_name, solid_name, material_name)
    placements: list of (pv_name, lv_name, 4x4 transform of the solid frame in the world)"""
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
           'xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">',
           ' <define/>', materials_xml, ' <solids>']
    out += ['  ' + s for s in g.solids]
    out.append(f'  <box name="{world_name}_box" x="{f(2*world_half[0])}" y="{f(2*world_half[1])}" z="{f(2*world_half[2])}" lunit="mm"/>')
    out.append(' </solids>\n <structure>')
    for lv, sol, mat in lvs:
        out.append(f'  <volume name="{lv}"><materialref ref="{mat}"/><solidref ref="{sol}"/></volume>')
    out.append(f'  <volume name="{world_name}"><materialref ref="{world_mat}"/><solidref ref="{world_name}_box"/>')
    for pv, lv, M in placements:
        s = f'   <physvol name="{pv}"><volumeref ref="{lv}"/>'
        s += G()._placement_xml(pv, M[:3, 3], M[:3, :3], physvol=True)
        s += '</physvol>'
        out.append(s)
    out.append(f'  </volume>\n </structure>\n <setup name="Default" version="1.0"><world ref="{world_name}"/></setup>\n</gdml>\n')
    open(fname, "w").write("\n".join(out))


if __name__ == "__main__":  # self-test of the angle conversion
    rng = np.random.default_rng(1)
    for _ in range(200):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        w, x, y, z = q
        A = np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                      [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                      [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
        for pvflag in (True, False):
            assert np.allclose(angles_to_rot(*rot_to_gdml_angles(A, pvflag), physvol=pvflag), A, atol=1e-12)
    print("rotation self-test ok")
