"""Minimal pure-Python STEP (AP214) reader for analytic B-rep geometry.

No OpenCascade.  Reads:
  * entities (simple and complex),
  * per-representation length units (SolidWorks mixes INCH and METRE contexts) -> everything in mm,
  * assembly tree (NEXT_ASSEMBLY_USAGE_OCCURRENCE + ITEM_DEFINED_TRANSFORMATION) -> 4x4 transforms in mm,
  * per-part faces: surface type (PLANE/CYLINDRICAL/CONICAL/TOROIDAL/SPHERICAL), parameters in mm,
    sense flag, and the boundary vertices (so a face can be located along its axis).

Usage:  python3 step_reader.py file.STEP [tree|faces PARTSUBSTR]
"""
import re, sys, math
import numpy as np

# ---------------------------------------------------------------- tokenizer
_ent_re = re.compile(r"#(\d+)\s*=\s*(.*?);\s*$", re.S)

def _split_records(text):
    data = text.split("DATA;", 1)[1].rsplit("ENDSEC;", 1)[0]
    # records end with ';' outside of strings
    out, buf, instr = [], [], False
    i = 0
    while i < len(data):
        c = data[i]
        if c == "'":
            # '' is an escaped quote inside a string
            if instr and i + 1 < len(data) and data[i + 1] == "'":
                buf.append("''"); i += 2; continue
            instr = not instr
        if c == ";" and not instr:
            out.append("".join(buf).strip()); buf = []
        else:
            buf.append(c)
        i += 1
    return [r for r in out if r]

def _parse_args(s, i):
    """parse '( ... )' starting at s[i]=='(' ; returns (list, new_i)"""
    assert s[i] == "(", s[i:i+30]
    i += 1; items = []
    while True:
        while s[i] in " \n\r\t,": i += 1
        c = s[i]
        if c == ")": return items, i + 1
        if c == "(":
            v, i = _parse_args(s, i); items.append(v); continue
        if c == "'":
            j = i + 1; buf = []
            while True:
                if s[j] == "'" and j + 1 < len(s) and s[j+1] == "'": buf.append("'"); j += 2; continue
                if s[j] == "'": break
                buf.append(s[j]); j += 1
            items.append(("str", "".join(buf))); i = j + 1; continue
        m = re.match(r"#(\d+)", s[i:])
        if m: items.append(("ref", int(m.group(1)))); i += m.end(); continue
        m = re.match(r"\.([A-Z_0-9]+)\.", s[i:])
        if m: items.append(("enum", m.group(1))); i += m.end(); continue
        m = re.match(r"[A-Z_][A-Z_0-9]*", s[i:])
        if m:  # typed value e.g. LENGTH_MEASURE( 1.0 )
            name = m.group(0); i += m.end()
            while s[i] in " ": i += 1
            v, i = _parse_args(s, i); items.append(("typed", name, v)); continue
        m = re.match(r"[-+0-9.Ee]+", s[i:])
        if m and m.group(0) not in ("",):
            try: items.append(float(m.group(0)))
            except ValueError: items.append(m.group(0))
            i += m.end(); continue
        if c in "$*": items.append(None); i += 1; continue
        raise ValueError("cannot parse at: " + s[i:i+40])

def parse(path):
    text = open(path, encoding="latin-1").read()
    ents = {}
    for rec in _split_records(text):
        m = re.match(r"#(\d+)\s*=\s*", rec)
        if not m: continue
        eid = int(m.group(1)); body = rec[m.end():].strip()
        if body.startswith("("):  # complex entity
            parts = {}; i = 1
            while True:
                while i < len(body) and body[i] in " \n\r\t": i += 1
                if body[i] == ")": break
                mm = re.match(r"[A-Z_][A-Z_0-9]*", body[i:]); name = mm.group(0); i += mm.end()
                while body[i] in " \n\r\t": i += 1
                args, i = _parse_args(body, i); parts[name] = args
            ents[eid] = ("COMPLEX", parts)
        else:
            mm = re.match(r"[A-Z_][A-Z_0-9]*", body); name = mm.group(0)
            j = mm.end()
            while body[j] in " \n\r\t": j += 1
            args, _ = _parse_args(body, j)
            ents[eid] = (name, args)
    return ents

def decode_name(s):
    """STEP \\X2\\00e9\\X0\\ escapes -> unicode, then ASCII-safe."""
    def rep(m):
        h = m.group(1); return "".join(chr(int(h[k:k+4], 16)) for k in range(0, len(h), 4))
    return re.sub(r"\\X2\\([0-9A-Fa-f]+)\\X0\\", rep, s)

# ---------------------------------------------------------------- model
class Step:
    def __init__(self, path):
        self.E = parse(path)
        self.by_type = {}
        for k, (t, a) in self.E.items():
            if t == "COMPLEX":
                for n in a: self.by_type.setdefault(n, []).append(k)
            else:
                self.by_type.setdefault(t, []).append(k)
        self._ctx_scale = {}

    def ref(self, v): return v[1]
    def get(self, eid): return self.E[eid]

    # ---- units
    def unit_mm(self, uid):
        t, a = self.E[uid]
        assert t == "COMPLEX", (uid, t)
        if "CONVERSION_BASED_UNIT" in a and "LENGTH_UNIT" in a:
            meas = self.E[a["CONVERSION_BASED_UNIT"][1][1]]
            assert meas[0] == "LENGTH_MEASURE_WITH_UNIT"
            val = meas[1][0][2][0]
            return val * self.unit_mm(meas[1][1][1])
        if "SI_UNIT" in a and "LENGTH_UNIT" in a:
            prefix, name = a["SI_UNIT"]
            assert name == ("enum", "METRE")
            pf = {None: 1.0, ("enum", "MILLI"): 1e-3, ("enum", "CENTI"): 1e-2}[prefix]
            return 1000.0 * pf
        return None

    def ctx_scale(self, cid):
        if cid in self._ctx_scale: return self._ctx_scale[cid]
        t, a = self.E[cid]; s = None
        for u in a["GLOBAL_UNIT_ASSIGNED_CONTEXT"][0]:
            f = self.unit_mm(u[1])
            if f is not None: s = f
        self._ctx_scale[cid] = s; return s

    # ---- geometry primitives (scale = mm per file unit of the owning context)
    def point(self, pid, sc):
        t, a = self.E[pid]; assert t == "CARTESIAN_POINT"
        return np.array(a[1], float) * sc
    def direction(self, did):
        t, a = self.E[did]; assert t == "DIRECTION"
        v = np.array(a[1], float); return v / np.linalg.norm(v)
    def axis2(self, aid, sc):
        t, a = self.E[aid]; assert t == "AXIS2_PLACEMENT_3D", t
        o = self.point(a[1][1], sc)
        z = self.direction(a[2][1]) if a[2] else np.array([0, 0, 1.])
        x = self.direction(a[3][1]) if a[3] else (np.array([1, 0, 0.]) if abs(z[0]) < 0.9 else np.array([0, 1, 0.]))
        x = x - z * np.dot(x, z); x /= np.linalg.norm(x); y = np.cross(z, x)
        M = np.eye(4); M[:3, 0] = x; M[:3, 1] = y; M[:3, 2] = z; M[:3, 3] = o
        return M

    # ---- products / assembly
    def pd_name(self, pd):
        # PRODUCT_DEFINITION -> FORMATION -> PRODUCT
        f = self.E[pd][1][2][1]; p = self.E[f][1][2][1]
        return decode_name(self.E[p][1][0][1])

    def rep_of_pd(self):
        """PRODUCT_DEFINITION id -> SHAPE_REPRESENTATION id"""
        pds2pd = {}
        for k in self.by_type["PRODUCT_DEFINITION_SHAPE"]:
            tgt = self.E[k][1][2][1]
            if self.E[tgt][0] == "PRODUCT_DEFINITION": pds2pd[k] = tgt
        out = {}
        for k in self.by_type["SHAPE_DEFINITION_REPRESENTATION"]:
            pds, rep = self.E[k][1][0][1], self.E[k][1][1][1]
            if pds in pds2pd: out[pds2pd[pds]] = rep
        return out

    def rep_items(self, rep):
        t, a = self.E[rep]
        return [x[1] for x in a[1]], a[2][1]

    def brep_reps(self, srep):
        """ADVANCED_BREP reps attached (no transform) to a SHAPE_REPRESENTATION"""
        out = []
        for k in self.by_type.get("SHAPE_REPRESENTATION_RELATIONSHIP", []):
            t, a = self.E[k]
            if t == "COMPLEX": continue
            r1, r2 = a[2][1], a[3][1]
            for x, y in ((r1, r2), (r2, r1)):
                if x == srep and self.E[y][0] == "ADVANCED_BREP_SHAPE_REPRESENTATION": out.append(y)
        return out

    def assembly(self):
        """returns root pd, children dict pd -> [(child_pd, nauo_id, T_child_in_parent 4x4 mm)]"""
        reps = self.rep_of_pd()
        nauo_pds = {}
        for k in self.by_type["PRODUCT_DEFINITION_SHAPE"]:
            tgt = self.E[k][1][2][1]
            if self.E[tgt][0] == "NEXT_ASSEMBLY_USAGE_OCCURRENCE": nauo_pds[k] = tgt
        trans = {}
        for k in self.by_type["CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"]:
            rr, pds = self.E[k][1][0][1], self.E[k][1][1][1]
            nauo = nauo_pds[pds]
            parts = self.E[rr][1]
            r1, r2 = parts["REPRESENTATION_RELATIONSHIP"][2][1], parts["REPRESENTATION_RELATIONSHIP"][3][1]
            idt = parts["REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"][0][1]
            i1, i2 = self.E[idt][1][2][1], self.E[idt][1][3][1]
            trans[nauo] = (r1, r2, i1, i2)
        children, parents = {}, set()
        for k in self.by_type["NEXT_ASSEMBLY_USAGE_OCCURRENCE"]:
            a = self.E[k][1]; par, chi = a[3][1], a[4][1]
            r1, r2, i1, i2 = trans[k]
            rp, rc = reps[par], reps[chi]
            # find which item belongs to which rep
            items1, c1 = self.rep_items(r1); items2, c2 = self.rep_items(r2)
            m = {}
            for rep, items, ctx in ((r1, items1, c1), (r2, items2, c2)):
                for it in (i1, i2):
                    if it in items: m[(rep, it)] = ctx
            assert {r1, r2} == {rp, rc}, (k, r1, r2, rp, rc)
            ic = i1 if r1 == rc else i2; ip = i2 if r1 == rc else i1
            Ac = self.axis2(ic, self.ctx_scale(self.rep_items(rc)[1]))
            Ap = self.axis2(ip, self.ctx_scale(self.rep_items(rp)[1]))
            T = Ap @ np.linalg.inv(Ac)
            children.setdefault(par, []).append((chi, k, T)); parents.add(chi)
        roots = [p for p in children if p not in parents]
        return roots, children, reps

    # ---- faces
    def faces_of_brep(self, brep_rep):
        items, ctx = self.rep_items(brep_rep); sc = self.ctx_scale(ctx)
        out = []
        for it in items:
            if self.E[it][0] != "MANIFOLD_SOLID_BREP": continue
            shell = self.E[it][1][1][1]
            for f in self.E[shell][1][1]:
                out.append(self.face(f[1], sc))
        return out, sc

    def face(self, fid, sc):
        t, a = self.E[fid]; assert t == "ADVANCED_FACE"
        bounds = [b[1] for b in a[1]]; sid = a[2][1]; same = a[3] == ("enum", "T")
        st, sa = self.E[sid]
        d = {"id": fid, "type": st.replace("_SURFACE", ""), "same_sense": same}
        if st == "PLANE":
            d["M"] = self.axis2(sa[1][1], sc)
        elif st == "CYLINDRICAL_SURFACE":
            d["M"] = self.axis2(sa[1][1], sc); d["r"] = sa[2] * sc
        elif st == "CONICAL_SURFACE":
            d["M"] = self.axis2(sa[1][1], sc); d["r"] = sa[2] * sc; d["semi_angle"] = sa[3]
        elif st == "TOROIDAL_SURFACE":
            d["M"] = self.axis2(sa[1][1], sc); d["R"] = sa[2] * sc; d["r"] = sa[3] * sc
        elif st == "SPHERICAL_SURFACE":
            d["M"] = self.axis2(sa[1][1], sc); d["r"] = sa[2] * sc
        else:
            d["M"] = None
        # vertices and edge curve types of the boundary
        verts, curves = [], []
        for b in bounds:
            loop = self.E[b][1][1][1]
            for oe in self.E[loop][1][1]:
                ec = self.E[oe[1]][1][3][1]
                ea = self.E[ec][1]
                for v in (ea[1][1], ea[2][1]):
                    verts.append(self.point(self.E[v][1][1][1], sc))
                ct, ca = self.E[ea[3][1]]
                if ct == "CIRCLE":
                    curves.append(("CIRCLE", self.axis2(ca[1][1], sc), ca[2] * sc))
                elif ct == "B_SPLINE_CURVE_WITH_KNOTS":
                    # control points bound the curve (convex hull property): add them to the extents
                    for cp in ca[2]: verts.append(self.point(cp[1], sc))
                    curves.append((ct, None, None))
                elif ct == "COMPLEX" and "B_SPLINE_CURVE" in ca:
                    for cp in ca["B_SPLINE_CURVE"][1]: verts.append(self.point(cp[1], sc))
                    curves.append(("B_SPLINE", None, None))
                else:
                    curves.append((ct, None, None))
        d["verts"] = np.array(verts); d["curves"] = curves; d["nloops"] = len(bounds)
        return d

# ---------------------------------------------------------------- CLI
def tree(step):
    roots, children, reps = step.assembly()
    def walk(pd, T, depth, path):
        nm = step.pd_name(pd)
        kids = children.get(pd, [])
        br = step.brep_reps(reps[pd]) if pd in reps else []
        info = ""
        if br:
            fs, sc = step.faces_of_brep(br[0])
            info = f"  [{len(fs)} faces, unit {sc:g} mm]"
        t = T[:3, 3]
        print("  " * depth + f"{nm}  t=({t[0]:.4f},{t[1]:.4f},{t[2]:.4f}){info}")
        if depth <= 1:
            for r in T[:3, :3]: print("  " * depth + "      R " + " ".join(f"{x: .9f}" for x in r))
        for c, nauo, Tc in kids: walk(c, Tc, depth + 1, path)
    for r in roots: walk(r, np.eye(4), 0, [])

if __name__ == "__main__":
    st = Step(sys.argv[1])
    tree(st)
