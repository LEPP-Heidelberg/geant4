#!/usr/bin/env python3
"""
Generate CSG GDML (no tessellated solids) for:
  * Converter end unit UCN enclosure, 2018 version, 56 mm hole (NOT AS BUILT)  - EN AW-5083
  * Exit beam window UCN enclosure (1 mm beryllium)
Dimensions were read directly from the analytic B-rep (Parasolid) stored inside the
SolidWorks .SLDPRT files, so they are the exact CAD values, not mesh fits.

Coordinate frame = SolidWorks part frame, lengths in mm:
  z = beam axis (front flange face at z = +49, back boss face at z = -58)
  y = up (56 mm bore axis is along +y, centred at x = 0, z = 0)
  origin = axis of the conical bore.

Usage:  python3 make_gdml.py [--no-multiunion]
  --no-multiunion : subtract the 42 bolt / tap holes one by one with nested
                    <subtraction> instead of one G4MultiUnion (use this if your
                    reader, e.g. an old ROOT, does not support <multiUnion>).
"""
import math, sys

MULTIUNION = "--no-multiunion" not in sys.argv
EPS = 0.5          # how far cutters are pushed past surfaces to avoid coplanar faces
TAN4 = math.tan(math.radians(4.0))    # bore cone half-angle (exactly 4.000 deg in CAD)
DRILL_HALF = math.radians(59.0)       # 118 deg drill point
R_BORE56 = 28.375  # vertical "56 mm" bore radius: STEP CYLINDRICAL_SURFACE R=28.375 (dia 56.75), axis +y at x=z=0.
                   # Was 28.0 (nominal 56 mm) -- that was a mistake, corrected 2026-11-17.

class G:
    def __init__(self): self.solids=[]; self.n=0
    def name(self,base): self.n+=1; return f"{base}_{self.n}"
    def add(self,xml): self.solids.append(xml)
    # ---- primitives (all centred on their own origin) ----
    def box(self,base,dx,dy,dz):
        n=self.name(base); self.add(f'<box name="{n}" x="{dx:.6g}" y="{dy:.6g}" z="{dz:.6g}" lunit="mm"/>'); return n
    def tube(self,base,r,dz,rmin=0,sphi=0,dphi=360):
        n=self.name(base); self.add(f'<tube name="{n}" rmin="{rmin:.6g}" rmax="{r:.6g}" z="{dz:.6g}" startphi="{sphi:.6g}" deltaphi="{dphi:.6g}" aunit="deg" lunit="mm"/>'); return n
    def cone(self,base,rlo,rhi,dz):
        n=self.name(base); self.add(f'<cone name="{n}" rmin1="0" rmax1="{rlo:.6g}" rmin2="0" rmax2="{rhi:.6g}" z="{dz:.6g}" startphi="0" deltaphi="360" aunit="deg" lunit="mm"/>'); return n
    def sphere(self,base,r):
        n=self.name(base); self.add(f'<sphere name="{n}" rmin="0" rmax="{r:.6g}" startphi="0" deltaphi="360" starttheta="0" deltatheta="180" aunit="deg" lunit="mm"/>'); return n
    # ---- booleans: second solid placed at pos (in first solid's frame) with rotation rot (deg) ----
    def boolean(self,op,base,a,b,pos=(0,0,0),rot=None,fmt=".6g"):
        n=self.name(base)
        s=f'<{op} name="{n}"><first ref="{a}"/><second ref="{b}"/>'
        s+=f'<position name="{n}_p" x="{pos[0]:{fmt}}" y="{pos[1]:{fmt}}" z="{pos[2]:{fmt}}" unit="mm"/>'
        if rot: s+=f'<rotation name="{n}_r" x="{rot[0]:{fmt}}" y="{rot[1]:{fmt}}" z="{rot[2]:{fmt}}" unit="deg"/>'
        s+=f'</{op}>'; self.add(s); return n
    def multiunion(self,base,nodes):
        n=self.name(base); s=f'<multiUnion name="{n}">'
        for i,(sol,pos,rot) in enumerate(nodes):
            s+=f'<multiUnionNode name="{n}_n{i}"><solid ref="{sol}"/>'
            s+=f'<position name="{n}_n{i}_p" x="{pos[0]:.6g}" y="{pos[1]:.6g}" z="{pos[2]:.6g}" unit="mm"/>'
            if rot: s+=f'<rotation name="{n}_n{i}_r" x="{rot[0]:.6g}" y="{rot[1]:.6g}" z="{rot[2]:.6g}" unit="deg"/>'
            s+='</multiUnionNode>'
        s+='</multiUnion>'; self.add(s); return n

class Chain:
    """Accumulate booleans on an anchor solid whose centre sits at `anchor` in the part frame.
    Pieces are given with part-frame positions; the offset is handled here."""
    def __init__(self,g,solid,anchor): self.g=g; self.s=solid; self.a=anchor
    def rel(self,p): return tuple(p[i]-self.a[i] for i in range(3))
    def union(self,sol,pos,rot=None,base="u"): self.s=self.g.boolean("union",base,self.s,sol,self.rel(pos),rot)
    def sub(self,sol,pos,rot=None,base="s",fmt=".6g"): self.s=self.g.boolean("subtraction",base,self.s,sol,self.rel(pos),rot,fmt)
    def inter(self,sol,pos,rot=None,base="i",fmt=".6g"): self.s=self.g.boolean("intersection",base,self.s,sol,self.rel(pos),rot,fmt)

ROT_Y_AXIS = (90,0,0)   # turns a z-axis tube onto the y axis
ROT_X_AXIS = (0,90,0)   # turns a z-axis tube onto the x axis
ROT_FLIP   = (180,0,0)  # z -> -z (for drill points of holes drilled in +z direction)

def z_tube(g,base,r,z0,z1): return g.tube(base,r,z1-z0), (z1+z0)/2
def zcone(g,base,r_at_z0,r_at_z1,z0,z1): return g.cone(base,r_at_z0,r_at_z1,z1-z0),(z0+z1)/2

def cavity(g, simplified=False):
    """Inner cavity cutter of the enclosure (bore cone + R10-rounded pocket), part frame.
    Returned as a Chain (solid .s, anchor .a). Used by enclosure() and by make_helium_gdml.py,
    so the helium fill shares exactly the same primitives and numbers. The cone and pocket
    run EPS+1 / 1 mm past the back-boss face (z=-58) and the front face (z=49).
    simplified=True omits the R10 blends (vis-only body)."""
    # (a) conical bore, R46.5 at z=49, 4 deg half-angle, runs straight through the back boss
    z0,z1=-58-EPS-1,49+EPS+1
    r=lambda z:46.5+(z-49)*TAN4
    cb=g.cone("bore_cone",r(z0),r(z1),z1-z0)
    cav=Chain(g,cb,(0,0,(z0+z1)/2))
    # (b) rounded pocket: x +-46, y 0..90, back wall z=-49, every edge R10 (Minkowski box+sphere)
    zf=50.0
    def cbox(base,x0,x1,y0,y1,za,zb):
        cav.union(g.box(base,x1-x0,y1-y0,zb-za),((x0+x1)/2,(y0+y1)/2,(za+zb)/2),base="u_cav")
    cbox("pk_a",-46,46,10,80,-39,zf)
    cbox("pk_b",-36,36,0,90,-39,zf)
    cbox("pk_c",-36,36,10,80,-49,-39)
    for x in (-36,36) if not simplified else ():
        for y in (10,80):
            tz=g.tube("pk_R10z",10,zf+39); cav.union(tz,(x,y,(zf-39)/2),base="u_cav")
            sp=g.sphere("pk_R10corner",10); cav.union(sp,(x,y,-39),base="u_cav")
    for y in (10,80) if not simplified else ():
        tx=g.tube("pk_R10x",10,72); cav.union(tx,(0,y,-39),ROT_X_AXIS,base="u_cav")
    for x in (-36,36) if not simplified else ():
        ty=g.tube("pk_R10y",10,70); cav.union(ty,(x,45,-39),ROT_Y_AXIS,base="u_cav")
    return cav

def enclosure(g, simplified=False):
    """simplified=True (added 2026-11-17): VIS-ONLY body for the viewer -- skips the R10 pocket
    blends and all small bolt/tap holes, which make Geant4's BooleanProcessor fail/hang (the full
    solid cannot be meshed). Never use the simplified solid for tracking."""
    YC = 24.0        # centre of the R82 / R85 outer arcs
    # ---------- outer body: |x|<=49  AND  inside R82 about (0,24);   z from -51 to 48 (overlaps flanges, no coplanar joins)
    zb0,zb1=-51.0,48.0; zc=(zb0+zb1)/2; L=zb1-zb0
    anchor=(0,YC,zc)
    b=g.box("body_box",98,2*82+2,L); t=g.tube("body_R82",82,L)
    body=Chain(g,g.boolean("intersection","body",b,t),anchor)
    pieces=[(body.s,anchor)]   # simplified (vis) mode: keep the parts separate, no union chain
    def add_part(sol,pos,base):
        if simplified: pieces.append((sol,pos))
        else: body.union(sol,pos,base=base)
    # ---------- front flange z 44..49 : |x|<=54 AND R85
    fb=g.box("ffl_box",108,2*85+2,5); ft=g.tube("ffl_R85",85,5)
    ffl=g.boolean("intersection","front_flange",fb,ft)
    add_part(ffl,(0,YC,46.5),"u_front_flange")
    # front side tabs: x 54..61, |y|<=14, with concave R7 blends centred (61,+-14)
    for sgn in (+1,-1):
        tb=g.box("ftab_box",8,28,5)          # x from 53 to 61 (1 mm into flange)
        tc=g.tube("ftab_R7",7,5+2*EPS)
        tab=g.boolean("subtraction","ftab",tb,tc,(sgn*4.0,14,0))    # tab centre x=57 -> 61 is +4
        tab=g.boolean("subtraction","ftab",tab,tc,(sgn*4.0,-14,0))
        add_part(tab,(sgn*57.0,0,46.5),"u_front_tab")
    # ---------- back flange z -52..-47 : |x|<=49 AND R85
    bb=g.box("bfl_box",98,2*85+2,5); bt=g.tube("bfl_R85",85,5)
    bfl=g.boolean("intersection","back_flange",bb,bt)
    add_part(bfl,(0,YC,-49.5),"u_back_flange")
    for sgn in (+1,-1):  # back tabs x 49..59, |y|<=5
        tb=g.box("btab",11,10,5); add_part(tb,(sgn*53.5,0,-49.5),"u_back_tab")
    # ---------- back boss ring  R47.5, z -58..-52
    ring,zm=z_tube(g,"back_boss_R47.5",47.5,-58.0,-51.0); add_part(ring,(0,0,zm),"u_back_boss")

    # ---------- inner cavity (built as its own solid, then subtracted once)
    cav=cavity(g, simplified)
    body.sub(cav.s,cav.a,base="s_cavity")

    # ---------- 56 mm (actually 56.75 mm) bore through the top wall, axis +y at x=0,z=0
    bore=g.tube("bore56",R_BORE56,30); body.sub(bore,(0,100,0),ROT_Y_AXIS,base="s_bore56")

    if simplified:
        # each piece minus the (blend-free) cavity and the port bore, as separate solids: the
        # union chain of the full body takes ~7x longer to mesh per added part (>15 s by the boss).
        out=[]
        for sol,pos in pieces:
            c=Chain(g,sol,pos); c.sub(cav.s,cav.a,base="vis_s_cav"); c.sub(bore,(0,100,0),ROT_Y_AXIS,base="vis_s_bore")
            out.append((c.s,c.a))
        return out
    # ---------- small holes
    holes=[]   # (solid, part-frame position, rotation)
    h_drill=lambda r: r/math.tan(DRILL_HALF)
    def blind_from_front(r,x,y,zbot,point=True):
        s,zm=z_tube(g,"hole",r,zbot,49+EPS); holes.append((s,(x,y,zm),None))
        if point:
            c=g.cone("drillpt",0,r,h_drill(r)); holes.append((c,(x,y,zbot-h_drill(r)/2),None))
    def blind_from_back(r,x,y,ztop):
        s,zm=z_tube(g,"hole",r,-58-EPS,ztop); holes.append((s,(x,y,zm),None))
        c=g.cone("drillpt",0,r,h_drill(r)); holes.append((c,(x,y,ztop+h_drill(r)/2),ROT_FLIP))
    def through(r,x,y,za,zb):
        s,zm=z_tube(g,"hole",r,za-EPS,zb+EPS); holes.append((s,(x,y,zm),None))
    # front face, lower half: 7 x d2.5 blind (8 mm + 118 deg drill point) on R51.2, 22.5 deg pitch
    for adeg in (202.5,225,247.5,270,292.5,315,337.5):
        a=math.radians(adeg); blind_from_front(1.25,51.2*math.cos(a),51.2*math.sin(a),41.0)
    # front flange sides: 8 x d2.5 through the 5 mm flange
    for x in (-51.2,51.2):
        for y in (14,36,58,80): through(1.25,x,y,44,49)
    # front flange top: 4 x d2.5 flat-bottom, 8 deep
    for x in (-34.5,-11.5,11.5,34.5): blind_from_front(1.25,x,95.2,41.0,point=False)
    # front flange top centre: d2.5 at (0,102) and 2 x d5 at (+-5,101.783) drilled into the 56 mm bore
    blind_from_front(1.25,0,102.0,0.0,point=False)
    for x in (-5,5): blind_from_front(2.5,x,101.7826057,0.0,point=False)
    # side tabs: d5.5 through, front and back
    for x in (-54,54):
        through(2.75,x,0,44,49); through(2.75,x,0,-52,-47)
    # back boss: 16 x d2.5 blind (6.5 mm + 118 deg point) on R44
    for k in range(16):
        a=math.radians(90+22.5*k); blind_from_back(1.25,44*math.cos(a),44*math.sin(a),-51.5)

    if MULTIUNION:
        mu=g.multiunion("holes",holes); body.sub(mu,(0,0,0),base="s_holes")
    else:
        for s,p,rot in holes: body.sub(s,p,rot,base="s_hole")
    return body.s, body.a, len(holes)

def window(g):
    """1 mm Be exit window: bottom semicircle R49 about the origin, straight sides x=+-49 up to y=80,
    R13 top corners, flat top at y=93.  Window frame z 0..1 (as in its SolidWorks part).

    Written as ONE extruded solid (<xtru> -> G4ExtrudedSolid, convex right prism), not a union of
    boxes and tubes: the union's pieces all share the z=0/z=1 faces, so Geant4's
    BooleanProcessor could not mesh it ("Polyhedron not available", drawn as a point cloud).
    Arcs are inscribed chords with sagitta <= WIN_SAGITTA (changed 2026-11-17)."""
    T=1.0
    WIN_SAGITTA=1e-3
    def arc(cx,cy,R,a0,a1):
        d=2*math.degrees(math.acos(1-WIN_SAGITTA/R)); n=max(1,math.ceil(abs(a1-a0)/d))
        return [(cx+R*math.cos(math.radians(a0+(a1-a0)*i/n)),cy+R*math.sin(math.radians(a0+(a1-a0)*i/n))) for i in range(n+1)]
    # clockwise seen from +z (G4ExtrudedSolid convention), starting at the top-left corner
    pts=[(-36.0,93.0)] + arc(36,80,13,90,0) + arc(0,0,49,0,-180)[:] + arc(-36,80,13,180,90)[:-1]
    # (36,93) is the first point of the right corner arc; (49,80)->(49,0) and (-49,0)->(-49,80) are straight
    n=g.name("win_xtru")
    xml=f'<xtru name="{n}" lunit="mm">'+''.join(f'<twoDimVertex x="{x:.9f}" y="{y:.9f}"/>' for x,y in pts)
    xml+=f'<section zOrder="0" zPosition="{-T/2}" xOffset="0" yOffset="0" scalingFactor="1"/>'
    xml+=f'<section zOrder="1" zPosition="{T/2}" xOffset="0" yOffset="0" scalingFactor="1"/></xtru>'
    g.add(xml)
    area=0.5*abs(sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(pts,pts[1:]+pts[:1])))
    print(f"window: {len(pts)} outline vertices, volume {area*T:.2f} mm^3")
    return n,(0.0,0.0,T/2)

def split_enclosure(g,es,ea,normal,point,half=500.0):
    """Split solid `es` (anchored at part-frame `ea`) by the plane through part-frame `point`
    with normal `normal`.  Returns (solid_pos, solid_neg): the parts on the +normal / -normal side.
    Both halves are built from the SAME half-space box (pos = es AND box, neg = es MINUS box), so
    they are exactly complementary: no gap, no overlap, volumes add up to the unsplit solid."""
    n=normal; ln=math.sqrt(sum(c*c for c in n)); n=tuple(c/ln for c in n)
    # half-space box: 2*half cube with its -z face on the plane, rotated so its local +z is `n`.
    # With GDML boolean rotation angles (a,b,0) the box's local z axis ends up along
    # (cos a sin b, -sin a, cos a cos b) -- convention checked numerically against Geant4 11.3.
    a=-math.asin(max(-1.0,min(1.0,n[1]))); b=math.atan2(n[0],n[2])
    rot=(math.degrees(a),math.degrees(b),0) if (abs(a)>1e-12 or abs(b)>1e-12) else None
    hs=g.box("split_halfspace",2*half,2*half,2*half)
    c=tuple(point[i]+half*n[i] for i in range(3))
    # full precision here: at the box's 500 mm lever arm, 6 significant digits would shift the plane ~1e-3 mm
    pos=Chain(g,es,ea); pos.inter(hs,c,rot,base="split_pos",fmt=".17g")
    neg=Chain(g,es,ea); neg.sub(hs,c,rot,base="split_neg",fmt=".17g")
    return pos.s,neg.s

def parse_split(argv):
    """--split=AXIS:VALUE  (e.g. --split=z:0, --split=y:24)  -> plane AXIS=VALUE, normal +AXIS
       --split=nx,ny,nz,px,py,pz                            -> general plane (normal n through p)"""
    for a in argv:
        if a.startswith("--split="):
            v=a.split("=",1)[1]
            if ":" in v:
                ax,val=v.split(":"); i="xyz".index(ax.lower()); val=float(val)
                n=[0.0,0.0,0.0]; n[i]=1.0; p=[0.0,0.0,0.0]; p[i]=val
                return tuple(n),tuple(p),f"{ax.lower()}{val:g}"
            f=[float(x) for x in v.split(",")]
            if len(f)!=6: sys.exit("--split=nx,ny,nz,px,py,pz needs 6 numbers")
            return tuple(f[:3]),tuple(f[3:]),"plane"
    return None

MATERIALS='''
 <materials>
  <element name="Al_el" formula="Al" Z="13"><atom value="26.9815385"/></element>
  <element name="Mg_el" formula="Mg" Z="12"><atom value="24.305"/></element>
  <element name="Mn_el" formula="Mn" Z="25"><atom value="54.938044"/></element>
  <element name="Cr_el" formula="Cr" Z="24"><atom value="51.9961"/></element>
  <element name="Be_el" formula="Be" Z="4"><atom value="9.0121831"/></element>
  <element name="H_el"  formula="H"  Z="1"><atom value="1.00794"/></element>
  <!-- EN AW-5083 nominal (AlMg4.5Mn0.7); density as used by SolidWorks for this part -->
  <material name="EN_AW_5083" state="solid"><D value="2.66" unit="g/cm3"/>
   <fraction n="0.9475" ref="Al_el"/><fraction n="0.0445" ref="Mg_el"/>
   <fraction n="0.0065" ref="Mn_el"/><fraction n="0.0015" ref="Cr_el"/></material>
  <material name="Beryllium" state="solid"><D value="1.848" unit="g/cm3"/><fraction n="1.0" ref="Be_el"/></material>
  <material name="Vacuum" state="gas"><D value="1e-25" unit="g/cm3"/><fraction n="1.0" ref="H_el"/></material>
 </materials>'''

def write(fname,g,vols,world_half):
    out=['<?xml version="1.0" encoding="UTF-8"?>',
         '<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">',
         ' <define/>',MATERIALS,' <solids>']
    out+=['  '+s for s in g.solids]
    wn="world_box"
    out.append(f'  <box name="{wn}" x="{2*world_half}" y="{2*world_half}" z="{2*world_half}" lunit="mm"/>')
    out.append(' </solids>\n <structure>')
    for lv,sol,mat,_ ,_n in vols:
        out.append(f'  <volume name="{lv}"><materialref ref="{mat}"/><solidref ref="{sol}"/></volume>')
    # World LV gets a per-file name (e.g. "enclosure_plus_window_World"), NOT "World": Geant4 looks
    # GDML volumes up by name (first match in G4LogicalVolumeStore), so a GDML world called "World"
    # resolves to the simulation's own world LV and G4GDMLParser::GetWorldVolume() returns the wrong
    # volume -- the daughter offsets read from it come out as (0,0,0), or (after
    # /run/reinitializeGeometry) as the previous build's placement. Fixed 2026-11-17.
    wname=fname.rsplit("/",1)[-1].rsplit(".",1)[0]+"_World"
    out.append(f'  <volume name="{wname}"><materialref ref="Vacuum"/><solidref ref="world_box"/>')
    for lv,sol,mat,pos,pvname in vols:
        out.append(f'   <physvol name="{pvname}"><volumeref ref="{lv}"/><position name="{pvname}_pos" x="{pos[0]:.6g}" y="{pos[1]:.6g}" z="{pos[2]:.6g}" unit="mm"/></physvol>')
    out.append(f'  </volume>\n </structure>\n <setup name="Default" version="1.0"><world ref="{wname}"/></setup>\n</gdml>\n')
    open(fname,'w').write('\n'.join(out))

if __name__=="__main__":
    suffix="" if MULTIUNION else "_nomultiunion"
    # enclosure alone (part frame preserved: the solid's anchor offset is re-applied in the placement)
    g=G(); es,ea,nh=enclosure(g)
    write(f"enclosure_UCN_2018_56mm_hole{suffix}.gdml",g,[("Enclosure",es,"EN_AW_5083",ea,"Enclosure_pv")],300)
    # window alone
    g=G(); ws,wa=window(g)
    write("exit_window_Be_1mm.gdml",g,[("ExitWindow",ws,"Beryllium",wa,"ExitWindow_pv")],300)
    # assembly: window laid on the front flange face (z = 49 .. 50) - ASSUMED position
    g=G(); es,ea,_=enclosure(g); ws,wa=window(g)
    write(f"enclosure_plus_window{suffix}.gdml",g,[("Enclosure",es,"EN_AW_5083",ea,"Enclosure_pv"),
          ("ExitWindow",ws,"Beryllium",(wa[0],wa[1],wa[2]+49.0),"ExitWindow_pv")],300)
    # VIS-ONLY simplified body (no R10 blends, no small holes), drawn from a parallel world
    g=G(); vp=enclosure(g,simplified=True)
    write("enclosure_body_visonly.gdml",g,[(f"EnclosureBodyVisOnly_{k}",s_,"EN_AW_5083",a_,f"EnclosureBodyVisOnly_{k}_pv")
                                           for k,(s_,a_) in enumerate(vp)],300)
    # optional: assembly with the enclosure split into two volumes about a plane, so each half
    # can be given its own material (EnclosurePos = +normal side, EnclosureNeg = -normal side)
    sp=parse_split(sys.argv)
    if sp:
        n,p,tag=sp
        g=G(); es,ea,_=enclosure(g); ws,wa=window(g)
        spos,sneg=split_enclosure(g,es,ea,n,p)
        fn=f"enclosure_plus_window_split_{tag}{suffix}.gdml"
        write(fn,g,[("EnclosurePos",spos,"EN_AW_5083",ea,"EnclosurePos_pv"),
                    ("EnclosureNeg",sneg,"EN_AW_5083",ea,"EnclosureNeg_pv"),
                    ("ExitWindow",ws,"Beryllium",(wa[0],wa[1],wa[2]+49.0),"ExitWindow_pv")],300)
        print(f"split: normal={n} point={p} -> {fn}")
    print("holes:",nh)
