"""Step 2 of the picture: blender -b -P renders/scene.py -- cut.npz out.png [width samples threads border(x0,x1,y0,y1) key=value ...]
Shapes come from cut.npz (our solids). The hall, the lamps, the blanket and the person are only for the picture."""
import bpy, sys, os, json, math, base64, numpy as np, mathutils
a = sys.argv[sys.argv.index('--')+1:]; src, out = a[0], os.path.abspath(a[1]); pos = [x for x in a[2:] if '=' not in x]; O = dict(x.split('=') for x in a[2:] if '=' in x)
width, samples, threads = [int(x) for x in (pos+['480', '32', '8'][len(pos):])[:3]]; HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene; Z = np.load(src, allow_pickle=False); COIL = json.loads(str(Z['coils'])); TURNS = json.loads(str(Z['turns']))
UP = lambda V: np.c_[V[:, 0], -V[:, 2], V[:, 1]]                                 # model: y up, z along the bore. Blender: z up
FLOOR = -1.06
import time; T0 = time.time(); say = lambda *x: print('real', '%.0f s' % (time.time()-T0), *x, flush=True)

# ---------------------------------------------------------------- materials
class Mat:
    def __init__(s, name, col, metal=0., rough=.4, bevel=.0012, **k):
        s.m = bpy.data.materials.new(name); s.m.use_nodes = True; s.t = s.m.node_tree; s.b = s.t.nodes['Principled BSDF']; s.L = s.t.links
        s.b.inputs['Base Color'].default_value = (*col, 1); s.b.inputs['Metallic'].default_value = metal; s.b.inputs['Roughness'].default_value = rough; s.nrm = None; s.col = col
        for q, v in k.items(): s.b.inputs[q.replace('_', ' ')].default_value = v
        if bevel and O.get('bevel', '1') == '1': n = s.n('ShaderNodeBevel'); n.samples = 3; n.inputs['Radius'].default_value = bevel; s.nrm = n.outputs[0]; s.L.new(s.nrm, s.b.inputs['Normal'])
    def n(s, k, **p):
        x = s.t.nodes.new(k)
        for q, v in p.items(): setattr(x, q, v)
        return x
    def co(s, scale=(1, 1, 1), kind='Object'):
        c = s.n('ShaderNodeTexCoord'); m = s.n('ShaderNodeMapping'); m.inputs['Scale'].default_value = scale; s.L.new(c.outputs[kind], m.inputs[0]); return m.outputs[0]
    def noise(s, scale, detail=5, v=(1, 1, 1), rough=.55, dist=0.):
        x = s.n('ShaderNodeTexNoise'); x.inputs['Scale'].default_value = scale; x.inputs['Detail'].default_value = detail; x.inputs['Roughness'].default_value = rough; x.inputs['Distortion'].default_value = dist; s.L.new(s.co(v), x.inputs['Vector']); return x.outputs[0]
    def ramp(s, f, lo, hi, a=.35, b=.65):
        r = s.n('ShaderNodeMapRange'); r.inputs[1].default_value = a; r.inputs[2].default_value = b; r.inputs[3].default_value = lo; r.inputs[4].default_value = hi; s.L.new(f, r.inputs[0]); return r.outputs[0]
    def rough(s, f, lo, hi, a=.35, b=.65): s.L.new(s.ramp(f, lo, hi, a, b), s.b.inputs['Roughness']); return s
    def mixc(s, f, c1, c2, sock='Base Color'):
        m = s.n('ShaderNodeMix', data_type='RGBA'); s.L.new(f, m.inputs[0])
        for i, c in ((6, c1), (7, c2)):
            if isinstance(c, tuple): m.inputs[i].default_value = (*c, 1)
            else: s.L.new(c, m.inputs[i])
        if sock: s.L.new(m.outputs[2], s.b.inputs[sock])
        return m.outputs[2]
    def bump(s, h, dist, strength=1.):
        x = s.n('ShaderNodeBump'); x.inputs['Distance'].default_value = dist; x.inputs['Strength'].default_value = strength; s.L.new(h, x.inputs['Height'])
        if s.nrm: s.L.new(s.nrm, x.inputs['Normal'])
        s.nrm = x.outputs[0]; s.L.new(s.nrm, s.b.inputs['Normal']); return s
    def mth(s, op, x, y=None):
        q = s.n('ShaderNodeMath', operation=op)
        for i, v in enumerate((x, y)):
            if v is None: continue
            if isinstance(v, (int, float)): q.inputs[i].default_value = v
            else: s.L.new(v, q.inputs[i])
        return q.outputs[0]
def steel(name, col, r0, r1, v, fine=.00006, k=60, cloud=2.2, bevel=.0014):      # v stretches the tool marks along the way the tool ran
    m = Mat(name, col, 1., .3, bevel); g = m.noise(k, 6, v, .7); c = m.noise(cloud, 6, (1, 1, 1), .62, .4)
    m.L.new(m.mth('ADD', m.ramp(c, r0, r1, .3, .7), m.ramp(g, -.05, .06)), m.b.inputs['Roughness']); m.mixc(m.ramp(c, 0., 1., .35, .75), tuple(x*.86 for x in col), tuple(min(1, x*1.05) for x in col)); return m.bump(g, fine)
def turned(name, col, r=.24):                                                    # lathe marks: rings about the bore axis, on faces and barrels alike
    m = Mat(name, col, 1., r, .0012); sp = m.n('ShaderNodeSeparateXYZ'); m.L.new(m.co(), sp.inputs[0]); q = m.mth('SQRT', m.mth('ADD', m.mth('MULTIPLY', sp.outputs[0], sp.outputs[0]), m.mth('MULTIPLY', sp.outputs[2], sp.outputs[2])))
    cv = m.n('ShaderNodeCombineXYZ'); m.L.new(m.mth('ADD', q, sp.outputs[1]), cv.inputs[0]); x = m.n('ShaderNodeTexNoise'); x.inputs['Scale'].default_value = 420; x.inputs['Detail'].default_value = 3; m.L.new(cv.outputs[0], x.inputs['Vector'])
    c = m.noise(3., 5); m.rough(c, r-.05, r+.16, .3, .7); return m.bump(x.outputs[0], .00012)
def paint(name, col, r=.33, bev=.0010): m = Mat(name, col, 0., r, bev, Coat_Weight=.35, Coat_Roughness=.12); c = m.noise(9., 6); m.rough(c, r-.05, r+.14); return m.bump(m.noise(240., 3), .00005)
RED = {'red': (.23, .012, .009), 'blue': (.012, .06, .20), 'white': (.72, .70, .64), 'yellow': (.65, .36, .02)}[O.get('cut', 'red')]
M = dict(
    vac=steel('vessel, 304L, rolled and pickled', (.60, .59, .57), .26, .46, (1, 1, 14), .00005, 40), end=steel('end plates', (.60, .59, .57), .21, .33, (1, 1, 22), .00007, 46, 1.3),
    he=steel('helium vessel, 316L', (.56, .55, .53), .22, .40, (1, 1, 12), .00005, 40), former=turned('former, turned 316L', (.61, .60, .58)), shield=steel('shield, aluminium', (.80, .81, .82), .28, .45, (1, 1, 14), .00005, 40),
    bolt=steel('screws, A4-80', (.50, .49, .47), .24, .36, (1, 1, 1), .00003, 200, bevel=.0008), nickel=steel('Inconel', (.50, .47, .43), .26, .4, (1, 1, 1), .00003, 120), alu=steel('aluminium, milled', (.78, .79, .80), .28, .42, (1, 18, 1), .00004, 50),
    cut=Mat('section paint', RED, 0., .5, .0010), copper=Mat('copper bar', (.78, .33, .17), 1., .28), g10=Mat('glass epoxy', (.30, .33, .10), 0., .38, .001, Coat_Weight=.4), glass=Mat('S-glass strap', (.62, .50, .26), 0., .35, .001, Coat_Weight=.5),
    rubber=Mat('rubber', (.012, .012, .013), 0., .72, .002), black=Mat('black enamel', (.016, .017, .019), 0., .34, .0015, Coat_Weight=.4), white=paint('table skin', (.36, .37, .37), .30, .005), resin=Mat('cast resin', (.50, .37, .17), 0., .30, .0015, Coat_Weight=.6, Coat_Roughness=.08), tube=Mat('wound glass tube', (.55, .50, .36), 0., .4, .001, Coat_Weight=.3))
q = M['cut']; c = q.noise(34, 7, (1, 1, 1), .72); q.mixc(q.ramp(c, 0., 1., .62, .72), RED, (.20, .13, .12)); q.rough(q.noise(12, 5), .42, .62); q.bump(q.noise(190, 3), .0001)
q = M['resin']; c = q.noise(5, 7, (1, 1, 1), .65, .8); q.mixc(q.ramp(c, 0., 1., .3, .7), (.40, .27, .10), (.60, .47, .24)); q.rough(q.noise(14, 5), .20, .42); q.bump(q.noise(70, 4), .0002)
q = M['copper']; c = q.noise(11, 6, (1, 1, 1), .65, .6); q.mixc(q.ramp(c, 0., 1., .35, .72), (.50, .17, .08), (.86, .40, .22)); q.rough(c, .20, .42); q.bump(q.noise(160, 3), .00008)
q = M['g10']; q.mixc(q.noise(300, 2, (1, .1, 1)), (.22, .26, .07), (.40, .42, .16)); q = M['tube']; q.mixc(q.noise(220, 2, (1, .15, 1)), (.44, .39, .25), (.64, .59, .44))
f = Mat('foil blanket', (.86, .86, .87), 1., .16, 0); v = f.n('ShaderNodeTexVoronoi', feature='F1'); v.inputs['Scale'].default_value = 26; mp = f.n('ShaderNodeVectorMath', operation='ADD'); nz = f.n('ShaderNodeTexNoise'); nz.inputs['Scale'].default_value = 9; nz.inputs['Detail'].default_value = 6
f.L.new(f.co(), nz.inputs['Vector']); f.L.new(f.co(), mp.inputs[0]); sc_ = f.n('ShaderNodeVectorMath', operation='SCALE'); sc_.inputs[3].default_value = .11; f.L.new(nz.outputs[1], sc_.inputs[0]); f.L.new(sc_.outputs[0], mp.inputs[1]); f.L.new(mp.outputs[0], v.inputs['Vector'])
f.rough(f.noise(5, 4), .10, .26); f.bump(f.mth('ADD', v.outputs[0], f.mth('MULTIPLY', f.noise(60, 6, (1, 1, 1), .7), .45)), .010, .62); M['foil'] = f
# the coils: every wire at its place. uv = (turn, layer)
def coilmat(name, face):
    m = Mat(name, (.8, .4, .25), 1., .3, 0); uv = m.n('ShaderNodeUVMap', uv_map='turns'); sp = m.n('ShaderNodeSeparateXYZ'); m.L.new(uv.outputs[0], sp.inputs[0]); e = []
    for i in (0, 1): x = m.mth('FRACT', sp.outputs[i]); e.append(m.mth('SUBTRACT', .5, m.mth('ABSOLUTE', m.mth('SUBTRACT', x, .5))))      # distance to the edge of the slot, in turns
    d = m.mth('MINIMUM', *e); cop = m.ramp(d, 0., 1., .02, .08); cl = m.noise(8, 6, (1, 1, 1), .65, .5)
    if face: core = m.ramp(m.mth('MINIMUM', m.mth('MULTIPLY', e[0], 1.), e[1]), 0., 1., .30, .36); wire = m.mixc(core, (.98, .52, .31), (.62, .50, .46), None)
    else: wire = m.mixc(m.ramp(cl, 0., 1., .3, .7), (.62, .23, .10), (.90, .42, .23), None)
    m.mixc(cop, (.30, .13, .035), wire); m.L.new(m.ramp(cop, .1, 1., 0., 1.), m.b.inputs['Metallic']); m.rough(cl, .20, .38, .3, .7); m.b.inputs['Coat Weight'].default_value = .25 if face else .7; m.b.inputs['Coat Roughness'].default_value = .1; m.bump(cop, .0002 if face else .0005); return m
M['wound'], M['section'] = coilmat('wound copper under resin', False), coilmat('coil section', True)
b = Mat('steel wire bands', (.52, .51, .50), 1., .3, 0); sp = b.n('ShaderNodeSeparateXYZ'); b.L.new(b.co(), sp.inputs[0]); w = b.mth('SINE', b.mth('MULTIPLY', sp.outputs[1], math.pi*2/.002)); b.bump(w, .0004); b.rough(b.noise(6, 5), .24, .42); M['band'] = b
fs = Mat('foil section', (.5, .5, .5), 1., .35, 0); sp = fs.noise(900, 2, (1, .02, 1)); fs.mixc(sp, (.12, .12, .13), (.9, .9, .92)); M['foilcut'] = fs

RULE = [('coil_insul', 'g10'), ('coil_bands', 'band'), ('coil_', 'wound'), ('mli', 'foil'), ('vac_end', 'end'), ('vac_bore', 'end'), ('vac_valve', 'end'), ('vac_relief', 'end'), ('vac', 'vac'), ('doublers', 'vac'), ('shield_ties', 'glass'), ('shield', 'shield'), ('sh_', 'shield'), ('neck_sh', 'shield'), ('he_', 'he'), ('port_', 'he'),
        ('former', 'former'), ('web', 'former'), ('keeper', 'former'), ('s1_bobbin', 'former'), ('s0_', 'former'), ('tie_bars', 'former'), ('axial', 'former'), ('bolts', 'bolt'), ('bus_plates', 'g10'), ('lead_socket', 'g10'), ('joints', 'copper'), ('pswitch', 'g10'), ('q_sinks', 'copper'), ('sink_straps', 'copper'), ('bus', 'copper'), ('qprot', 'black'), ('recond', 'copper'),
        ('strap_ports', 'end'), ('strap_rods', 'nickel'), ('strap_washers', 'nickel'), ('straps', 'glass'), ('coldhead', 'end'), ('ch_', 'end'), ('turret', 'end'), ('neck', 'end'), ('burst', 'end'), ('quench', 'end'), ('relief', 'end'), ('leads', 'copper'), ('instr', 'end'), ('grad_body', 'resin'), ('grad_leads', 'copper'), ('grad_mounts', 'rubber'), ('grad_', 'copper'), ('shim', 'g10'),
        ('bore_liner', 'tube'), ('bore_rings', 'g10'), ('bridge_br', 'alu'), ('bridge', 'white'), ('tabletop', 'white'), ('pedestal', 'white'), ('feet', 'end'), ('pads', 'rubber')]
def mesh(name, V, F, mats, idx=None, angle=30.):
    me = bpy.data.meshes.new(name); me.vertices.add(len(V)); me.vertices.foreach_set('co', np.asarray(V, 'f4').ravel()); me.loops.add(3*len(F)); me.loops.foreach_set('vertex_index', np.asarray(F, 'i4').ravel()); me.polygons.add(len(F)); me.polygons.foreach_set('loop_start', np.arange(0, 3*len(F), 3, dtype='i4'))
    for m in mats: me.materials.append(m)
    if idx is not None: me.polygons.foreach_set('material_index', np.asarray(idx, 'i4'))
    me.update(calc_edges=True); me.validate(); me.polygons.foreach_set('use_smooth', np.ones(len(me.polygons), bool)); me.set_sharp_from_angle(angle=math.radians(angle)); o = bpy.data.objects.new(name, me); sc.collection.objects.link(o); return o
for name in [str(x) for x in Z['names']]:
    V, F, C = (Z['%s|%s' % (name, k)] for k in 'VFC'); id_ = name.split('.')[0]; k = next((m for p, m in RULE if id_.startswith(p)), None)
    if k is None: print('NO MATERIAL', id_); k = 'end'
    cutm = 'section' if k == 'wound' else 'foilcut' if k == 'foil' else k if k in ('g10', 'band', 'resin') else 'cut'
    o = mesh(name, UP(V), F, [M[k].m, M[cutm].m], C.astype(int))
    if k == 'wound':
        r1, r2, z1, z2 = COIL[id_]; tn = TURNS.get(id_[5:7]) or TURNS.get(id_[5:]); u = (V[:, 2]-z1)/(z2-z1)*tn[0]; v = (np.hypot(V[:, 0], V[:, 1])-r1)/(r2-r1)*tn[1]; n = np.cross(V[F[:, 1]]-V[F[:, 0]], V[F[:, 2]]-V[F[:, 0]]); n /= np.linalg.norm(n, axis=1)[:, None]+1e-20
        uv = np.stack([u[F], v[F]], -1); flat = abs(n[:, 2]) > .9; barrel = ~flat & ~C; uv[flat, :, 0] = .5; uv[barrel, :, 1] = .5; ly = o.data.uv_layers.new(name='turns'); ly.data.foreach_set('uv', uv.astype('f4').ravel())

say('solids in')
# ---------------------------------------------------------------- the person, under a blanket
B = json.load(open(HERE+'/page/src/body.json')); f = np.frombuffer(base64.b64decode(B['v']), '<u2').reshape(-1, 3)/65535; V = np.array(B['lo'])+f*(np.array(B['hi'])-np.array(B['lo'])); F = np.frombuffer(base64.b64decode(B['f']), '<u2').reshape(-1, 3)
skin = Mat('skin', (.55, .31, .21), 0., .5, 0, Subsurface_Weight=.15); sock = Mat('socks', (.030, .034, .045), 0., .95, 0); sock.bump(sock.mth('SINE', sock.mth('MULTIPLY', sock.noise(1, 0), 1.)), .0001)
body = mesh('person', UP(V), F, [skin.m, sock.m], (V[F].mean(1)[:, 2] > 1.42).astype(int), 80); s = body.modifiers.new('s', 'SUBSURF'); s.levels = 1; s.render_levels = 2
print('person', V.min(0), V.max(0), len(V))
if O.get('blanket', '1') == '1':
    b_ = np.load(HERE+'/renders/blanket.npz'); me2 = bpy.data.meshes.new('blanket'); me2.from_pydata(b_['v'].tolist(), [], b_['f'].tolist()); me2.update(); bl = bpy.data.objects.new('blanket', me2); sc.collection.objects.link(bl)      # renders/blanket.py
    for p in me2.polygons: p.use_smooth = True
    bl.modifiers.new('t', 'SOLIDIFY').thickness = .004; s = bl.modifiers.new('s', 'SUBSURF'); s.levels = 0; s.render_levels = 2
    wool = Mat('blanket', (.03, .07, .12), 0., .95, 0, Sheen_Weight=.05); wv = wool.noise(700, 2, (1, .3, 1)); wool.mixc(wool.noise(5, 5), (.022, .058, .105), (.036, .082, .135)); wool.bump(wv, .0014); me2.materials.clear(); me2.materials.append(wool.m)

say('person in')
bpy.ops.mesh.primitive_cube_add(size=1, location=(0, -1.55, -.171)); pad = bpy.context.object; pad.scale = (.40, 3.6, .044); bpy.ops.object.transform_apply(scale=True); bv = pad.modifiers.new('b', 'BEVEL'); bv.width = .012; bv.segments = 4; vinyl = Mat('mattress', (.020, .022, .026), 0., .42, 0); vinyl.rough(vinyl.noise(7, 6), .34, .56); vinyl.bump(vinyl.noise(330, 2), .0003); pad.data.materials.append(vinyl.m); [setattr(p, 'use_smooth', True) for p in pad.data.polygons]; pad.data.set_sharp_from_angle(angle=math.radians(50))
# ---------------------------------------------------------------- the hall
def box(name, c, s, m):
    bpy.ops.mesh.primitive_cube_add(size=1, location=c); o = bpy.context.object; o.scale = s; o.name = name; o.data.materials.append(m); return o
fl = Mat('sealed concrete', (.13, .13, .125), 0., .3, 0, Coat_Weight=.25, Coat_Roughness=.2); c1 = fl.noise(1.7, 12, (1, 1, 1), .70, .2); c2 = fl.noise(55, 6, (1, 1, 1), .75); big = fl.mixc(fl.ramp(c1, 0., 1., .3, .7), (.066, .066, .064), (.125, .121, .114), None); fl.mixc(fl.ramp(c2, 0., .55, .52, .66), big, (.055, .054, .052)); fl.rough(fl.noise(4.5, 10, (1, 1, 1), .70), .20, .46); fl.bump(c2, .0006)
bpy.ops.mesh.primitive_plane_add(size=60, location=(0, 0, FLOOR)); bpy.context.object.data.materials.append(fl.m)
joint = Mat('joint', (.012, .012, .012), 0., .8, 0)
for i in range(-4, 6): box('joint', (0, i*3.2+1.1, FLOOR+.0006), (40, .009, .0012), joint.m); box('joint', (i*3.2-.9, 0, FLOOR+.0006), (.009, 40, .0012), joint.m)
wall = Mat('hall wall', (.075, .085, .095), 0., .55, 0); sp = wall.n('ShaderNodeSeparateXYZ'); wall.L.new(wall.co((50, 1, 1)), sp.inputs[0]); wall.bump(wall.mth('PINGPONG', sp.outputs[0], .16), .10); girder = Mat('girder', (.03, .05, .065), .0, .5, 0); box('back', (3, 11, 3), (50, .3, 12), wall.m); box('side', (15, 0, 3), (.3, 40, 12), wall.m)
for i in range(-3, 6): box('col', (i*3.1+.6, 10.4, 2), (.32, .4, 10), girder.m)
box('rail', (3, 9.9, 3.9), (50, .35, .5), girder.m)
def glow(name, c, s, col, e): m = bpy.data.materials.new(name); m.use_nodes = True; nt = m.node_tree; nt.nodes.clear(); em = nt.nodes.new('ShaderNodeEmission'); em.inputs[0].default_value = (*col, 1); em.inputs[1].default_value = e; nt.links.new(em.outputs[0], nt.nodes.new('ShaderNodeOutputMaterial').inputs[0]); return box(name, c, s, m)
for i in range(-3, 6): glow('window', (i*3.1+2.15, 10.8, 3.0), (1.5, .05, .55), (.30, .48, .80), .16)
for i, x in enumerate((-4.4, 3.2, 6.3, 9.0)): glow('lamp', (x, 9.6, 1.35+.1*i), (.16, .1, .10), (1., .60, .26), 9)
y_line = paint('floor line', (.55, .36, .03), .5); box('line', (0, 2.6, FLOOR+.0008), (30, .09, .0016), y_line.m)
def area(name, p, t, size, e, col, sy=None):
    l = bpy.data.lights.new(name, 'AREA'); l.energy = e; l.color = col; l.size = size; l.shape = 'RECTANGLE'; l.size_y = sy or size; o = bpy.data.objects.new(name, l); o.location = p; o.rotation_euler = (mathutils.Vector(t)-mathutils.Vector(p)).to_track_quat('-Z', 'Y').to_euler(); sc.collection.objects.link(o); return o
g = float(O.get('key', '900')); area('strong', (-4.6, -2.6, 2.7), (-.45, -.1, .05), 1.5, g, (1., .93, .84), 2.2); area('weak', (3.6, 4.2, 2.9), (0, 0, .4), 2.2, g*.35, (.62, .78, 1.), 1.2)
area('wash', (3, 7.6, 7.5), (3, 11, 1.2), 24, g*.24, (.50, .68, 1.), .4); area('strip', (0., -.6, 4.8), (0, 0, 0), .35, g*.22, (.92, .96, 1.), 5.5); area('card', (5.0, -4.6, 2.1), (0, -.9, .2), 1.0, g*.085, (.86, .93, 1.), 3.0)      # something for the front plate to mirror
sc.world = bpy.data.worlds.new('w'); sc.world.use_nodes = True; sc.world.node_tree.nodes['Background'].inputs[0].default_value = (.10, .15, .24, 1); sc.world.node_tree.nodes['Background'].inputs[1].default_value = .10

# ---------------------------------------------------------------- the lens
cam = bpy.data.cameras.new('cam'); o = bpy.data.objects.new('cam', cam); sc.collection.objects.link(o); sc.camera = o
p = mathutils.Vector(tuple(map(float, O.get('at', '-5.3,-5.3,1.05').split(',')))); t = mathutils.Vector(tuple(map(float, O.get('to', '.32,-.62,.20').split(',')))); o.location = p; o.rotation_euler = (t-p).to_track_quat('-Z', 'Y').to_euler(); cam.lens = float(O.get('lens', '45.5'))
cam.dof.use_dof = True; fo = mathutils.Vector(tuple(map(float, O.get('focus', '-.62,-.55,.15').split(',')))); cam.dof.focus_distance = (fo-p).dot((t-p).normalized()); cam.dof.aperture_fstop = float(O.get('f', '3.2'))
R = sc.render; R.engine = 'CYCLES'; cy = sc.cycles; cy.device = 'CPU'; cy.samples = samples; cy.use_adaptive_sampling = True; cy.adaptive_threshold = .015; cy.use_denoising = O.get('dn', '1') == '1'; cy.denoiser = 'OPENIMAGEDENOISE'; cy.max_bounces = 7; cy.diffuse_bounces = 3; cy.glossy_bounces = 5; cy.sample_clamp_indirect = 6; cy.caustics_reflective = cy.caustics_refractive = False
R.threads_mode = 'FIXED'; R.threads = threads; asp = float(O.get('asp', '.625')); R.resolution_x, R.resolution_y, R.resolution_percentage = width, int(width*asp), 100; sc.view_settings.view_transform = 'AgX'; sc.view_settings.look = 'AgX - Medium High Contrast'; sc.view_settings.exposure = float(O.get('ev', '0')); R.image_settings.file_format = 'PNG'; R.filepath = out; R.use_persistent_data = False
if len(pos) > 3: x0, x1, y0, y1 = map(float, pos[3].split(',')); R.use_border = True; R.use_crop_to_border = True; R.border_min_x, R.border_max_x, R.border_min_y, R.border_max_y = x0, x1, y0, y1
if O.get('blend'): bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath(O['blend']), compress=True)
say('render starts')
if samples: bpy.ops.render.render(write_still=True)
say('done')
