"""The photographs of the dense machine. Blender 4.2, Cycles.
blender -b -P dense/scene.py -- out.png width samples key=value ...
  src=export or export/cut   shot=hero|cutaway|exploded|close1..close4|samples   only=sub1,sub2   not=sub3
  at=x,y,z to=x,y,z focus=x,y,z (metres, Blender axes: x right, y away from the patient end, z up)   lens= f= asp= ev= threads= border=x0,x1,y0,y1
All shapes come from the exports (closed solids, mm). The room, the lamps and the lens are the only things made here."""
import bpy, sys, os, glob, json, math, time, numpy as np
from mathutils import Vector, Matrix
HERE = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[sys.argv.index('--')+1:]
O = dict(x.split('=', 1) for x in argv if '=' in x); pos = [x for x in argv if '=' not in x]
out = os.path.abspath(pos[0]); width = int(pos[1]) if len(pos) > 1 else 900; samples = int(pos[2]) if len(pos) > 2 else 32
SPEC = [(q.split('@')+['', '', ''])[:4] for q in O.get('shot', 'cutaway').split(',')]; SHOTS = [q[0] for q in SPEC]; SHOT = SHOTS[0]; T0 = time.time()
def say(*x): print('pic %4.0f s' % (time.time()-T0), *x, flush=True)
bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene
FLOOR = -1.06

# ----------------------------------------------------------------------- the lens for each picture: at, to, lens, f, focus, aspect
VIEWS = dict(                                                         # at, to, lens, f, focus, aspect
    hero=((-3.35, -5.35, .62), (.12, -1.15, -.02), 33, 8., (-.4, -1.1, .1), .625), cutaway=((-3.9, -3.9, .49), (.134, -.225, .04), 48, 8., (-.82, -.85, .1), .625), exploded=((-17., -14.5, 5.6), (-.8, .2, -.35), 60, 8., (-1.2, -.5, 0), .5625),
    close1=((-1.215, -.655, .0), (-.815, -.615, -.420), 100, 16., (-.815, -.61, -.40), .75),                                                       # through the wall: room air to 4 K in 216 mm
    close2=((-2.1, -2.3, 1.75), (-.02, .06, 1.16), 50, 8., (.0, -.05, 1.15), .75), close3=((-1.75, -1.75, .42), (-.36, -.50, .02), 55, 8., (-.42, -.6, .05), .75), close4=((-1.35, -2.75, .42), (.05, -.80, -.03), 45, 8., (0, -.85, 0), .75),
    samples=((-.05, -1.95, -.10), (0, -.33, -1.0), 50, 11., (0, -.35, -.98), .5))

# ======================================================================= materials
class Mat:
    """A Principled surface plus a few short-hands for the nodes. Every length is in metres."""
    def __init__(s, name, col, metal=0., rough=.4, bevel=1., **k):
        s.m = bpy.data.materials.new(name); s.m.use_nodes = True; s.t = s.m.node_tree; s.L = s.t.links; s.b = s.t.nodes['Principled BSDF']; s.nrm = None; s.memo = {}; s.col = col
        s.set('Base Color', (*col, 1)); s.set('Metallic', metal); s.set('Roughness', rough)
        for q, v in k.items(): s.set(q.replace('_', ' '), v)
        if bevel and O.get('bevel', '1') == '1':                      # soft edges: the radius follows the wall thickness of the part (custom property "bev")
            n = s.n('ShaderNodeBevel'); n.samples = int(O.get('bevsamples', '4')); s.L.new(s.mth('MULTIPLY', s.mth('MINIMUM', s.prop('bmax'), s.mth('MAXIMUM', s.prop('bev'), s.mth('MULTIPLY', s.pixel(), .55))), bevel), n.inputs['Radius']); s.nrm = n.outputs[0]; s.L.new(s.nrm, s.b.inputs['Normal'])
    def set(s, q, v):
        i = s.b.inputs[q]
        if isinstance(v, bpy.types.NodeSocket): s.L.new(v, i)
        else: i.default_value = v
        return s
    def n(s, k, **p):
        x = s.t.nodes.new(k)
        for q, v in p.items(): setattr(x, q, v)
        return x
    def prop(s, name, vec=False):                                     # a number or a direction stored on the object
        if name not in s.memo: s.memo[name] = s.n('ShaderNodeAttribute', attribute_type='OBJECT', attribute_name=name)
        return s.memo[name].outputs['Vector' if vec else 'Fac']
    def rnd(s):
        if 'rnd' not in s.memo: s.memo['rnd'] = s.n('ShaderNodeObjectInfo')
        return s.memo['rnd'].outputs['Random']
    def mth(s, op, x, y=None, z=None):
        q = s.n('ShaderNodeMath', operation=op)
        for i, v in enumerate((x, y, z)):
            if v is None: continue
            if isinstance(v, (int, float)): q.inputs[i].default_value = v
            else: s.L.new(v, q.inputs[i])
        return q.outputs[0]
    def vec(s, op, x, y=None, scale=None):
        q = s.n('ShaderNodeVectorMath', operation=op)
        for i, v in enumerate((x, y)):
            if v is None: continue
            if isinstance(v, tuple): q.inputs[i].default_value = v
            else: s.L.new(v, q.inputs[i])
        if scale is not None:
            if isinstance(scale, (int, float)): q.inputs[3].default_value = scale
            else: s.L.new(scale, q.inputs[3])
        return q.outputs[1] if op in ('DOT_PRODUCT', 'LENGTH', 'DISTANCE') else q.outputs[0]
    def co(s):
        if 'co' not in s.memo: s.memo['co'] = s.n('ShaderNodeTexCoord')
        return s.memo['co'].outputs['Object']
    def cyl(s):
        """cylinder coordinates about the part's own axis of revolution: radius, height, arc length, direction round the axis"""
        if 'cyl' not in s.memo:
            a = s.prop('ax', True); d = s.vec('SUBTRACT', s.co(), s.prop('ce', True)); h = s.vec('DOT_PRODUCT', d, a); rv = s.vec('SUBTRACT', d, s.vec('SCALE', a, scale=h)); r = s.vec('LENGTH', rv); t = s.vec('NORMALIZE', s.vec('CROSS_PRODUCT', a, rv))
            u = s.prop('au', True); w = s.vec('CROSS_PRODUCT', a, u); th = s.mth('ARCTAN2', s.vec('DOT_PRODUCT', rv, w), s.vec('DOT_PRODUCT', rv, u)); s.memo['cyl'] = (r, h, s.mth('MULTIPLY', th, s.prop('rad')), t)
        return s.memo['cyl']
    def xyz(s, x, y=0., z=0.):
        q = s.n('ShaderNodeCombineXYZ')
        for i, v in enumerate((x, y, z)):
            if isinstance(v, (int, float)): q.inputs[i].default_value = v
            else: s.L.new(v, q.inputs[i])
        return q.outputs[0]
    def noise(s, size, detail=5, v=None, rough=.55, dist=0., col=False):   # size = metres per blob
        x = s.n('ShaderNodeTexNoise'); x.inputs['Scale'].default_value = 1/size; x.inputs['Detail'].default_value = detail; x.inputs['Roughness'].default_value = rough; x.inputs['Distortion'].default_value = dist
        if v is None or isinstance(v, tuple):
            c = s.co()
            if v: c = s.vec('MULTIPLY', c, v)
            c = s.vec('ADD', c, s.vec('SCALE', (7., 3., 5.), scale=s.rnd()))          # no two parts alike
        else: c = v
        s.L.new(c, x.inputs['Vector']); return x.outputs[1 if col else 0]
    def ramp(s, f, lo, hi, a=.35, b=.65):
        r = s.n('ShaderNodeMapRange')
        for i, v in enumerate((None, a, b, lo, hi)):
            if v is not None: r.inputs[i].default_value = v
        s.L.new(f, r.inputs[0]); return r.outputs[0]
    def rough(s, f, lo, hi, a=.35, b=.65): return s.set('Roughness', s.ramp(f, lo, hi, a, b))
    def mix(s, f, c1, c2, sock='Base Color'):
        m = s.n('ShaderNodeMix', data_type='RGBA')
        if isinstance(f, (int, float)): m.inputs[0].default_value = f
        else: s.L.new(f, m.inputs[0])
        for i, c in ((6, c1), (7, c2)):
            if isinstance(c, tuple): m.inputs[i].default_value = (*c, 1)
            else: s.L.new(c, m.inputs[i])
        if sock: s.L.new(m.outputs[2], s.b.inputs[sock])
        return m.outputs[2]
    def dist(s):
        if 'cam' not in s.memo: s.memo['cam'] = s.n('ShaderNodeCameraData')
        return s.memo['cam'].outputs['View Distance']
    def lod(s, size):                                                 # 1 near, 0 where the mark is smaller than two pixels: no glitter, no blotches from the denoiser
        return s.ramp(s.mth('DIVIDE', s.pixel(), size), 1., 0., .24, .64)
    def pixel(s):                                                     # width of one picture point at this distance, metres; scene['px'] is set for every picture
        if 'px' not in s.memo: s.memo['px'] = s.mth('MULTIPLY', s.dist(), s.n('ShaderNodeAttribute', attribute_type='VIEW_LAYER', attribute_name='px').outputs['Fac'])
        return s.memo['px']
    def bump(s, h, dist, strength=1., size=None):
        x = s.n('ShaderNodeBump'); x.inputs['Distance'].default_value = dist; x.inputs['Strength'].default_value = strength
        if size: s.L.new(s.mth('MULTIPLY', s.lod(size), strength), x.inputs['Strength'])
        s.L.new(h, x.inputs['Height'])
        if s.nrm: s.L.new(s.nrm, x.inputs['Normal'])
        s.nrm = x.outputs[0]; s.L.new(s.nrm, s.b.inputs['Normal']); return s
    def grain(s, aniso, d):                                           # stretch the highlights across the tool marks
        t = s.n('ShaderNodeVectorTransform', vector_type='VECTOR', convert_from='OBJECT', convert_to='WORLD'); s.L.new(d, t.inputs[0]); s.L.new(t.outputs[0], s.b.inputs['Tangent']); return s.set('Anisotropic', aniso)

def metal(name, col, r0, r1, marks='none', depth=.000008, cloud=.35, aniso=0., bevel=1., dark=.90, warm=0.):
    """bare metal. Marks: lathe = rings about the axis, roll = lines along the rolling direction (round the drum), mill = arcs, none = fine blasting"""
    m = Mat(name, col, 1., r0, bevel); c = m.noise(cloud, 2.5, None, .5, .5); f = m.noise(.02, 3, None, .5); r, h, a, t = m.cyl()
    if marks == 'lathe': g = m.noise(.00055, 3, m.xyz(m.mth('ADD', r, h), m.mth('MULTIPLY', a, .004)), .75); m.grain(aniso, t)
    elif marks == 'roll': g = m.noise(.0011, 4, m.xyz(m.mth('ADD', r, h), m.mth('MULTIPLY', a, .012)), .7); m.grain(aniso, t)
    elif marks == 'mill': g = m.noise(.0009, 3, (1., .02, 1.), .6)
    else: g = m.noise(.0007, 3)
    w = m.noise(.014, 3, m.xyz(m.mth('ADD', r, h), m.mth('MULTIPLY', a, .02)), .6) if marks in ('lathe', 'roll') else f                      # broad streaks, seen from afar
    ro = m.mth('ADD', m.mth('ADD', m.ramp(c, r0, r1, .25, .75), m.mth('MULTIPLY', m.ramp(g, -.05, .05), m.lod(.001))), m.ramp(w, -.03, .035)); m.set('Roughness', m.mth('ADD', ro, m.mth('MULTIPLY', m.mth('SUBTRACT', m.rnd(), .5), .06)))
    base = m.mix(m.ramp(c, 0., 1., .25, .8), tuple(x*dark for x in col), tuple(min(1, x*1.04) for x in col))
    if warm: base = m.mix(m.mth('MULTIPLY', m.ramp(m.noise(.11, 3, None, .6), 0., 1., .52, .72), warm), base, (col[0]*.80, col[1]*.64, col[2]*.47))
    return m.bump(g, depth, 1., .001)

def paint(name, col, r=.30, peel=.000010, coat=.5, wear=0.):
    m = Mat(name, col, 0., r, 1., Coat_Weight=coat, Coat_Roughness=.07); c = m.noise(.12, 6); m.rough(c, r-.05, r+.12); base = m.mix(m.ramp(c, 0., 1.), tuple(x*.93 for x in col), col, None if wear else 'Base Color'); bv = m.nrm
    if wear and bv:                                                   # paint rubbed off to steel on the corners, in patches
        g = m.n('ShaderNodeNewGeometry'); e = m.ramp(m.vec('DOT_PRODUCT', bv, g.outputs['True Normal']), 1., 0., .80, .985); w = m.mth('MULTIPLY', m.mth('MULTIPLY', e, m.ramp(m.noise(.022, 4, None, .65), 0., 1., .50, .58)), wear); m.mix(w, base, (.34, .33, .31)); m.set('Metallic', w)
    elif wear: m.set('Base Color', base)
    m.bump(m.noise(.0035, 2), peel*4, 1., .0035); return m

def plastic(name, col, r=.35, grain=.00001, **k):
    m = Mat(name, col, 0., r, 1., **k)
    if not grain: return m
    m.rough(m.noise(.05, 6), r-.05, r+.10); return m.bump(m.noise(.0009, 3), grain, 1., .0009)

def foil():
    """crumpled aluminised film: every facet is a flat tilted at random, with sharp folds between, at two sizes"""
    m = Mat('foil', (.95, .95, .96), 1., .07, 0); w = m.vec('ADD', m.co(), m.vec('SCALE', m.noise(.06, 3, None, .5, 0, True), scale=.035)); hs = []
    for size, amp in ((.045, 1.), (.014, .55)):
        v = m.n('ShaderNodeTexVoronoi', feature='F1'); v.inputs['Scale'].default_value = 1/size; m.L.new(w, v.inputs['Vector']); tilt = m.vec('SUBTRACT', v.outputs['Color'], (.5, .5, .5)); d = m.vec('SUBTRACT', w, v.outputs['Position']); hs.append(m.mth('MULTIPLY', m.vec('DOT_PRODUCT', tilt, d), amp))
    m.bump(m.mth('ADD', *hs), .55, .8); m.rough(m.noise(.04, 4), .04, .12); return m

def foilcut():
    m = Mat('foil edge', (.6, .6, .6), .8, .3, 0); r, h, a, t = m.cyl(); g = m.noise(.0011, 2, m.xyz(m.mth('ADD', r, m.mth('MULTIPLY', h, 1.0)), 0, m.mth('MULTIPLY', a, .02)), .8); m.mix(m.ramp(g, 0., 1., .45, .55), (.035, .035, .04), (.97, .97, .98)); return m.bump(g, .0006, 1., .0011)

def net():
    m = Mat('net', (.80, .80, .78), 0., .8, 0, Sheen_Weight=.3); w = m.noise(.001, 2, (1., .15, 1.)); m.mix(m.ramp(w, 0., 1., .4, .6), (.50, .50, .49), (.84, .84, .82)); return m.bump(w, .0002, 1., .001)

def winding(cut):
    """a wound block: wires at their pitch, 1.9 mm along the coil by 1.3 mm per layer, under resin; "wind" = 1 on blocks, 0 on single wires"""
    m = Mat('winding '+('section' if cut else 'skin'), (.8, .4, .25), 1., .3, 0 if cut else 1., Coat_Weight=.15 if cut else .55, Coat_Roughness=.08); r, h, a, t = m.cyl(); cl = m.noise(.05, 6, None, .65, .5); e = []
    for x, p in ((h, .0019), (r, .0013)): q = m.mth('FRACT', m.mth('ADD', m.mth('DIVIDE', x, p), 1000.)); e.append(m.mth('SUBTRACT', .5, m.mth('ABSOLUTE', m.mth('SUBTRACT', q, .5))))
    if cut: d = m.mth('MINIMUM', *e); core = m.mth('MULTIPLY', m.ramp(d, 0., 1., .27, .33), m.prop('wind')); wire = m.mix(core, (.96, .50, .30), (.50, .42, .38), None)
    else:                                                             # skin: only the direction that runs across the wires shows
        n = m.n('ShaderNodeVectorTransform', vector_type='NORMAL', convert_from='WORLD', convert_to='OBJECT'); g = m.n('ShaderNodeNewGeometry'); m.L.new(g.outputs['True Normal'], n.inputs[0]); flat = m.ramp(m.mth('ABSOLUTE', m.vec('DOT_PRODUCT', n.outputs[0], m.prop('ax', True))), 0., 1., .6, .8)
        d = m.mth('ADD', m.mth('MULTIPLY', e[1], flat), m.mth('MULTIPLY', e[0], m.mth('SUBTRACT', 1., flat))); wire = m.mix(m.ramp(cl, 0., 1., .3, .7), (.56, .20, .085), (.88, .40, .22), None)
    d = m.mth('ADD', d, m.mth('MULTIPLY', m.mth('SUBTRACT', 1., m.prop('wind')), .5)); cop = m.ramp(d, 0., 1., .05, .13); m.mix(cop, (.20, .075, .02), wire); m.set('Metallic', m.ramp(cop, .15, 1., 0., 1.)); m.rough(cl, .20, .36, .3, .7)
    if not cut: m.grain(.4, t); m.bump(m.ramp(d, 0., 1., .0, .35), .00035, 1., .0016)
    return m

def copper(name, c0, c1, r0, r1, kind='bar'):
    m = Mat(name, c1, 1., r0, 1.); c = m.noise(.07, 6, None, .65, .5); m.mix(m.ramp(c, 0., 1., .35, .72), c0, c1); m.rough(c, r0, r1)
    if kind == 'bar': m.bump(m.noise(.0012, 3, (1., .05, 1.)), .00001, 1., .0012)
    if kind == 'braid': m = weave(m, .0022, .0007)
    return m

def weave(m, pitch, depth):
    """over-under weave at 45 degrees, laid on by the face direction (no uv needed); five wires to a strand"""
    p = m.n('ShaderNodeSeparateXYZ'); m.L.new(m.co(), p.inputs[0]); X, Y, Z = p.outputs; tc = m.memo['co']; nn = m.n('ShaderNodeSeparateXYZ'); m.L.new(m.vec('ABSOLUTE', tc.outputs['Normal']), nn.inputs[0]); k = math.pi/pitch; tot = wsum = None; M_ = m.mth
    for (u, v), nw in (((Y, Z), nn.outputs[0]), ((X, Z), nn.outputs[1]), ((X, Y), nn.outputs[2])):
        p1, p2 = M_('MULTIPLY', M_('ADD', u, v), k*.707), M_('MULTIPLY', M_('SUBTRACT', u, v), k*.707); s1, s2 = M_('SINE', p1), M_('SINE', p2); over = M_('GREATER_THAN', M_('MULTIPLY', s1, s2), 0.); a1, a2 = M_('POWER', M_('ABSOLUTE', s1), .5), M_('POWER', M_('ABSOLUTE', s2), .5); un = M_('SUBTRACT', 1., over)
        wv = M_('ADD', M_('MULTIPLY', a1, over), M_('MULTIPLY', a2, un)); wires = M_('ABSOLUTE', M_('SINE', M_('MULTIPLY', M_('ADD', M_('MULTIPLY', over, p2), M_('MULTIPLY', un, p1)), 5.))); wv = M_('MULTIPLY', wv, M_('ADD', .78, M_('MULTIPLY', wires, .22))); w = M_('POWER', nw, 6.); q = M_('MULTIPLY', wv, w)
        tot = q if tot is None else M_('ADD', tot, q); wsum = w if wsum is None else M_('ADD', wsum, w)
    h = M_('DIVIDE', tot, M_('MAXIMUM', wsum, .0001)); m.mix(m.ramp(h, 0., 1., .1, .8), tuple(.28*x for x in m.col), m.col); m.set('Roughness', m.ramp(h, .46, .26, 0., 1.)); return m.bump(h, depth, 1., pitch*2)

def weld():
    """a TIG bead: ripples like laid coins, straw and blue at the toes"""
    m = Mat('weld', (.62, .60, .57), 1., .24, 0); r, h, a, t = m.cyl(); ring = m.prop('ring'); s = m.mth('ADD', m.mth('MULTIPLY', a, ring), m.mth('MULTIPLY', h, m.mth('SUBTRACT', 1., ring))); x = m.mth('MULTIPLY', m.mth('ADD', h, m.mth('SUBTRACT', r, m.prop('rad'))), ring)
    q = m.mth('ADD', m.mth('DIVIDE', s, .0026), m.mth('MULTIPLY', m.mth('MULTIPLY', x, x), 22000.)); q = m.mth('ADD', q, m.mth('MULTIPLY', m.noise(.012, 3), .8)); w = m.mth('POWER', m.mth('FRACT', m.mth('ADD', q, 5000.)), 1.6); m.bump(w, .0007, 1., .0026)
    c = m.noise(.03, 4, None, .6, .6); hue = m.n('ShaderNodeValToRGB'); e = hue.color_ramp.elements; e[0].position = .30; e[0].color = (.34, .36, .46, 1); e[1].position = .72; e[1].color = (.66, .64, .61, 1); k = e.new(.44); k.color = (.52, .36, .24, 1); k = e.new(.54); k.color = (.64, .55, .38, 1); m.L.new(c, hue.inputs[0]); m.set('Base Color', hue.outputs[0]); m.rough(c, .30, .20); return m

def cast():
    m = Mat('cast steel', (.30, .295, .285), 1., .5, 1.6); c = m.noise(.05, 6, None, .65); m.mix(m.ramp(c, 0., 1.), (.17, .165, .16), (.32, .31, .30)); m.rough(c, .42, .62); return m.bump(m.noise(.0022, 5, None, .7), .00025, 1., .0022)

def sawn(name, col, r0=.24, r1=.40, dark=.72):
    """a face straight from the band saw: marks 1 mm apart, a brighter burr on every edge, darker bands where the blade wandered"""
    m = Mat(name, col, 1., r0, 1.); g = m.n('ShaderNodeNewGeometry'); q = m.n('ShaderNodeSeparateXYZ'); m.L.new(g.outputs['Position'], q.inputs[0]); r = m.mth('SQRT', m.mth('ADD', m.mth('MULTIPLY', q.outputs[0], q.outputs[0]), m.mth('MULTIPLY', q.outputs[2], q.outputs[2])))
    u = m.mth('ADD', m.mth('ADD', q.outputs[1], m.mth('MULTIPLY', r, .22)), m.mth('MULTIPLY', m.noise(.05, 2), .0022)); saw = m.mth('FRACT', m.mth('ADD', m.mth('DIVIDE', u, .001), 9000.)); jit = m.noise(.0014, 3, m.xyz(u, m.mth('MULTIPLY', r, .03)), .6); band = m.noise(.011, 3, m.xyz(u, m.mth('MULTIPLY', r, .05)), .6)
    h = m.mth('ADD', m.mth('MULTIPLY', m.mth('PINGPONG', saw, .5), 1.2), m.mth('MULTIPLY', jit, .9)); edge = m.ramp(m.vec('DOT_PRODUCT', m.nrm, g.outputs['True Normal']), 1., 0., .72, .985) if m.nrm else 0.
    base = m.mix(m.ramp(band, 0., 1., .3, .7), tuple(x*dark for x in col), col, None); m.mix(edge, base, tuple(min(1., x*1.25) for x in col)); m.set('Roughness', m.mth('SUBTRACT', m.mth('ADD', m.ramp(band, r0, r1, .3, .7), m.mth('MULTIPLY', m.ramp(jit, -.06, .06), m.lod(.0014))), m.mth('MULTIPLY', edge, .10) if m.nrm else 0.)); return m.bump(h, .00009, 1., .0012)

def vessel_paint():
    """the magnet's gloss white skin: chipped to bare steel along the saw cut, with the two black pen lines the saw followed"""
    m = paint('gloss white, chipped at the cut', (.83, .83, .80), .28, coat=.7); g = m.n('ShaderNodeNewGeometry'); q = m.n('ShaderNodeSeparateXYZ'); m.L.new(g.outputs['Position'], q.inputs[0]); n1 = m.noise(.016, 4, None, .65); wob = m.noise(.25, 2); D = []
    for a, sg in ((125., -1.), (213., 1.)):
        c, si = math.cos(math.radians(a)), math.sin(math.radians(a)); D.append((m.mth('MULTIPLY', m.mth('SUBTRACT', m.mth('MULTIPLY', q.outputs[2], c), m.mth('MULTIPLY', q.outputs[0], si)), sg), m.mth('ADD', m.mth('MULTIPLY', q.outputs[0], c), m.mth('MULTIPLY', q.outputs[2], si))))      # distance from the cut plane, distance out along it
    chip = line = None
    for d, along in D:
        on = m.mth('GREATER_THAN', along, .1); x = m.mth('MULTIPLY', m.mth('GREATER_THAN', m.mth('SUBTRACT', m.ramp(n1, .0, .013, .42, .72), m.mth('ABSOLUTE', d)), 0.), on); y = m.mth('MULTIPLY', m.mth('LESS_THAN', m.mth('ABSOLUTE', m.mth('SUBTRACT', m.mth('ADD', d, m.mth('MULTIPLY', wob, .006)), .026)), .0014), on)
        chip = x if chip is None else m.mth('MAXIMUM', chip, x); line = y if line is None else m.mth('MAXIMUM', line, y)
    pen = m.mix(line, (.83, .83, .80), (.012, .012, .014), None); m.mix(chip, pen, (.52, .51, .50)); m.set('Metallic', chip); m.set('Coat Weight', m.mth('MULTIPLY', m.mth('SUBTRACT', 1., chip), .7)); return m

def speckle(name, a, b, size, v=(1., 1., 1.), r=.4, coat=.3, depth=.00002, **k):
    m = Mat(name, a, 0., r, 1., Coat_Weight=coat, Coat_Roughness=.12, **k); c = m.noise(size, 4, v, .6); m.mix(m.ramp(c, 0., 1., .35, .65), a, b); m.rough(m.noise(.05, 5), r-.06, r+.1); return m.bump(c, depth, 1., size)

def resin_dark():
    """the gradient coil's own look: thick glossy red-brown resin, a little mottled"""
    m = Mat('dark cast resin', (.10, .035, .015), 0., .15, 1., Coat_Weight=1., Coat_Roughness=.04); c = m.noise(.07, 5, None, .6, .6); m.mix(m.ramp(c, 0., 1., .3, .7), (.075, .025, .011), (.115, .041, .018)); m.rough(m.noise(.05, 5), .13, .20); return m.bump(m.noise(.012, 3), .0002)

def glow(name, col, e): m = Mat(name, tuple(.2*x for x in col), 0., .2, 0); m.set('Emission Color', (*col, 1)); return m.set('Emission Strength', e)

def screen():
    m = Mat('screen', (.01, .012, .015), 0., .08, 0, Coat_Weight=1., Coat_Roughness=.03); m.set('Emission Color', (.05, .22, .34, 1)); l = m.noise(.02, 1, (1., 1., .2)); m.set('Emission Strength', m.ramp(l, .05, 1.2, .50, .56)); return m

def label(): return Mat('label', (.80, .80, .80), 0., .5, 1.)          # plain: the builders put the words on as parts of their own (noise strokes here looked like scribble in rounds 1 to 3)

ALU = (.62, .63, .64); SST = (.40, .392, .378)
MAKE = dict(
    steel_rolled=lambda: metal('rolled 304L', SST, .24, .40, 'roll', .000010, .45, .45, warm=.30), steel_turned=lambda: metal('turned 316L', (.44, .432, .415), .16, .28, 'lathe', .000014, .3, .65, warm=.15), steel_ground=lambda: metal('ground steel', (.47, .465, .455), .10, .20, 'roll', .000004, .2, .45), steel_cast=cast, weld=weld,
    alu_sheet=lambda: metal('aluminium sheet', ALU, .24, .36, 'roll', .000008, .5, .35, dark=.92), alu_milled=lambda: metal('milled aluminium', ALU, .20, .32, 'mill', .000014, .2, dark=.9), foil=foil, net=net,
    copper_bar=lambda: copper('copper bar', (.66, .27, .14), (.90, .45, .27), .16, .34), copper_wind=lambda: winding(False), copper_braid=lambda: copper('copper braid', (.60, .25, .13), (.88, .44, .26), .2, .35, 'braid'), copper_tape=lambda: copper('copper tape', (.74, .33, .18), (.93, .49, .31), .12, .26, 'tape'),
    brass=lambda: metal('brass', (.80, .58, .26), .16, .28, 'lathe', .00001, .1, .5), bronze=lambda: metal('bronze', (.58, .36, .18), .24, .38, 'lathe', .00001, .1, .4),
    resin=lambda: speckle('cast resin', (.115, .048, .014), (.165, .073, .023), .06, r=.22, coat=.7), resin_dark=resin_dark, water=lambda: Mat('water', (.93, .97, .98), 0., .0, 0, Transmission_Weight=1., IOR=1.333), pvc_yellow=lambda: plastic('yellow-green jacket', (.36, .40, .035), .36), plywood=lambda: speckle('plywood', (.42, .28, .15), (.62, .46, .28), .02, (1., 1., .06), .55, .12, .0001), g10=lambda: speckle('glass epoxy', (.20, .165, .066), (.305, .255, .110), .0016, (1., .12, 1.), .35, .35, Subsurface_Weight=.10, Subsurface_Scale=.002), sglass=lambda: speckle('glass strap', (.56, .42, .18), (.76, .64, .38), .0012, (1., 1., .05), .33, .5, .00006),
    kapton=lambda: plastic('polyimide film', (.52, .19, .012), .16, .000004, Coat_Weight=.6, Coat_Roughness=.05), solder=lambda: metal('solder', (.66, .66, .67), .20, .34, 'none', .00002, .02), iron_shim=lambda: metal('shim iron', (.36, .36, .38), .26, .42, 'roll', .000008, .05, .3), bolt=lambda: metal('screws A4', (.45, .44, .42), .17, .30, 'lathe', .000006, .05, .4), bolt_black=lambda: metal('black oxide screws', (.055, .055, .06), .30, .42, 'none', .000005, .03),
    zinc=lambda: metal('zinc plate', (.66, .67, .70), .24, .40, 'none', .00001, .015, dark=.78), nickel=lambda: metal('nickel alloy', (.55, .51, .46), .18, .32, 'lathe', .00001, .1, .5), indium=lambda: metal('indium', (.74, .75, .78), .26, .40, 'none', .00002, .02),
    rubber=lambda: plastic('rubber', (.014, .014, .015), .62, .00003), pvc_black=lambda: plastic('black jacket', (.013, .013, .014), .36), pvc_red=lambda: plastic('red jacket', (.30, .014, .010), .36), pvc_blue=lambda: plastic('blue jacket', (.012, .055, .21), .36), pvc_green=lambda: plastic('green jacket', (.020, .115, .036), .38), cable_grey=lambda: plastic('grey jacket', (.23, .235, .24), .40), braided_hose=lambda: weave(Mat('stainless braid', (.46, .455, .44), 1., .3, 0), .0032, .0009),
    paint_white=lambda: paint('white paint', (.80, .80, .775), .28), paint_grey=lambda: paint('grey paint', (.27, .285, .295)), paint_dark=lambda: paint('dark paint', (.030, .033, .038)), paint_yellow=lambda: paint('yellow paint', (.50, .27, .018), .42, coat=.2, wear=.8), paint_red=lambda: paint('red paint', (.242, .013, .0097), .45, coat=.15, wear=.9), paint_blue=lambda: paint('blue paint', (.013, .045, .15), .42, coat=.2, wear=.9),
    plastic_white=lambda: plastic('moulded cover', (.72, .715, .695), .26, 0., Coat_Weight=.6, Coat_Roughness=.05, Subsurface_Weight=.05, Subsurface_Scale=.003), plastic_black=lambda: plastic('black moulding', (.016, .017, .018), .32), glass=lambda: Mat('glass', (.95, .97, .97), 0., .02, 0, Transmission_Weight=1., IOR=1.47), ceramic=lambda: plastic('ceramic', (.78, .74, .66), .20, .000004, Coat_Weight=.5), vinyl=lambda: plastic('vinyl', (.016, .020, .027), .42, .00005), foam=lambda: plastic('foam', (.36, .37, .38), .90, .0004), label=label, screen=screen,
    led_white=lambda: glow('white light', (.92, .96, 1.), 6.), led_blue=lambda: glow('blue light', (.10, .40, 1.), 6.), led_green=lambda: glow('green light', (.10, 1., .30), 4.),
    wood=lambda: speckle('wood', (.30, .17, .07), (.46, .29, .14), .012, (1., .05, 1.), .5, .1, .0001), concrete=lambda: speckle('concrete', (.26, .255, .245), (.38, .375, .36), .05, r=.7, coat=0., depth=.0004))
CUTSRC = 'cut' in O.get('src', 'export' if SHOT in ('hero', 'exploded') else 'export/cut')
STEEL = ('steel_', 'weld', 'iron_shim'); _M = {}
def mat(name):
    if name not in _M:
        if name in MAKE: _M[name] = MAKE[name]().m
        elif name == '#cut': _M[name] = sawn('sawn steel', (.56, .55, .53)).m
        elif name == '#foil': _M[name] = foilcut().m
        elif name == '#wind': _M[name] = winding(True).m
        elif name == '#copper': _M[name] = sawn('sawn copper', (.93, .50, .32), .18, .30, .80).m
        elif name == '#alu': _M[name] = sawn('sawn aluminium', (.80, .81, .82), .20, .32, .84).m
        elif name == '#vessel': _M[name] = vessel_paint().m
        elif name == '#helcut': _M[name] = sawn('sawn helium vessel', (.34, .285, .232), .24, .36, .80).m
        elif name == '#cloth': _M[name] = speckle('cloth in amber', (.16, .085, .028), (.24, .145, .055), .0012, (1., 1., .05), .30, .5, .00005).m
        elif name == '#shieldnet': _M[name] = Mat('net in the shade', (.12, .12, .118), 0., .85, 0).m
        elif name == '#seam': _M[name] = metal('dull solder and screws', (.115, .11, .105), .46, .58, 'none', .00002, .05).m
        elif name == '#shield': _M[name] = metal('shield aluminium, matt', (.255, .268, .285), .42, .52, 'roll', .000008, .5, .2, dark=.94).m
        elif name == '#shieldcut': _M[name] = sawn('sawn shield aluminium', (.36, .375, .40), .32, .44, .86).m
        elif name == '#helium': _M[name] = metal('helium vessel, brushed 316L', (.235, .19, .148), .24, .36, 'roll', .000012, .45, .55, warm=.25).m
        elif name == '#web': _M[name] = metal('machined former, dull', (.36, .345, .325), .34, .46, 'lathe', .000014, .3, .35, warm=.2).m
        elif name == '#wall': _M[name] = tarnished().m
        elif name == '#gradcu': _M[name] = copper('gradient copper', (.47, .205, .095), (.55, .25, .12), .25, .31, 'tape').m
        else: say('NO MATERIAL', name); _M[name] = MAKE['paint_grey']().m
    return _M[name]
def cutmat(name):
    if name.startswith(STEEL): return '#cut'
    if name.startswith('alu_'): return '#alu'
    if name == '#shield': return '#shieldcut'
    if name == '#helium': return '#helcut'
    if name == '#web': return '#cut'
    if name in ('#vessel', 'paint_white', 'paint_grey', 'paint_dark', 'paint_blue', 'paint_yellow', 'paint_red', 'zinc', 'bolt', 'bolt_black', 'nickel'): return '#cut'          # painted parts are steel under the paint
    return {'copper_wind': '#wind', 'copper_bar': '#copper', 'copper_tape': '#copper', '#gradcu': '#copper', 'foil': '#foil'}.get(name, name)

# ======================================================================= the exported solids
B = np.array([[1., 0, 0], [0, 0, -1], [0, 1, 0]]); B4 = np.eye(4); B4[:3, :3] = B
def axis_fit(V, F, C):
    """the line about which the surface turns best (n . (a x p + v) = 0), also when a quarter has been cut away; plus wall thickness 2V/A"""
    P = V[F].astype(float); n = np.cross(P[:, 1]-P[:, 0], P[:, 2]-P[:, 0]); A = np.linalg.norm(n, axis=1)+1e-18; vol = abs((P[:, 0]*n).sum()/6); t = 2*vol/(A.sum()/2); k = C == 0
    if k.sum() < 4: k[:] = True
    P, n, A = P[k].mean(1), n[k], A[k]; n = n/A[:, None]; c = (P*A[:, None]).sum(0)/A.sum(); P = P-c; L = np.linalg.norm(P, axis=1).max()+1e-9; P = P/L; J = np.c_[np.cross(P, n), n]; M = (J*A[:, None]).T@J/A.sum()
    S = M[:3, :3]-M[:3, 3:]@np.linalg.pinv(M[3:, 3:], rcond=1e-6)@M[3:, :3]; w, E = np.linalg.eigh(S); a = E[:, 0]; v = -np.linalg.pinv(M[3:, 3:], rcond=1e-6)@M[3:, :3]@a; q = np.cross(a, v); ce = c+q*L; d = (V-ce); r = np.linalg.norm(d-np.outer(d@a, a), axis=1)
    return a, ce, t, float(np.median(r)), float(w[0]/max(w[2], 1e-9))
def mesh(name, V, F, C, m, smooth=30.):
    """V in metres, Blender axes"""
    me = bpy.data.meshes.new(name); me.vertices.add(len(V)); me.vertices.foreach_set('co', V.astype('f4').ravel()); me.loops.add(3*len(F)); me.loops.foreach_set('vertex_index', F.astype('i4').ravel()); me.polygons.add(len(F)); me.polygons.foreach_set('loop_start', np.arange(0, 3*len(F), 3, dtype='i4'))
    me.materials.append(mat(m))
    if C.any(): me.materials.append(mat(cutmat(m))); me.polygons.foreach_set('material_index', C.astype('i4'))
    me.update(calc_edges=True); me.validate(); me.polygons.foreach_set('use_smooth', np.ones(len(me.polygons), bool)); me.set_sharp_from_angle(angle=math.radians(smooth)); return me
COL = bpy.data.collections.new('machine')                               # hung into the scene in one go: linking thousands one by one is slow
SUBS = {}                                                             # subsystem -> objects
def place(sub, id_, me, V, F, C, m, T):
    a, ce, t, rad, res = axis_fit(V, F, C); u = np.cross(a, (0, 0, 1.) if abs(a[2]) < .8 else (1., 0, 0)); u /= np.linalg.norm(u)
    P = dict(ax=a, ce=ce, au=u, rad=rad, bev=min(.0022, max(.00015, .16*t)), bmax=min(.006, .34*t), wind=1. if t > .006 and res < .03 else 0., ring=1. if rad > 3*t else 0.)
    for k, v in P.items(): me[k] = [float(x) for x in v] if hasattr(v, '__len__') else float(v)          # one set per shape, not per copy
    for i, M4 in enumerate(T):
        o = bpy.data.objects.new('%s/%s.%d' % (sub, id_, i), me); G = np.array(M4, float); G[:3, 3] /= 1000; o.matrix_world = Matrix((B4@G@B4.T).tolist()); COL.objects.link(o); SUBS.setdefault(sub, []).append(o)
import re
HIDE = O.get('hide', r'room/(ladder|skate|jack|steering|copper_roll|copper_core)|cables/(reel|cable_on_reel|core_.*_r7)' if SHOT == 'cutaway' else r'room/(toolbox|tray|box_handle|spanner|socket_|screwdriver|hammer|duct_tape|tape_core|skate|jack|steering|track_plate|copper_|strap_coil|ratchet|shackle|trolley|castor|pump|vacuum|hose_|gauge_|bucket|offcut|torch|reel|glove|crate|ladder|tripod|lamp_|spare|broom|dewar|ply_patch|joint_tape|bolt_m|washer_m|nut_m)' if SHOT == 'hero' else ''); HIDE = re.compile(HIDE) if HIDE else None
def load(path, sub):
    try: Z = np.load(path, allow_pickle=False); meta = json.loads(str(Z['meta']))
    except Exception as e: say('SKIP', sub, repr(e)[:80]); return
    n = tri = 0
    for q in meta:
        try:
            i = q['id']; V, F = Z[i+'|V'], Z[i+'|F']; C = Z[i+'|C'] if i+'|C' in Z else np.zeros(len(F), 'u1'); T = Z[i+'|T'] if i+'|T' in Z else np.eye(4)[None]
            if not len(F) or not len(T) or (HIDE and HIDE.match(sub+'/'+i)): continue
            if sub == 'room' and i == 'sign_text':                    # real words instead of strokes
                for k, M4 in enumerate(T):
                    cu = bpy.data.curves.new('sign words', 'FONT'); cu.body = 'STRONG\nMAGNETIC FIELD\nNO LOOSE STEEL'; cu.align_x = cu.align_y = 'CENTER'; cu.size = .0285; cu.space_line = .86; cu.offset = .0006; cu.materials.append(mat('plastic_black')); o = bpy.data.objects.new('sign words', cu); G = np.array(M4, float); R4 = np.eye(4); R4[:3, :3] = B@G[:3, :3]; R4[:3, 3] = B@(G[:3, 3]/1000)+R4[:3, 2]*.0006; o.matrix_world = Matrix(R4.tolist()); COL.objects.link(o)
                continue
            V = (V@B.T)/1000.; C = np.asarray(C).astype(int); m = '#vessel' if sub == 'vessel' and q['mat'] == 'paint_white' and CUTSRC else '#wall' if sub in ('room', 'services') and q['mat'] == 'copper_tape' else '#seam' if sub in ('room', 'services') and (q['mat'] == 'solder' or i.startswith(('panel_screw', 'panel_washer', 'seam_screw'))) else '#cloth' if sub == 'coils' and q['mat'] == 'sglass' else '#shieldnet' if sub == 'shields' and q['mat'] == 'net' else '#shield' if sub == 'shields' and q['mat'].startswith('alu') else '#web' if sub == 'former' and q['mat'] == 'steel_turned' else '#helium' if sub == 'helium' and q['mat'] in ('steel_rolled', 'steel_turned') else '#gradcu' if sub == 'gradient' and q['mat'] in ('copper_bar', 'copper_tape') else q['mat']; place(sub, i, mesh(i, V, F, C, m), V, F, C, m, T); n += len(T); tri += len(F)
        except Exception as e: say('BAD PART', sub, q.get('id'), repr(e)[:90])
    say('%-14s %5d pieces, %7d triangles' % (sub, n, tri)); return n
# ----------------------------------------------------------------------- simple shapes, for the sample sheet and for the room (mm, machine axes)
def revolve(pr, n=96, a0=0., a1=360., ax='z'):
    pr = np.array(pr, float); full = abs(a1-a0) > 359.9; th = np.radians(np.linspace(a0, a1, n+(0 if full else 1), endpoint=not full)); k = len(pr); V = np.concatenate([np.c_[pr[:, 0]*math.cos(t), pr[:, 0]*math.sin(t), pr[:, 1]] for t in th]); m = len(th); F, C = [], []
    for i in range(m if full else m-1):
        for j in range(k): p, q, r, s = i*k+j, i*k+(j+1) % k, ((i+1) % m)*k+(j+1) % k, ((i+1) % m)*k+j; F += [(p, r, q), (p, s, r)]; C += [0, 0]
    if not full:
        from mathutils.geometry import tessellate_polygon
        for t in tessellate_polygon([[Vector((x, y, 0)) for x, y in pr]]): F += [tuple(t), tuple(x+(m-1)*k for x in t[::-1])]; C += [1, 1]
    if ax == 'y': V = V[:, [1, 2, 0]]
    if ax == 'x': V = V[:, [2, 0, 1]]
    return V, np.array(F), np.array(C)
def tube(path, r, n=20):
    P = np.array(path, float); T = np.gradient(P, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]; u = np.cross(T[0], (0, .3, 1.)); u /= np.linalg.norm(u); V, F = [], []
    for i, (p, t) in enumerate(zip(P, T)):
        u = u-t*(u@t); u /= np.linalg.norm(u); w = np.cross(t, u); V += [p+r*(math.cos(a)*u+math.sin(a)*w) for a in np.linspace(0, 2*math.pi, n, endpoint=False)]
        if i: F += [f for j in range(n) for f in ((i*n-n+j, i*n-n+(j+1) % n, i*n+(j+1) % n), (i*n-n+j, i*n+(j+1) % n, i*n+j))]
    e = (len(P)-1)*n; F += [(0, j+1, j) for j in range(1, n-1)]+[(e, e+j, e+j+1) for j in range(1, n-1)]; return np.array(V), np.array(F), np.zeros(len(F), int)
def slab(c, s):
    x, y, z = [q/2 for q in s]; V = np.array([(i*x, j*y, k*z) for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)])+np.array(c, float); return V, np.array([(0, 1, 3), (0, 3, 2), (4, 6, 7), (4, 7, 5), (0, 4, 5), (0, 5, 1), (2, 3, 7), (2, 7, 6), (0, 2, 6), (0, 6, 4), (1, 5, 7), (1, 7, 3)]), np.zeros(12, int)
def put(sub, id_, S, m, T=None):
    V, F, C = S; V = (V@B.T)/1000.; T = np.eye(4)[None] if T is None else np.array(T); place(sub, id_, mesh(id_, V, F, C, m), V, F, C, m, T)
def mv(x, y, z, rx=0., ry=0., rz=0.): M = Matrix.Translation((x, y, z))@Matrix.Rotation(math.radians(rz), 4, 'Z')@Matrix.Rotation(math.radians(ry), 4, 'Y')@Matrix.Rotation(math.radians(rx), 4, 'X'); return np.array(M)

def sample_sheet():
    f0 = -1060.                                                       # pieces stand on the floor, 100 to 300 mm large
    put('s', 'flange', revolve([(40, 0), (120, 0), (120, 18), (66, 18), (60, 24), (60, 90), (40, 90)], 128, ax='y'), 'steel_turned', [mv(-560, f0, 250)])
    put('s', 'flange_bolts', revolve([(0, 0), (8, 0), (8, 9), (0, 9)], 6, ax='y'), 'bolt', [mv(-560+98*math.cos(a), f0+18, 250+98*math.sin(a)) for a in np.linspace(0, 2*math.pi, 12, endpoint=False)])
    put('s', 'plate_a', slab((0, 0, 0), (130, 12, 260)), 'steel_rolled', [mv(-330, f0+60, 250)]); put('s', 'plate_b', slab((0, 0, 0), (110, 12, 260)), 'steel_rolled', [mv(-205, f0+60, 250)])
    put('s', 'plate_foot', slab((0, 0, 0), (220, 54, 20)), 'steel_cast', [mv(-270, f0+27, 180), mv(-270, f0+27, 320)])
    put('s', 'bead', tube([(-262, f0+66, z) for z in range(120, 381, 6)], 6), 'weld'); put('s', 'neckpipe', revolve([(38, 60), (42, 60), (42, 150), (38, 150)], 64, ax='y'), 'steel_turned', [mv(-340, f0, 250)]); put('s', 'neckweld', revolve([(42+5*math.cos(a), 66+5*math.sin(a)) for a in np.linspace(0, 6.28, 12, endpoint=False)], 64, ax='y'), 'weld', [mv(-340, f0, 250)])
    n = 60; g = np.linspace(-1, 1, n); X, Y = np.meshgrid(g, g); Vf = np.c_[X.ravel()*140, Y.ravel()*120+122, (30*np.cos(X*1.4)+6*np.sin(5*X+3*Y)+4*np.sin(9*Y)).ravel()]; q = [(i*n+j, i*n+j+1, (i+1)*n+j+1, (i+1)*n+j) for i in range(n-1) for j in range(n-1)]; F = [t for a, b, c, d in q for t in ((a, b, c), (a, c, d))]
    V2 = np.r_[Vf, Vf-(0, 0, .8)]; F2 = F+[(c+n*n, b+n*n, a+n*n) for a, b, c in F]; put('s', 'foil', (V2, np.array(F2), np.zeros(len(F2), int)), 'foil', [mv(20, f0, 90, -12)]); put('s', 'net', (V2*(.8, .9, 1), np.array(F2), np.zeros(len(F2), int)), 'net', [mv(90, f0, 70, -12)])
    put('s', 'coil', revolve([(105, 0), (150, 0), (150, 70), (105, 70)], 160, 20, 290), 'copper_wind', [mv(330, f0+152, 150, 0, 18)]); put('s', 'former', revolve([(98, -12), (165, -12), (165, -1), (104, -1), (104, 71), (165, 71), (165, 82), (98, 82)], 160, 20, 290), 'steel_turned', [mv(330, f0+152, 150, 0, 18)])
    s = np.linspace(0, 1, 60); put('s', 'hose', tube(np.c_[-120+360*s, f0+14+0*s, 420+60*np.sin(6*s)], 13), 'braided_hose'); put('s', 'cable', tube(np.c_[-140+380*s, f0+9+0*s, 480+40*np.sin(5*s+1)], 8), 'pvc_black'); put('s', 'cable2', tube(np.c_[-100+340*s, f0+6+0*s, 520+30*np.sin(5*s+2)], 6), 'pvc_red'); put('s', 'ferrule', revolve([(0, 0), (17, 0), (17, 40), (0, 40)], 32, ax='x'), 'brass', [mv(-150, f0+17, 420), mv(236, f0+17, 420-17)])
    put('s', 'casting', slab((0, 0, 0), (150, 90, 130)), 'paint_grey', [mv(570, f0+45, 330)]); put('s', 'casting_boss', revolve([(0, 0), (42, 0), (42, 28), (0, 28)], 64, ax='y'), 'paint_grey', [mv(570, f0+90, 330)]); put('s', 'boss_face', revolve([(12, 0), (36, 0), (36, 3), (12, 3)], 64, ax='y'), 'steel_turned', [mv(570, f0+118, 330)])
    put('s', 'cover', revolve([(300, 0), (296, 40), (280, 70), (250, 90), (246, 84), (274, 66), (289, 38), (293, 0)], 128, 30, 150), 'plastic_white', [mv(620, f0-120, 0, 0, 0)])
    for i, m in enumerate('steel_ground alu_sheet alu_milled copper_bar copper_tape brass bronze resin g10 sglass kapton nickel zinc iron_shim bolt_black rubber pvc_blue pvc_green cable_grey paint_white paint_yellow paint_blue ceramic vinyl'.split()): put('s', 'cube_'+m, revolve([(0, 0), (22, 0), (22, 34), (0, 34)], 48, ax='y') if i % 2 else slab((0, 18, 0), (42, 36, 42)), m, [mv(-660+(i % 12)*112, f0, 600+70*(i//12))])

# ======================================================================= the room
def area(name, p, t, size, e, col=(1, 1, 1), sy=None, cam=False):
    l = bpy.data.lights.new(name, 'AREA'); l.energy = e; l.color = col; l.size = size; l.shape = 'RECTANGLE'; l.size_y = sy or size; o = bpy.data.objects.new(name, l); o.location = p; o.rotation_euler = (Vector(t)-Vector(p)).to_track_quat('-Z', 'Y').to_euler(); o.visible_camera = cam; sc.collection.objects.link(o); return o
def block(c, s, m, rz=0.):
    o = bpy.data.objects.new('room', BOX); o.location = c; o.scale = s; o.rotation_euler = (0, 0, math.radians(rz)); 
    if m.name not in MESH: MESH[m.name] = BOX.copy(); MESH[m.name].materials.append(m)
    o.data = MESH[m.name]; o['bev'] = .003; o['bmax'] = .006; sc.collection.objects.link(o); return o
MESH = {}; BOX = mesh('box', *[(lambda V, F, C: V@B.T)(*slab((0, 0, 0), (1, 1, 1))), slab((0, 0, 0), (1, 1, 1))[1], np.zeros(12, int)], 'paint_dark'); BOX.materials.clear()
def floor():
    if SHOT == 'exploded': return
    f = Mat('sealed floor', (.12, .12, .118), 0., .22, 0, Coat_Weight=.6, Coat_Roughness=.09); a = f.noise(1.1, 10, None, .68, .3); b = f.noise(.035, 6, None, .75); base = f.mix(f.ramp(a, 0., 1., .3, .7), (.070, .071, .072), (.115, .114, .110), None); f.mix(f.ramp(b, 0., .5, .50, .68), base, (.052, .052, .052)); f.rough(f.noise(.4, 9, None, .7), .20, .42); f.bump(b, .00025, 1., .01)
    o = block((0, 4, FLOOR-(.32 if 'room' in SUBS else .02)), (60, 60, .04), f.m); return o            # the room builder brings his own floor
def studio():
    """clean light: one long key from the left front, a slit overhead, a cool rim from behind, black cards so that bright metal gets dark edges"""
    floor(); w = sc.world = bpy.data.worlds.new('w'); w.use_nodes = True; nt = w.node_tree; bg = nt.nodes['Background']; p = os.path.join(os.path.dirname(bpy.utils.resource_path('LOCAL')), '4.2/datafiles/studiolights/world/interior.exr'); p = p if os.path.exists(p) else bpy.utils.resource_path('LOCAL')+'/datafiles/studiolights/world/interior.exr'
    if os.path.exists(p):                                             # a dim room to mirror; the lens never sees it
        e = nt.nodes.new('ShaderNodeTexEnvironment'); e.image = bpy.data.images.load(p); mp = nt.nodes.new('ShaderNodeMapping'); tc = nt.nodes.new('ShaderNodeTexCoord'); mp.inputs['Rotation'].default_value = (0, 0, math.radians(float(O.get('envrot', '120')))); nt.links.new(tc.outputs['Generated'], mp.inputs[0]); nt.links.new(mp.outputs[0], e.inputs[0]); nt.links.new(e.outputs[0], bg.inputs[0]); hs = nt.nodes.new('ShaderNodeHueSaturation'); hs.inputs['Saturation'].default_value = .45; nt.links.new(e.outputs[0], hs.inputs['Color']); nt.links.new(hs.outputs[0], bg.inputs[0])
        bg.inputs[1].default_value = float(O.get('env', '.22')); lp = nt.nodes.new('ShaderNodeLightPath'); b2 = nt.nodes.new('ShaderNodeBackground'); b2.inputs[0].default_value = (.012, .014, .017, 1); mx = nt.nodes.new('ShaderNodeMixShader'); nt.links.new(lp.outputs['Is Camera Ray'], mx.inputs[0]); nt.links.new(bg.outputs[0], mx.inputs[1]); nt.links.new(b2.outputs[0], mx.inputs[2]); nt.links.new(mx.outputs[0], nt.nodes['World Output'].inputs[0])
    else: say('no environment picture', p)

def tarnished():
    """copper sheet on the walls: satin metal gone brown, slightly buckled between its screws"""
    m = Mat('tarnished wall copper', (.40, .225, .16), 1., .30, 0); c = m.noise(1.3, 3, None, .5, .5); f = m.noise(.22, 4, None, .55); m.mix(m.ramp(c, 0., 1., .3, .7), (.29, .152, .104), (.47, .265, .188)); m.rough(f, .25, .36, .3, .7); return m.bump(m.noise(.42, 1, None, .4), .012)

def lining():
    """copper-lined wall: sheets 1.0 m wide, soldered seams, rows of screws, handled and tarnished"""
    m = Mat('copper lining', (.62, .30, .17), 1., .34, 0); q = m.n('ShaderNodeSeparateXYZ'); g = m.n('ShaderNodeNewGeometry'); m.L.new(g.outputs['Position'], q.inputs[0]); u = m.mth('ADD', q.outputs[0], q.outputs[1]); z = q.outputs[2]; P = g.outputs['Position']
    c = m.noise(.5, 5, P, .6, .6); f = m.noise(.09, 4, P, .6); sheet = m.n('ShaderNodeTexWhiteNoise', noise_dimensions='2D'); m.L.new(m.xyz(m.mth('FLOOR', u), m.mth('FLOOR', m.mth('DIVIDE', m.mth('ADD', z, 1.06), 1.5))), sheet.inputs['Vector'])
    seam = m.mth('MAXIMUM', m.mth('GREATER_THAN', m.mth('PINGPONG', u, .5), .489), m.mth('GREATER_THAN', m.mth('PINGPONG', m.mth('DIVIDE', m.mth('ADD', z, 1.06), 1.5), .5), .4935))
    tone = m.mth('ADD', m.mth('MULTIPLY', c, .75), m.mth('MULTIPLY', sheet.outputs[0], .35)); base = m.mix(m.ramp(tone, 0., 1., .35, .75), (.36, .17, .10), (.72, .37, .22), None); m.mix(seam, base, (.50, .49, .47)); m.set('Roughness', m.mth('ADD', m.ramp(f, .24, .40), m.mth('MULTIPLY', seam, .12)))
    return m.bump(m.mth('ADD', m.noise(.7, 2, P), m.mth('MULTIPLY', seam, .15)), .010).m
# round 4, not rendered yet: ceiling panels and end-wall bounce (the fill) halved, front-left window (the key) up by a third; change with lamp= front= day= outside= ev=
def install():
    """installation day: a closed white and copper room, one wall panel out on the left, overcast daylight through it, two ceiling panels. Nothing else gives light."""
    white = paint('white ceiling', (.42, .425, .42), .6, coat=.0).m; lined = lining(); dim = paint('plastered end of the room', (.10, .10, .098), .7, coat=0.).m; frame = mat('alu_milled'); h = float(O.get('ceil', '2.42')); room = 'room' in SUBS; lx = -4.04 if room else -4.7; rx = 2.75; by = 2.38; fy = -5.6; y0, y1, z1 = -1.5, .9, 1.34
    block((0, -2, h+.05), (12, 12, .1), white)                                                             # ceiling with a grid of joints
    for x in np.arange(-4.2, 4.3, 1.2): block((x, -2, h-.004), (.024, 12, .012), frame)
    for y in np.arange(-7.2, 2.4, 1.2): block((0, y, h-.004), (12, .024, .012), frame)
    lamp = glow('ceiling panel', (1., .985, .95), float(O.get('lamp', '2'))).m
    for x, y in ((-1.8, -1.2), (.6, -3.6)): block((x, y, h-.012), (1.14, 1.14, .02), lamp)
    if 'room' not in SUBS: block((rx+.05, -2, .7), (.1, 12, 3.6), lined)
    if 'services' not in SUBS and not room: block((0, by+.05, .7), (12, .1, 3.6), lined)
    block((0, fy-.05, .7), (14, .1, 3.6), dim)                                                           # behind the camera
    if room:                                                              # the room builder made the walls 3.05 m high: plaster above them up to the ceiling
        for x, w in ((3.05, .1), (lx-.05, .1)): block((x, -2, (1.99+h)/2), (w, 12, h-1.99), white)
    else:
      for c, s in (((lx-.05, (y1+2.4)/2, .7), (.1, 2.4-y1, 3.6)), ((lx-.05, (y0+fy)/2, .7), (.1, y0-fy, 3.6)), ((lx-.05, (y0+y1)/2, (z1+h)/2), (.1, y1-y0, h-z1))): block(c, s, lined)
      for y in (y0, y1): block((lx-.05, y, .35), (.14, .05, 2*(z1-.35)), frame)
    sky = glow('overcast', (.86, .93, 1.), 7.); block((lx-7, 0, 3), (.05, 30, 9), sky.m); block((lx-5.2, 0, FLOOR-.06), (10, 30, .1), mat('concrete'))
    out_ = Mat('outside', (.1, .1, .1), 0., 1., 0); g = out_.n('ShaderNodeNewGeometry'); q = out_.n('ShaderNodeSeparateXYZ'); out_.L.new(g.outputs['Position'], q.inputs[0]); P = g.outputs['Position']; tl = out_.mth('SUBTRACT', q.outputs[2], out_.mth('MULTIPLY', out_.noise(1.3, 4, P, .6), 2.6)); k_ = out_.ramp(tl, 0., 1., -.75, -.45); leaf = out_.mix(out_.noise(.35, 4, P, .7), (.05, .07, .045), (.30, .34, .26), None)
    out_.set('Emission Color', out_.mix(k_, leaf, (.88, .94, 1.), None)); out_.set('Emission Strength', out_.ramp(k_, .8, float(O.get('outside', '1.5')), 0., 1.)); block((9.5, -1, 1.5), (.05, 26, 8), out_.m); block((6.4, -1, FLOOR-.1), (6.2, 26, .1), mat('concrete'))      # overcast sky over a blurred row of trees
    a = area('daylight', (lx-.30, (y0+y1)/2, .14), (0, (y0+y1)/2, .14), y1-y0-.05, float(O.get('day', '1200')), (.88, .945, 1.), 2.35)      # what comes through the opening
    area('daylight, front left', (-3.3, -3.0, 1.45), (-.1, -.8, .05), 1.3, float(O.get('front', '290')), (.93, .97, 1.), 2.0)       # the same sky off the white end wall: end plate and flank
def bay():
    """an assembly bay behind the machine, two stops darker than the subject"""
    wall = paint('bay wall', (.105, .115, .122), .6, coat=0.).m; dado = paint('bay dado', (.032, .042, .052), .5, coat=.1).m; dark = mat('paint_dark'); grey = paint('bay grey', (.13, .14, .15), .5, coat=.1).m; yel = paint('bay yellow', (.30, .19, .03), .5, coat=.1).m; blue = paint('bay blue', (.022, .045, .085), .45, coat=.1).m; card = speckle('card', (.17, .115, .065), (.21, .145, .085), .05, r=.8, coat=0.).m; pale = paint('bay pale', (.34, .35, .35), .5, coat=.1).m; chest = paint('bay chest', (.13, .016, .012), .35).m
    y0 = 9.5; block((0, y0, 1.8), (60, .2, 6), wall); block((0, y0-.12, FLOOR+.6), (60, .06, 1.2), dado); block((0, y0-.16, FLOOR+1.22), (60, .05, .06), dark); block((15, 0, 1.8), (.2, 40, 6), wall); block((14.88, 0, FLOOR+.6), (.06, 40, 1.2), dado)
    for i in range(-5, 7): x = i*2.6+.7; block((x, y0-.25, 1.9), (.22, .28, 6), grey); block((x, y0-.42, 1.9), (.22, .02, 6), grey); block((14.7, y0-3-2.6*i, 1.9), (.28, .22, 6), grey)
    win = glow('window', (.72, .84, 1.), .9).m
    for i in range(-5, 7):
        x = i*2.6+2.; block((x, y0-.11, 2.55), (1.9, .02, 1.3), win)
        for k in (-.475, 0., .475): block((x+k, y0-.15, 2.55), (.045, .05, 1.3), dark)
        for k in (-.33, .33): block((x, y0-.15, 2.55+k), (1.9, .05, .045), dark)
        block((x, y0-.18, 1.86), (2.05, .14, .06), grey)
    block((0, y0-1.4, 3.75), (40, .32, .5), yel); block((0, y0-1.4, 3.98), (40, .44, .03), yel); block((0, y0-1.4, 3.51), (40, .44, .03), yel)          # crane rail
    for x, n in ((-7.2, 3), (-4.6, 3), (3.6, 4), (6.4, 4), (9.2, 4)):                      # pallet racks with cases
        for k in range(n+1): block((x, y0-1.2, FLOOR+.12+.95*k), (2.5, .95, .07), yel if k else dark)
        for sx in (-1.25, 1.25):
            for sy in (-.45, .45): block((x+sx, y0-1.2+sy, FLOOR+1.95), (.09, .08, 3.9), blue)
        R = np.random.default_rng(int(x*10)+90)
        for k in range(n):
            q = -1.1
            while q < .9: wdt = R.uniform(.3, .75); h = R.uniform(.3, .72); block((x+q+wdt/2, y0-1.25+R.uniform(-.08, .08), FLOOR+.16+.95*k+h/2), (wdt-.05, .7, h), [card, card, grey, pale, dark, blue][R.integers(6)], R.uniform(-4, 4)); q += wdt
    lamp = glow('bay lamp', (1., .95, .86), 7.).m
    for i in range(-3, 5):
        for j in range(2): block((i*3.3, 4.2+j*3.6, 4.6), (1.5, .16, .05), lamp); block((i*3.3, 4.2+j*3.6, 4.66), (1.55, .24, .08), dark)
    def dewar(x, y, r, h):
        pr = [(0, 0), (r, 0), (r, h*.78)]+[(r*math.cos(a), h*.78+.22*h*.7*math.sin(a)) for a in np.linspace(.15, 1.35, 8)]+[(r*.2, h*.94), (r*.2, h), (0, h)]; put('room', 'dewar%d' % (x*100), revolve([(a*1000, b*1000) for a, b in pr], 64, ax='y'), 'steel_rolled', [mv(x*1000, FLOOR*1000+120, -y*1000)]); put('room', 'dewar_band%d' % (x*100), revolve([(r*1000+2, 0), (r*1000+14, 0), (r*1000+14, 60), (r*1000+2, 60)], 64, ax='y'), 'paint_blue', [mv(x*1000, FLOOR*1000+q, -y*1000) for q in (130, 120+h*600)])
    dewar(-3.4, 6.3, .42, 1.7); dewar(-2.35, 6.9, .36, 1.5); dewar(1.7, 7.0, .42, 1.75)
    for i in range(5): put('room', 'bottle%d' % i, revolve([(0, 0), (115, 0), (115, 1250), (100, 1340), (45, 1400), (40, 1500), (0, 1500)], 48, ax='y'), ('paint_grey', 'paint_red', 'paint_blue', 'paint_grey', 'paint_dark')[i], [mv(-5100+260*i, FLOOR*1000, -8900)])
    for z in range(7): block((2.75, 5.6, FLOOR+.24+.135*z), (.75, .5, .125), chest); block((2.75, 5.33, FLOOR+.28+.135*z), (.6, .03, .02), mat('steel_ground'))
    block((2.75, 5.6, FLOOR+1.18), (.8, .55, .04), dark); block((2.75, 5.6, FLOOR+.09), (.72, .46, .1), dark)
    area('bay fill', (0, 5.5, 4.4), (0, 8.5, 0), 14, float(O.get('bay', '260')), (.92, .96, 1.), 3.)

# ======================================================================= the lens for each picture
def lights():
    k = float(O.get('key', '1'))
    if SHOT == 'samples': area('key', (-1.3, -1.1, .4), (0, -.3, -1), .7, 26*k, (1., .97, .93), 1.2); area('top', (.4, .7, .5), (0, -.3, -1), 1.6, 20*k, (.93, .97, 1.), .35); area('edge', (1.7, -.3, -.2), (0, -.3, -1), .3, 12*k, (.9, .95, 1.), 1.); return
    if SHOT == 'exploded': lights_apart(k); return
    area('key', (-4.6, -2.4, 3.3), (-.3, -.2, 0.), 1.5, 520*k, (1., .955, .89), 2.6)                       # large softbox, left front, high
    area('slit', (-.6, -.4, 4.2), (0, 0, 0), .5, 230*k, (.95, .98, 1.), 5.)                               # long strip over the bore axis: the line along every drum
    area('rim', (3.9, 3.4, 2.9), (0, 0, .3), 1.2, 420*k, (.80, .90, 1.), 3.2)                             # cool, from behind right: the bright edge against the dark
    area('front', (2.6, -6.2, 1.7), (.2, -.9, 0.), .7, 130*k, (.94, .97, 1.), 2.6)                        # upright strip for the end face and the covers
    area('side', (-4.5, 1.0, .25), (-.5, 0., 0.), 1.1, float(O.get('side', '190'))*k, (1., .93, .84), 2.0)      # square into the cut: lights the inner layers, out of the frame
def lights_apart(k):
    area('key', (-9, -3, 8.5), (0, .5, 0), 4., 5200*k, (1., .96, .90), 6.); area('slit', (0, .5, 7.5), (0, .5, 0), 1.2, 1500*k, (.95, .98, 1.), 13.); area('rim', (6.5, 6, 4.5), (0, 0, 0), 3., 2600*k, (.80, .90, 1.), 9.); area('front', (-1.5, -13, 3.), (-1., -2, -.4), 2.2, 1700*k, (.94, .97, 1.), 5.); area('back', (9, 4, -1.), (14, 6, 2), 12, 900*k, (.62, .74, .9), 4.)
    m = Mat('backdrop', (.040, .046, .053), 0., .45, 0); c_, s_ = math.cos(math.radians(42)), math.sin(math.radians(42)); pr = [(-60, 0), (8, 0)]+[(8+9*math.sin(a), 9-9*math.cos(a)) for a in np.linspace(.1, 1.5, 14)]+[(17.2, 40)]; V = np.array([(a*c_-w*s_, a*s_+w*c_, FLOOR+z) for w in (-60, 60) for a, z in pr]); n = len(pr); F = np.array([f for i in range(n-1) for f in ((i, i+n+1, i+1), (i, i+n, i+n+1))]); me = bpy.data.meshes.new('sweep'); me.from_pydata(V.tolist(), [], F.tolist()); me.materials.append(m.m); me.polygons.foreach_set('use_smooth', np.ones(len(F), bool)); sc.collection.objects.link(bpy.data.objects.new('sweep', me))      # one seamless sweep
FIT = {}
def fit(at, to, asp):
    """aim and focal length so that every floating part is in the frame"""
    p, t = Vector(at), Vector(to); X = []
    for o in COL.objects:
        b = [Vector(v) for v in o.bound_box]; X += [tuple(o.matrix_basis@v) for v in (b if (b[6]-b[0]).length > .4 else b[:1])]
    X = np.array(X)
    for _ in range(4):
        f = np.array((t-p).normalized()); r = np.cross(f, (0, 0, 1)); r /= np.linalg.norm(r); u = np.cross(r, f); D = X-np.array(p); d = D@f; a = b = D@r/d; e = g_ = D@u/d; x0, x1, y0, y1 = a.min(), b.max(), e.min(), g_.max(); t = p+Vector(f+r*(x0+x1)/2+u*(y0+y1)/2)
    FIT['lens'] = min(36/(x1-x0), 36*asp/(y1-y0))*.95; say('exploded fits at', round(FIT['lens'], 1), 'mm'); return tuple(p), tuple(t), None
def lens():
    at, to, mm, f, fo, asp = VIEWS[SHOT]; g = lambda k, d: tuple(float(x) for x in O[k].split(',')) if k in O else d; at, to = (fit(at, to, asp) if SHOT == 'exploded' and 'at' not in O else (g('at', at), g('to', to), None))[:2]; mm = FIT.get('lens', mm) if SHOT == 'exploded' else mm; fo = g('focus', g('to', fo) if 'to' in O and 'focus' not in O else fo); cam = bpy.data.cameras.new('cam'); o = bpy.data.objects.new('cam', cam); sc.collection.objects.link(o); sc.camera = o; p, t = Vector(at), Vector(to); o.location = p; o.rotation_euler = (t-p).to_track_quat('-Z', 'Y').to_euler()
    cam.lens = float(O.get('lens', mm)); cam.clip_start = .02; cam.clip_end = 200; cam.dof.use_dof = True; cam.dof.focus_distance = max(.05, (Vector(fo)-p).dot((t-p).normalized())); cam.dof.aperture_fstop = float(O.get('f', f)); cam.dof.aperture_blades = 9; sc['px'] = 36./(width*cam.lens); return float(O.get('asp', asp))
def shoot(asp, target, end=''):
    R = sc.render; R.engine = 'CYCLES'; cy = sc.cycles; cy.device = 'CPU'; cy.samples = samples; cy.use_adaptive_sampling = True; cy.adaptive_threshold = float(O.get('noise', '.02')); cy.adaptive_min_samples = min(samples, 16); cy.use_denoising = True; cy.denoiser = 'OPENIMAGEDENOISE'; cy.denoising_input_passes = 'RGB_ALBEDO_NORMAL'; cy.max_bounces = 6; cy.diffuse_bounces = 2; cy.glossy_bounces = 4; cy.transmission_bounces = 6; cy.transparent_max_bounces = 6; cy.sample_clamp_indirect = 5; cy.blur_glossy = .5; cy.caustics_reflective = cy.caustics_refractive = False; cy.use_light_tree = True
    R.threads_mode = 'FIXED'; R.threads = int(O.get('threads', '3')); R.resolution_x, R.resolution_y, R.resolution_percentage = width, int(round(width*asp)), 100; vs = sc.view_settings; vs.view_transform = 'AgX'; vs.look = 'AgX - '+O.get('look', 'Medium High Contrast' if SHOT in ('samples', 'exploded') else 'High Contrast'); vs.exposure = float(O.get('ev', '0' if SHOT in ('samples', 'exploded') or O.get('set', 'install') != 'install' else {'hero': '-1.0', 'cutaway': '-.8', 'close1': '-1.25', 'close2': '-.8', 'close3': '-1.0', 'close4': '-.95'}.get(SHOT, '-.8'))); R.image_settings.file_format = 'PNG'; R.filepath = target
    cy.time_limit = max(20., (int(end[:2])*3600+int(end[3:5])*60+int(end[6:8] or 0)-time.time()) % 86400) if end else 0.
    if 'border' in O: x = [float(v) for v in O['border'].split(',')]; R.use_border = R.use_crop_to_border = True; R.border_min_x, R.border_max_x, R.border_min_y, R.border_max_y = x
    if O.get('norender'): say('no picture asked'); return
    say('render starts', width, 'px', samples, 'samples', len(sc.objects), 'objects'); bpy.ops.render.render(write_still=True); say('done', target)

# ======================================================================= the pieces apart
ROWS = dict(                                                          # subsystem -> offset (dx, dy, dz) in metres, Blender axes. Back row: the big shells along the bore axis; front row, lower: the warm bore parts and the table
    vessel=(0, 4.4, 0), vents=(0, 4.4, .85), coldhead=(0, 4.4, .75), shields=(0, 2.35, 0), mli=(0, 2.35, 0), helium=(0, .37, 0), former=(0, -1.55, 0), coils=(0, -3.4, 0),
    cables=(-2.5, 7.6, -1.6), supports=(-2.5, 5.2, -1.6), electrics=(-2.5, 3.3, -1.6), gradient=(-2.5, 1.5, -1.6), shims=(-2.5, -.15, -1.6), rf=(-2.5, -1.8, -1.6), table=(-2.5, -1.85, -1.6), services=(5., .6, .8))
def explode():
    for sub, os_ in SUBS.items():
        for o in os_:
            if sub == 'covers':                                       # front cover ahead of the coils, rear cover behind the vessel, the rest lifts off
                b = [o.matrix_basis@Vector(c) for c in o.bound_box]; y = sum(v.y for v in b)/8; d = (0, -3.9, 0) if y < -.75 else (0, 4.9, 0) if y > .75 else (.2, 1.4, 2.5)
            else: d = ROWS.get(sub, (2.5, 0, 1.5))
            o.location = o.location+Vector(d)+Vector((0, 0, .13*d[1]))
def dark_room():
    """no bay: a dark sweep, brighter behind the middle, a low glossy floor far under the floating parts"""
    global FLOOR
    FLOOR = -3.0

# ======================================================================= run
if __name__ == '__main__' or True:
    if SHOT == 'samples': sample_sheet()
    else:
        d = os.path.join(HERE, O.get('src', 'export' if SHOT in ('hero', 'exploded') else 'export/cut')); want = O.get('only', '').split(',') if O.get('only') else None; skip = O.get('not', 'cables' if SHOT == 'hero' else '' if SHOT == 'exploded' else 'covers').split(',')+(['room'] if SHOT == 'exploded' else [])
        for p in sorted(glob.glob(d+'/*.npz')):
            s = os.path.basename(p)[:-4]
            if (want is None or s in want) and s not in skip: load(p, s)
        say('%d pieces' % sum(len(v) for v in SUBS.values()))
        if SHOT == 'exploded': explode(); dark_room(); O.setdefault('bay', '0')
    import gc; gc.collect()
    studio()
    if SHOT == 'samples' or SHOT == 'exploded': lights()
    elif O.get('set', 'install') == 'install': install()
    elif O['set'] == 'bay': bay(); lights()
    else: lights()
    sc.collection.children.link(COL)
    W0, S0 = width, samples
    while O.get('waitfor') and not os.path.exists(O['waitfor']): time.sleep(.5)          # loaded and ready: another picture still has the processor
    for SHOT, w_, n_, end in SPEC:                                    # name@width@samples@latest end (UTC hh:mm); the folder of out.png takes them all
        width, samples = int(w_ or W0), int(n_ or S0); shoot(lens(), out if len(SPEC) == 1 else os.path.join(os.path.dirname(out), 'out_%s%s.png' % (SHOT, '_'+w_ if w_ else '')), end)
