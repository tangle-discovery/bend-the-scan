"""blender -b -P render.py -- <page_model.json|glb> out.png az el dist [cut] [hide,ids] : quick look with a section cut (x>0,y>0 quadrant removed)."""
import bpy, sys, json, base64, math, numpy as np
a = sys.argv[sys.argv.index('--')+1:]; src, out, az, el, dist = a[0], a[1], *map(float, a[2:5]); cut = a[5] if len(a) > 5 else ''; hide = a[6].split(',') if len(a) > 6 else []
only = [h[1:] for h in hide if h.startswith('+')]
bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene
def mat(col):
    m = bpy.data.materials.new('m'); m.use_nodes = True; c = [((int(col[i:i+2], 16)/255)**2.2) for i in (1, 3, 5)]
    b = m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value = (*c, 1); b.inputs['Roughness'].default_value = .5; return m
def obj(V, F, col, name):
    me = bpy.data.meshes.new(name); me.from_pydata([tuple(v) for v in V], [], [tuple(int(i) for i in f) for f in F]); me.update(); me.materials.append(mat(col)); o = bpy.data.objects.new(name, me); sc.collection.objects.link(o)
    if name.startswith(('cover', 'table', 'tabletop', 'pedestal', 'bridge')) and cut != 'all': return
    if cut:
        md = o.modifiers.new('b', 'BOOLEAN'); md.operation = 'DIFFERENCE'; md.object = cutter; md.solver = 'EXACT'
bpy.ops.mesh.primitive_cube_add(size=1, location=(2, 0, 0) if cut != 'q' else (2, 2, 0)); cutter = bpy.context.object; cutter.scale = (4, 8, 12) if cut != 'q' else (4, 4, 12); cutter.hide_render = True
J = json.load(open(src))
def arr(m): V = np.frombuffer(base64.b64decode(m['pos']), '<i2').reshape(-1, 3)*m['scale']+np.array(m['offset']); return V, np.frombuffer(base64.b64decode(m['idx']), '<u2' if m['idx_type'] == 'u16' else '<u4').reshape(-1, 3)
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(bpy.data.filepath or a[0]))); 
parts = J['parts'] + J.get('coils', [])
for p in parts:
    if p['id'] in hide or (only and p['id'] not in only): continue
    n = 96
    for g in ([p['revolve']] if 'revolve' in p else p.get('revolves', [])):
        g = np.array(g); t = np.arange(n)*2*math.pi/n; k = len(g)
        V = np.array([(r*math.cos(x), r*math.sin(x), z) for x in t for r, z in g]); F = [(i*k+j, ((i+1) % n)*k+j, ((i+1) % n)*k+(j+1) % k, i*k+(j+1) % k) for i in range(n) for j in range(k)]
        obj(V, F, p['color'], p['id'])
    if 'mesh' in p:
        V, F = arr(p['mesh'])
        for M in p.get('instances', [None]):
            W = V if M is None else (np.c_[V, np.ones(len(V))] @ np.array(M).reshape(4, 4))[:, :3]
            obj(W, F, p['color'], p['id'])
# view: y up -> camera
def look(loc, tgt):
    import mathutils
    cam = bpy.data.cameras.new('c'); o = bpy.data.objects.new('c', cam); sc.collection.objects.link(o); o.location = loc
    f = (mathutils.Vector(tgt)-mathutils.Vector(loc)).normalized(); r = f.cross(mathutils.Vector((0, 1, 0))).normalized(); u = r.cross(f)
    o.rotation_euler = mathutils.Matrix((r, u, -f)).transposed().to_euler(); cam.lens = 50; sc.camera = o
A, E = math.radians(az), math.radians(el)
tg = (0, .1, 0.3) if len(a) < 8 else tuple(map(float, a[7].split(',')))
look((tg[0]+dist*math.cos(E)*math.sin(A), tg[1]+dist*math.sin(E), tg[2]+dist*math.cos(E)*math.cos(A)), tg)
w = bpy.data.worlds.new('w'); sc.world = w; w.use_nodes = True; w.node_tree.nodes['Background'].inputs[0].default_value = (.9, .92, .95, 1); w.node_tree.nodes['Background'].inputs[1].default_value = .7
s = bpy.data.lights.new('s', 'SUN'); s.energy = 2.5; so = bpy.data.objects.new('s', s); so.rotation_euler = (-.9, .5, 0); sc.collection.objects.link(so)
sc.render.engine = 'CYCLES'; sc.cycles.samples = 12; sc.cycles.use_denoising = False; sc.render.threads_mode = 'FIXED'; sc.render.threads = 3
sc.render.resolution_x, sc.render.resolution_y = 1100, 800; sc.render.filepath = os.path.abspath(out); bpy.ops.render.render(write_still=True)
