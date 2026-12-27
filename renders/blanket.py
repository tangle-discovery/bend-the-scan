"""The blanket, let fall over the person once: blender -b -P renders/blanket.py -- cut.npz blanket.npz"""
import bpy, sys, os, json, base64, numpy as np
a = sys.argv[sys.argv.index('--')+1:]; H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); Z = np.load(a[0]); bpy.ops.wm.read_factory_settings(use_empty=True); sc = bpy.context.scene; UP = lambda V: np.c_[V[:, 0], -V[:, 2], V[:, 1]]
def mesh(n, V, F): me = bpy.data.meshes.new(n); me.from_pydata(V.tolist(), [], F.tolist()); me.update(); o = bpy.data.objects.new(n, me); sc.collection.objects.link(o); return o
B = json.load(open(H+'/page/src/body.json')); f = np.frombuffer(base64.b64decode(B['v']), '<u2').reshape(-1, 3)/65535; V = np.array(B['lo'])+f*(np.array(B['hi'])-np.array(B['lo'])); F = np.frombuffer(base64.b64decode(B['f']), '<u2').reshape(-1, 3)
print('person', V.min(0), V.max(0), len(V)); col = [mesh('person', UP(V), F)]+[mesh(n, UP(Z[n+'|V']), Z[n+'|F']) for n in ('tabletop.0', 'pedestal.0')]
bpy.ops.mesh.primitive_cube_add(size=1, location=(0, -1.55, -.171)); bpy.context.object.scale = (.40, 3.6, .044); col.append(bpy.context.object)                 # the mattress
for o in col: o.modifiers.new('c', 'COLLISION'); o.collision.thickness_outer = .006; o.collision.cloth_friction = 15; o.collision.damping = .6
nx, ny = 120, 110; x = np.linspace(-.47, .47, nx); y = np.linspace(.70, 1.45, ny); top = V[:, 1].max()+.02; rng = np.random.default_rng(3)
P = np.array([(q+.012*np.sin(9*p), top+.004*np.sin(23*q+7*p), p+.02*np.sin(5*q)) for p in y for q in x]); G = np.array([(i*nx+j, i*nx+j+1, (i+1)*nx+j+1, (i+1)*nx+j) for i in range(ny-1) for j in range(nx-1)]); bl = mesh('blanket', UP(P), G)
c = bl.modifiers.new('cl', 'CLOTH'); s = c.settings; s.quality = 6; s.mass = .25; s.tension_stiffness = s.compression_stiffness = 10; s.shear_stiffness = 3; s.bending_stiffness = .12; s.air_damping = 2.; c.collision_settings.distance_min = .006; c.collision_settings.use_self_collision = False; c.point_cache.frame_end = 60; sc.frame_end = 60
for i in range(1, 61): sc.frame_set(i)
m = bl.evaluated_get(bpy.context.evaluated_depsgraph_get()).to_mesh(); v = np.empty(len(m.vertices)*3, 'f4'); m.vertices.foreach_get('co', v); v = v.reshape(-1, 3); print('blanket', v.min(0), v.max(0)); np.savez_compressed(a[1], v=v, f=G.astype('i4'))
