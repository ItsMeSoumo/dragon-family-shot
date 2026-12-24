# Render frames of scene.blend. Finished frames are skipped, so you can stop and restart at any time, or split work over machines.
#   blender -b scene.blend -P src/render.py -- --out frames --start 1 --end 240 [--samples 256] [--percent 100] [--device AUTO|CPU|OPTIX|CUDA|HIP|METAL|ONEAPI] [--step 1] [--no-blur]
import bpy, sys, os, time
a=sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else []
def opt(n,d): return type(d)(a[a.index('--'+n)+1]) if '--'+n in a else d
sc=bpy.context.scene; out=os.path.abspath(opt('out','frames')); os.makedirs(out,exist_ok=True); want=opt('device','AUTO').upper(); sc.cycles.samples=opt('samples',256); sc.render.resolution_percentage=opt('percent',100)
if '--no-blur' in a: sc.render.use_motion_blur=False
def pick():
    if want=='CPU': return None
    p=bpy.context.preferences.addons['cycles'].preferences
    for k in ([want] if want!='AUTO' else ['OPTIX','CUDA','METAL','HIP','ONEAPI']):
        try: p.compute_device_type=k; p.refresh_devices()
        except Exception: continue
        g=[d for d in p.devices if d.type==k]
        if g:
            for d in p.devices: d.use=d.type==k
            return k+': '+', '.join(d.name for d in g)
    return None
dev=pick(); sc.cycles.device='GPU' if dev else 'CPU'; print('Rendering on',dev or 'CPU',flush=True)
if want not in('AUTO','CPU') and not dev: print('FATAL: device',want,'not found'); sys.stdout.flush(); os._exit(1)
fs=[f for f in range(opt('start',sc.frame_start),opt('end',sc.frame_end)+1,opt('step',1))]
for n,f in enumerate(fs):
    p=os.path.join(out,f'frame_{f:04d}.png')
    if os.path.exists(p) and os.path.getsize(p)>10000: print('skip',f,flush=True); continue
    t=time.time(); sc.frame_set(f); sc.render.filepath=os.path.join(out,f'.part_{f:04d}.png'); bpy.ops.render.render(write_still=True); os.replace(sc.render.filepath,p); print(f'FRAME {f} done in {time.time()-t:.1f}s ({n+1}/{len(fs)})',flush=True)
missing=[f for f in fs if not os.path.exists(os.path.join(out,f'frame_{f:04d}.png'))]
if missing: print('FATAL: missing frames',missing); sys.stdout.flush(); os._exit(1)
print('ALL FRAMES DONE',flush=True)
