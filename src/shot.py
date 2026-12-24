# THE SHOT: a giant dragon and its family burst over a waterfall and sweep past the camera.
#   blender -b --factory-startup -P src/shot.py -- build  [--preview]
import bpy, sys, os, math, time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE); sys.path.insert(0,HERE)
import dragon, mats, anim, env
from mathutils import Vector as V, Matrix as M
SECONDS,FPS=10,24; F=SECONDS*FPS
def track(pts,soft=.55):
    """time-stamped points -> C2-smooth path (Catmull-Rom, then gaussian smoothing in time)"""
    T=np.array([p[0] for p in pts],float); P=np.array([p[1:] for p in pts],float); t=np.arange(-2,SECONDS+2.001,1/48.); O=np.empty((len(t),P.shape[1]))
    m=np.gradient(P,T,axis=0); i=np.clip(np.searchsorted(T,t)-1,0,len(T)-2); h=(T[i+1]-T[i])[:,None]; u=((t-T[i])[:,None])/h; O=(2*u**3-3*u**2+1)*P[i]+(u**3-2*u**2+u)*h*m[i]+(-2*u**3+3*u**2)*P[i+1]+(u**3-u**2)*h*m[i+1]
    k=np.arange(-60,61)/48.; g=np.exp(-(k/(soft*.5))**2/2); g/=g.sum(); pad=np.vstack([O[0]+(O[1]-O[0])*np.arange(-60,0)[:,None],O,O[-1]+(O[-1]-O[-2])*np.arange(1,61)[:,None]]); O=np.stack([np.convolve(pad[:,c],g,'valid') for c in range(O.shape[1])],1)
    return lambda q:tuple(float(np.interp(q,t,O[:,c])) for c in range(O.shape[1]))
sm=lambda a,b,x:(lambda t:t*t*(3-2*t))(max(0.,min(1.,(x-a)/(b-a))))
# time, x, y, z : metres. Lip of the falls = y 0, z 98.6. Camera sits down-river near y -275.
DAD=[(-2,-6,330,128),(-.6,0,240,122),(1.,2,150,122),(2.4,2,76,136),(3.6,6,12,152),(4.9,2,-52,137),(6.2,-12,-112,110),(7.4,-27,-165,91),(8.6,-34,-216,89),(9.7,-37,-254,96),(12,-34,-338,108)]
FAM=dict(dad=dict(P=dragon.ADULT,scale=3.8,period=2.75,phase=.30,path=DAD,glide=[(3.9,4.7,5.8,6.6)],roar=(6.9,8.6),blinks=(2.6,6.2,9.0),amp=1.08),
 mom=dict(P=dict(dragon.ADULT,horn=.72,neck=1.06,spine=.8,fat=.92),scale=2.5,period=2.2,phase=.55,path=[(-2,112,390,168),(0,100,286,157),(2,88,188,157),(3.6,80,106,158),(5.,79,38,158),(6.4,73,-24,142),(7.8,61,-82,120),(9.2,50,-134,108),(10.4,50,-178,106),(12,56,-240,110)],glide=[(5.6,6.3,7.4,8.1)],roar=None,blinks=(3.9,7.7),amp=1.),
 kid1=dict(P=dragon.BABY,scale=1.42,period=1.12,phase=.2,path=[(-2,-112,310,150),(0,-98,222,140),(1.8,-82,144,143),(3.2,-70,78,154),(4.5,-68,20,155),(5.8,-76,-34,132),(7.1,-80,-86,112),(8.4,-70,-134,104),(9.7,-58,-180,103),(12,-44,-262,108)],glide=[(4.9,5.3,6.0,6.4)],roar=(7.6,8.4),blinks=(3.3,5.2,8.8),amp=1.),
 kid2=dict(P=dict(dragon.BABY,head=1.55,horn=.5),scale=1.28,period=1.0,phase=.55,path=[(-2,34,350,140),(0,30,262,138),(2,28,170,146),(3.5,33,108,164),(4.8,18,58,176),(6.0,27,12,168),(7.2,12,-36,150),(8.4,22,-84,132),(9.8,14,-134,121),(12,18,-212,120)],glide=[(6.2,6.6,7.2,7.6)],roar=None,blinks=(4.4,7.0,9.1),amp=1.05),
 kid3=dict(P=dict(dragon.BABY,head=1.72,eye=1.45,wing=.60),scale=1.12,period=.84,phase=.8,path=[(-2,-20,420,136),(0,-18,330,134),(2,-14,236,138),(3.9,-18,152,152),(5.3,-8,96,176),(6.6,-22,48,174),(7.8,-12,0,157),(9.0,-24,-44,143),(10.4,-14,-94,135),(12,-10,-152,130)],glide=[],roar=(8.6,9.3),blinks=(5.6,8.2),amp=1.12))
def bump(a,b,c,d): return lambda t:sm(a,b,t)*(1-sm(c,d,t))
def build(preview=False):
    t0=time.time(); [bpy.data.objects.remove(o) for o in list(bpy.data.objects)]; sc=bpy.context.scene; ed=bpy.context.preferences.edit; ed.keyframe_new_interpolation_type='LINEAR'
    sc.render.fps=FPS; sc.frame_start,sc.frame_end=1,F; W=bpy.data.collections.new('World'); D=bpy.data.collections.new('Dragons'); sc.collection.children.link(W); sc.collection.children.link(D)
    A=os.path.join(ROOT,'assets'); env.build(A,F,W,.5 if preview else 1.); env.sky(sc,os.path.join(A,'evening_road_01_puresky_4k.hdr')); print('world ready',round(time.time()-t0),'s',flush=True)
    mt=mats.family_mats(); [env.add_haze(m,.85) for k in mt.values() for m in k.values()]; paths={}
    campos=track([(-2,58,-318,34),(0,54,-314,36),(3,48,-305,41),(6,42,-297,48),(10,36,-288,57),(12,34,-285,61)],1.2)
    for k,c in FAM.items():
        coll=bpy.data.collections.new(k); D.children.link(coll); P=dict(c['P']); P['vox']=P['vox']*(1.6 if preview else 1.); rig,obs=dragon.build(k,P,mt[k],coll); path=track(c['path']); paths[k]=path; gl=[bump(*g) for g in c['glide']]; ro=bump(c['roar'][0],c['roar'][0]+.35,c['roar'][1]-.4,c['roar'][1]) if c['roar'] else (lambda t:0.)
        def look(t,path=path,k=k):     # heads turn toward the lens as they come close; mother checks on the little ones
            p=V(path(t)); v=V(path(t+.05))-V(path(t-.05)); to=(V(campos(t))-p); yaw=math.degrees(math.atan2(to.y,to.x)-math.atan2(v.y,v.x)); yaw=(yaw+180)%360-180; w=sm(520,190,to.length)*(1. if abs(yaw)<80 else max(0.,1-(abs(yaw)-80)/40)); e=math.degrees(math.atan2(to.z,to.xy.length)-math.atan2(v.z,v.xy.length)); y=max(-46,min(46,yaw))*w
            if k=='mom': y+=16*math.sin(max(0,t-3.4)*1.3)*sm(3.2,4,t)*(1-sm(6.5,7.5,t))
            return y,max(-22,min(22,-e))*w
        fl=anim.Flyer(rig,obs,path,c['scale'],c['period'],c['phase'],(lambda t,gl=gl:.88*max([0.]+[g(t) for g in gl])),ro,look,c['blinks'],amp=c['amp'])
        for f in range(0,F+2): fl.key(f,(f-1)/FPS)
        print(k,'animated',round(time.time()-t0),'s',flush=True)
    # ---------------- camera: slow crane, then it is pulled along by the big dragon
    cd=bpy.data.cameras.new('Cam'); cam=bpy.data.objects.new('Cam',cd); sc.collection.objects.link(cam); sc.camera=cam; cam.rotation_mode='QUATERNION'; cd.sensor_width=36; cd.clip_start,cd.clip_end=.5,30000; cd.dof.use_dof=True; cd.dof.aperture_fstop=2.0; prev=None; g=np.exp(-(np.arange(-14,15)/7.)**2/2); g/=g.sum()
    def aim(t):
        d=V(paths['dad'](t)); m=V(paths['mom'](t)); b=V((0,0,77)).lerp(V((0,0,106)),sm(.4,3.6,t)); hero=d.lerp(m,.16); w=.87*sm(3.4,7.6,t)+.01*sm(7.8,9.6,t); return b.lerp(hero+V((0,0,3.+13.*sm(7.8,9.7,t))),w)
    for f in range(0,F+2):
        t=(f-1)/FPS; p=V(campos(t)); q=sum((aim(t+(k-14)/24.)*float(g[k]) for k in range(29)),V((0,0,0))); sh=lambda s:env.noise(t*.9,s,.5)*.0045+env.noise(t*2.6,s,3.5)*.0016
        d=(q-p).normalized(); d=(d+V((float(sh(1.)),0,float(sh(5.))))).normalized(); r=d.to_track_quat('-Z','Y')
        roll=math.radians(-2.2*sm(6.5,9.5,t)); r=r@M.Rotation(roll,3,'Z').to_quaternion(); r=-r if prev and prev.dot(r)<0 else r; prev=r
        cam.location,cam.rotation_quaternion=p,r; cam.keyframe_insert('location',frame=f); cam.keyframe_insert('rotation_quaternion',frame=f); cd.lens=22.5+11.*sm(.8,4.4,t)-11.*sm(5.6,8.6,t); cd.keyframe_insert('lens',frame=f); cd.dof.focus_distance=max(14.,(V(paths['dad'](t))-p).length*sm(9.9,3.5,t)*0+min((V(paths['dad'](t))-p).length,260.)); cd.dof.keyframe_insert('focus_distance',frame=f)
    setup(sc); bpy.ops.file.pack_all() if '--pack' in sys.argv else None
    out=os.path.join(ROOT,'scene_preview.blend' if preview else 'scene.blend'); bpy.ops.wm.save_as_mainfile(filepath=out,compress=True); print('SAVED',out,round(time.time()-t0),'s',flush=True)
def setup(sc):
    r=sc.render; r.engine='CYCLES'; r.resolution_x,r.resolution_y,r.resolution_percentage=2048,858,100; r.use_motion_blur=True; r.motion_blur_shutter=.3; r.use_persistent_data=True; c=sc.cycles; c.samples=256; c.use_adaptive_sampling=True; c.adaptive_threshold=.015; c.use_denoising=True; c.denoiser='OPENIMAGEDENOISE'
    c.max_bounces,c.diffuse_bounces,c.glossy_bounces,c.transmission_bounces,c.transparent_max_bounces=7,3,3,4,40; c.sample_clamp_indirect=6; c.caustics_reflective=c.caustics_refractive=False; v=sc.view_settings; v.view_transform='AgX'; v.look='AgX - Punchy'; v.exposure=.62; r.image_settings.file_format='PNG'; r.image_settings.color_depth='16'
if __name__=='__main__': build('--preview' in sys.argv)
