# Flight animation: procedural wing-beat, travelling body wave, head stabilisation, banking along a spline path
import bpy, math, numpy as np
from mathutils import Matrix as M, Vector as V, Quaternion as Q
sin,cos,pi=math.sin,math.cos,math.pi; rad=math.radians
def rot(ax,deg): return M.Rotation(rad(deg),3,ax)
class Flyer:
    """period = seconds per wing beat; glide(t) in 0..1 blends the flap into a gliding pose; path(t) -> world position"""
    def __init__(s,rig,obs,path,scale,period,phase=0.,glide=lambda t:0.,roar=lambda t:0.,look=None,blinks=(),bank=1.,amp=1.):
        s.rig,s.obs,s.path,s.scale,s.period,s.phase,s.glide,s.roar,s.look,s.blinks,s.bank,s.amp=rig,obs,path,scale,period,phase,glide,roar,look,blinks,bank,amp
        s.R={b.name:b.matrix_local.to_3x3() for b in rig.data.bones}; s.prev={}
        for pb in rig.pose.bones: pb.rotation_mode='QUATERNION'
    def frame(s,t):
        """returns root matrix, {bone: rotation about armature axes}, billow, blink"""
        ph=2*pi*(t/s.period+s.phase); g=s.glide(t); a=s.amp*(1-g); B={}
        # down-stroke is faster than the up-stroke
        w=lambda lag:sin((ph-lag)-.32*sin(ph-lag)); d=lambda lag:cos(ph-lag)
        bend=max(0.,-d(.35))                                    # up-stroke: wing folds and sweeps back
        for side,sg in (('L',1),('R',-1)):
            up=lambda x:-x*sg                                   # positive x lifts the wing (rotation about body axis Y)
            hum=6+4*g+a*34*w(0.); fore=-3-5*g+a*(23*w(.62)-9*bend); f=a*(17*w(1.15))+3*g
            B['hum'+side]=rot('Z',sg*(-7*a*d(0.)+a*9*bend))@rot('Y',up(hum))@rot('X',-9*a*d(.1))
            B['fore'+side]=rot('Z',sg*(-20*a*bend+4*g))@rot('Y',up(fore))
            for i in range(4):
                B[f'f{i}a'+side]=rot('Z',sg*(a*bend*(15-3*i)*(1 if i else 1.2)))@rot('Y',up(f*(.62+.07*i)-2)); B[f'f{i}b'+side]=rot('Y',up(a*(11+2*i)*w(1.7+.12*i)+3*g)); B[f'f{i}c'+side]=rot('Y',up(a*(12+2*i)*w(2.25+.12*i)+5*g))
            B['thigh'+side]=rot('X',7+4*a*w(1.1)+(2 if sg>0 else -2)); B['shin'+side]=rot('X',-4+4*a*w(1.7)); B['foot'+side]=rot('X',10+5*w(2.2)*a); B['farm'+side]=rot('X',-12+5*a*w(.8)); B['fpaw'+side]=rot('X',-8+5*a*w(1.3))
        B['chest']=rot('X',-3.5*a*w(.55)); B['hips']=rot('X',4.*a*w(.9))
        for k in range(1,5): B[f'neck{k}']=rot('X',(2.4*a*w(.5+.22*k)+(-2.5 if k<3 else 2.6)*(1+.3*sin(.9*t+s.phase*9))))@rot('Z',1.6*sin(.8*t+k*.4+s.phase*7))
        lk=s.look(t) if s.look else (0,0); ro=s.roar(t)
        for k in (2,3,4): B[f'neck{k}']=rot('Z',lk[0]*.2)@rot('X',lk[1]*.15-ro*3)@B[f'neck{k}']
        B['head']=rot('Z',lk[0]*.4)@rot('X',lk[1]*.55-5*a*w(1.35)-ro*9+2)@rot('Y',2.5*sin(.7*t+s.phase*5)); B['jaw']=rot('X',ro*30+1.2+1.0*sin(ph*.5))
        T=s.turn(t) if hasattr(s,'turn') else 0.
        for k in range(1,9): B[f'tail{k}']=rot('X',(3.1+.35*k)*a*w(1.2+.42*k)+1.1*sin(1.1*t-.5*k+s.phase*5))@rot('Z',2.6*sin(1.25*t-.55*k+s.phase*8)+T*.5)
        # root: heading from the path, bank from its curvature, bob from the beat
        e=1/12; p0,p1,p2=[V(s.path(t+q*e)) for q in (-1,0,1)]; vel=(p2-p0)/(2*e); acc=(p2-2*p1+p0)/(e*e); fw=vel.normalized(); z=V((0,0,1)); rt=fw.cross(z).normalized()   # rt = dragon's right-hand side
        lat=acc.dot(rt); bank=math.atan2(lat,9.8*3.2)*s.bank; bank=max(-1.0,min(1.0,bank)); upv=(z-fw*z.dot(fw)).normalized(); upv=(upv*cos(bank)+rt*sin(bank)).normalized(); xa=(-fw).cross(upv).normalized(); xa=upv.cross(fw*-1.) if False else (-fw).cross(upv)*-1
        y=-fw; x=y.cross(upv).normalized(); R=M((x,y,upv)).transposed(); pitch=rot('X',2.5*a*w(1.4)-2*g)
        bob=-.42*a*w(.35)*s.scale; X=M.Translation(p1+upv*bob)@(R@pitch).to_4x4()@M.Scale(s.scale,4)
        bil=a*(.95*d(.35))+.45*g+.06*sin(9*t+s.phase*20); bl=max([0.]+[max(0.,1-abs(t-b)/.13)**.6 for b in s.blinks]); return X,B,bil,bl
    def key(s,f,t):
        X,B,bil,bl=s.frame(t); r=s.rig; loc,q,sc=X.decompose(); r.rotation_mode='QUATERNION'
        if 'root' in s.prev and s.prev['root'].dot(q)<0: q=-q
        s.prev['root']=q; r.location,r.rotation_quaternion,r.scale=loc,q,sc
        for c in ('location','rotation_quaternion','scale'): r.keyframe_insert(c,frame=f)
        for n,Rm in B.items():
            L=s.R[n]; qb=(L.inverted()@Rm@L).to_quaternion()
            if n in s.prev and s.prev[n].dot(qb)<0: qb=-qb
            s.prev[n]=qb; pb=r.pose.bones[n]; pb.rotation_quaternion=qb; pb.keyframe_insert('rotation_quaternion',frame=f)
        for o in s.obs:
            sk=o.data.shape_keys
            if not sk: continue
            k=sk.key_blocks.get('billow'); v=bil
            if not k: k=sk.key_blocks.get('blink'); v=bl
            if k: k.value=v; k.keyframe_insert('value',frame=f)
