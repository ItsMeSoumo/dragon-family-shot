# Procedural original dragon: SDF sculpt -> mesh -> skeleton + analytic weights. Rest pose: nose toward -Y, wings spread, Z up.
import bpy, math, random
import numpy as np, openvdb as vdb
from mathutils import Vector as V, Matrix as M
ADULT=dict(head=1.0,eye=1.0,neck=1.0,tail=1.0,wing=1.0,leg=1.0,fat=1.0,horn=1.0,spine=1.0,vox=.021)
BABY=dict(head=1.62,eye=1.38,neck=.52,tail=.62,wing=.66,leg=.8,fat=1.12,horn=.42,spine=.75,vox=.027)
NB=np.array([0,-1.9,.55]); HO=np.array([0,-4.15,1.25]); TB=np.array([0,2.9,.28]); SH=np.array([.62,-1.15,.72])
class Shape:
    def __init__(s,p):
        s.p=p; s.HO=NB+(HO-NB)*p['neck']+np.array([0,0,.12*(p['head']-1)])
    def w(s,reg,q):
        q=np.array(q,float); p=s.p
        if reg=='neck': return NB+(q-NB)*p['neck']
        if reg=='head': return s.HO+(q-HO)*p['head']
        if reg=='tail': return TB+(q-TB)*p['tail']
        if reg=='wing': sg=1 if q[0]>=0 else -1; b=SH*[sg,1,1]; return b+(q-b)*p['wing']
        if reg=='leg':
            b=np.array([np.sign(q[0])*.5,-.9 if q[1]<.6 else 2.1,.0]); return b+(q-b)*p['leg']
        return q*[p['fat'],1,p['fat']]
    def r(s,reg): p=s.p; return dict(neck=.5+.5*p['fat'] if p['neck']==1 else 1.12,head=p['head'],tail=.55+.45*p['fat'],wing=.75+.25*p['wing'],leg=p['leg']*p['fat'],body=p['fat'])[reg]
class SDF:
    def __init__(s,lo,hi,vox):
        s.lo=np.array(lo,float); s.v=vox; s.n=np.ceil((np.array(hi)-s.lo)/vox).astype(int); s.D=np.full(s.n,1.0,np.float32)
    def box(s,lo,hi):
        a=np.clip(((lo-s.lo)/s.v).astype(int)-1,0,s.n); b=np.clip(((hi-s.lo)/s.v).astype(int)+2,0,s.n)
        if (b<=a).any(): return None,None
        sl=tuple(slice(i,j) for i,j in zip(a,b)); g=[(np.arange(i,j,dtype=np.float32)*s.v+l) for i,j,l in zip(a,b,s.lo)]
        return sl,np.meshgrid(*g,indexing='ij',sparse=True)
    def op(s,sl,d,k,mode):
        D=s.D[sl]
        if mode=='add': h=np.maximum(k-np.abs(D-d),0)/k; s.D[sl]=np.minimum(D,d)-h*h*k*.25
        else: e=-d; h=np.maximum(k-np.abs(D-e),0)/k; s.D[sl]=np.maximum(D,e)+h*h*k*.25
    def cone(s,a,b,ra,rb,k=.12,sq=(1,1,1),mode='add'):
        a,b=np.array(a,float),np.array(b,float); sq=np.array(sq,float); m=max(ra,rb)*sq.max()+k+3*s.v
        sl,g=s.box(np.minimum(a,b)-m,np.maximum(a,b)+m)
        if sl is None: return
        A,B=a/sq,b/sq; ab=B-A; L2=max(float(ab@ab),1e-9); P=[gi/q for gi,q in zip(g,sq)]
        t=np.clip(sum((Pi-Ai)*c for Pi,Ai,c in zip(P,A,ab))/L2,0,1)
        d=(np.sqrt(sum((Pi-Ai-t*c)**2 for Pi,Ai,c in zip(P,A,ab)))-(ra+(rb-ra)*t))*sq.min(); s.op(sl,d.astype(np.float32),k,mode)
    def ell(s,c,r,k=.12,rot=None,mode='add'):
        c,r=np.array(c,float),np.array(r,float); m=r.max()+k+3*s.v; sl,g=s.box(c-m,c+m)
        if sl is None: return
        P=[gi-ci for gi,ci in zip(g,c)]
        if rot is not None:
            Rm=np.array(M.Rotation(math.radians(rot[1]),3,rot[0])).T; P=[sum(Rm[i][j]*P[j] for j in range(3)) for i in range(3)]
        q=np.sqrt(sum((Pi/ri)**2 for Pi,ri in zip(P,r))); q2=np.sqrt(sum((Pi/ri**2)**2 for Pi,ri in zip(P,r)))+1e-6
        s.op(sl,(q*(q-1)/q2).astype(np.float32),k,mode)
    def chain(s,pts,rs,k=.1,sq=(1,1,1),n=6,mode='add'):
        P,Rr=spl(pts,n),spl([[r] for r in rs],n)[:,0]
        for i in range(len(P)-1): s.cone(P[i],P[i+1],Rr[i],Rr[i+1],k if i else k,sq,mode)
    def mesh(s):
        g=vdb.FloatGrid(1.0); g.copyFromArray(s.D,tolerance=0.0); g.transform=vdb.createLinearTransform(voxelSize=s.v)
        p,_,q=g.convertToQuads(isovalue=0.0)if False else (lambda t:(t[0],None,t[1]))(g.convertToQuads(isovalue=0.0)); return p+s.lo,q[:,::-1]
def spl(pts,n):   # Catmull-Rom
    p=np.array(pts,float); p=np.vstack([2*p[0]-p[1],p,2*p[-1]-p[-2]]); o=[]
    for i in range(1,len(p)-2):
        for t in np.arange(n)/n: a,b,c,d=p[i-1:i+3]; o.append(.5*(2*b+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
    return np.array(o+[p[-2]])
SPINE=[('tail',(0,9.6,.42)),('tail',(0,8.0,.36)),('tail',(0,6.4,.26)),('tail',(0,4.9,.22)),('body',(0,3.4,.26)),('body',(0,2.0,.3)),('body',(0,.6,.22)),('body',(0,-.9,.22)),('neck',(0,-2.0,.5)),('neck',(0,-2.9,.86)),('neck',(0,-3.6,1.1)),('head',(0,-4.25,1.25))]
SPR=[.035,.085,.15,.24,.42,.62,.76,.84,.56,.43,.38,.37]
WING=dict(sh=(.62,-1.15,.72),el=(2.7,.25,.95),wr=(4.75,-1.75,1.12),f=[[(4.75,-1.75,1.12),(7.0,-2.35,1.12),(9.3,-1.75,1.02),(11.2,-.35,.9)],[(4.75,-1.75,1.12),(6.9,-.75,1.08),(8.8,.85,.98),(9.9,2.7,.86)],[(4.75,-1.75,1.12),(6.1,.25,1.04),(7.0,2.3,.94),(7.4,4.3,.82)],[(4.75,-1.75,1.12),(5.0,.4,1.02),(4.9,2.5,.92),(4.6,4.5,.8)]],hip=(.42,3.3,.42))
MOUTH=lambda y:1.03+.05*np.cos((y+4.9)*3.2)           # height of the lip line (adult head space): a slight smile
def smooth(a,b,x): t=np.clip((x-a)/(b-a),0,1); return t*t*(3-2*t)
def newmesh(name,v,f,smooth_=True):
    me=bpy.data.meshes.new(name); v=np.asarray(v,np.float32); f=np.asarray(f,np.int32); n=f.shape[1]
    me.vertices.add(len(v)); me.vertices.foreach_set('co',v.ravel()); me.loops.add(f.size); me.loops.foreach_set('vertex_index',f.ravel()); me.polygons.add(len(f)); me.polygons.foreach_set('loop_start',np.arange(len(f),dtype=np.int32)*n)
    me.update(calc_edges=True); me.validate()
    if smooth_: me.shade_smooth()
    return me
def attr(me,name,vals,typ='FLOAT'):
    a=me.attributes.new(name,typ,'POINT'); a.data.foreach_set('vector' if typ=='FLOAT_VECTOR' else 'value',np.asarray(vals,np.float32).ravel())
def sculpt_body(S):
    p=S.p; W,Rr=S.w,S.r; f=p['fat']; lo=np.array([-1.75*max(f,p['head']*.75),W('head',(0,-6.55,0))[1],-1.55*max(f,1)]); hi=np.array([-lo[0],W('tail',(0,9.9,0))[1],W('head',(0,0,2.05))[2]+.1]); G=SDF(lo,hi,p['vox'])
    sp=[W(r,q) for r,q in SPINE]; sr=[x*Rr(r) for x,(r,q) in zip(SPR,SPINE)]
    G.chain(sp,sr,.1,(.94,1,1.04),7)
    for sg in (1,-1):
        m=lambda r,q:W(r,(q[0]*sg,q[1],q[2])); b=lambda *r:np.array(r)*f
        G.ell(m('body',(.34,-1.0,-.06)),b(.54,.95,.74),.3); G.ell(m('body',(.46,-1.1,.52)),b(.36,.62,.36),.22,('Z',18*sg))        # pectoral + shoulder
        G.ell(m('body',(.40,.35,.35)),b(.36,1.1,.34),.3); G.ell(m('body',(.36,2.25,.12)),b(.36,.78,.46),.25)                       # lat, haunch
        G.chain([m('body',(.5,-1.15,.68)),m('wing',(1.3,-.65,.82)),m('wing',(2.0,-.2,.9))],[.34*f,.23*Rr('wing'),.15*Rr('wing')],.22)       # wing root muscle
        l=Rr('leg')
        G.chain([m('body',(.5,-1.15,-.3)),m('leg',(.82,-.55,-.72)),m('leg',(.86,-.2,-.92))],[.27*l,.19*l,.12*l],.14); G.chain([m('leg',(.86,-.2,-.92)),m('leg',(.78,-.75,-1.08)),m('leg',(.72,-1.05,-1.1))],[.125*l,.09*l,.085*l],.07)
        G.chain([m('body',(.46,2.1,-.05)),m('leg',(.86,2.45,-.5)),m('leg',(.92,2.55,-.72))],[.42*l,.29*l,.19*l],.18); G.chain([m('leg',(.92,2.55,-.72)),m('leg',(.8,3.35,-.62)),m('leg',(.74,3.85,-.66))],[.19*l,.12*l,.1*l],.08)
        for foot,d in (((.72,-1.05,-1.1),-1),((.74,3.85,-.66),1)):
            for a in (-.55,0,.55):
                x,y,z=foot; e=(x+math.sin(a)*.3,y+d*.33*math.cos(a),z-.1); G.chain([m('leg',foot),m('leg',((x+e[0])/2,(y+e[1])/2,z+.02)),m('leg',e)],[.09*l,.068*l,.05*l],.05,n=3)
        h=p['head']; H=lambda *q:W('head',(q[0]*sg,q[1],q[2])); e_=lambda *r:np.array(r)*h
        G.ell(H(.37,-4.46,1.02),e_(.24,.46,.31),.14*h); G.ell(H(.25,-5.45,1.12),e_(.15,.50,.14),.12*h)                   # jaw muscle, lip
        G.ell(H(.42,-4.98,1.12),e_(.14,.28,.10),.1*h)                                                                          # cheekbone
        G.ell(H(.15,-6.06,1.20),e_(.105,.15,.095),.07*h)
    h=p['head']; H=lambda *q:W('head',q); e_=lambda *r:np.array(r)*h
    G.ell(H(0,-4.52,1.30),e_(.48,.70,.38),.16*h); G.cone(H(0,-4.95,1.24),H(0,-6.0,1.10),.35*h,.20*h,.14*h,(1.18,1,.92)); G.cone(H(0,-4.75,1.56),H(0,-5.95,1.26),.10*h,.06*h,.10*h); G.cone(H(0,-5.92,1.27),H(0,-6.02,1.33),.07*h,.03*h,.06*h)
    G.cone(H(0,-4.5,.88),H(0,-5.92,.93),.27*h,.12*h,.1*h,(1.35,1,.78)); G.ell(H(0,-5.98,.93),e_(.16,.15,.115),.07*h); G.cone(H(0,-5.95,.86),H(0,-5.85,.66),.07*h,.012*h,.06*h)     # lower jaw + chin
    for sg in (1,-1):
        H=lambda *q:W('head',(q[0]*sg,q[1],q[2]))
        G.ell(H(.49,-4.86,1.345),e_(.17,.215,.165)*(p['eye']**.8),.05*h,mode='sub')                                         # eye socket
        G.chain([H(.17,-5.42,1.40),H(.35,-5.10,1.50),H(.53,-4.78,1.60),H(.60,-4.46,1.64),H(.58,-4.2,1.60)],[.05*h,.095*h,.115*h,.09*h,.03*h],.06*h)     # brow ridge
        G.chain([H(.36,-5.13,1.20),H(.49,-4.88,1.155),H(.52,-4.6,1.22)],[.035*h,.05*h,.04*h],.05*h,n=4)                                       # lower lid
        G.ell(H(.195,-6.14,1.225),e_(.040,.075,.036),.035*h,('Z',-35*sg),'sub')                                               # nostril
    y0=H(0,-4.62,0)[1]; y1=H(0,-6.5,0)[1]; sl,g=G.box(np.array([lo[0],y1,W('head',(0,0,.7))[2]]),np.array([hi[0],y0,W('head',(0,0,1.4))[2]]))   # mouth slit
    yh=(g[1]-S.HO[1])/h+HO[1]; zh=(g[2]-S.HO[2])/h+HO[2]; d=(np.abs(zh-MOUTH(yh))-.012-.010*smooth(-4.8,-5.8,yh))*h; d=np.maximum(d,(yh+4.72)*h); G.op(sl,np.broadcast_to(d,G.D[sl].shape).astype(np.float32),.03*h,'sub')
    return G.mesh()
def headspace(S,v): return (v-S.HO)/S.p['head']+HO
def grid(A,B,ns,nt,scal=.13,sag=.05,up=0):   # ruled membrane between two curves with scalloped edge
    vs=[];st=[]
    for i in range(ns+1):
        for j in range(nt+1):
            t=j/nt; s=i/ns*(1-scal*math.sin(math.pi*t)**.8*(i/ns)); a,b=A(s),B(s); q=a+(b-a)*t; w=np.linalg.norm(b-a); q=q+np.array([0,0,1])*(-sag*w*math.sin(math.pi*t)); vs.append(q); st.append((s,t))
    f=[(i*(nt+1)+j,i*(nt+1)+j+1,(i+1)*(nt+1)+j+1,(i+1)*(nt+1)+j) for i in range(ns) for j in range(nt)]; return np.array(vs),np.array(f),np.array(st)
def curve(P):
    P=np.array(P); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; L/=L[-1]; return lambda s:np.array([np.interp(s,L,P[:,k]) for k in range(3)])
def blade(base,tip,width,thick,side,n=9):   # curved leaf blade (dorsal spine)
    base,tip,side=[np.array(x,float) for x in(base,tip,side)]; up=tip-base; L=np.linalg.norm(up); u=up/L; nrm=np.cross(u,side); vs=[];f=[]
    for i in range(n+1):
        t=i/n; w=width*(1-t)**.75*(1+.35*math.sin(math.pi*min(1,t*1.6))); c=base+up*t+side*(.28*L*t*t)
        for a in range(8): q=2*math.pi*a/8; ca,sa=math.cos(q),math.sin(q); vs.append(c+side*w*ca+nrm*thick*(1-t*.9)*np.sign(sa)*abs(sa)**1.4)
        if i: f+=[((i-1)*8+a,(i-1)*8+(a+1)%8,i*8+(a+1)%8,i*8+a) for a in range(8)]
    return np.array(vs),np.array(f)
def horn(pts,rs,n=26,m=12,ring=.06):
    P=spl(pts,max(2,n//(len(pts)-1))); Rr=spl([[r] for r in rs],max(2,n//(len(pts)-1)))[:,0]; vs=[];f=[]
    for i in range(len(P)):
        d=P[min(i+1,len(P)-1)]-P[max(i-1,0)]; d/=np.linalg.norm(d); u=np.cross(d,[0,0,1.]); u/=np.linalg.norm(u)+1e-9; w=np.cross(d,u); r=max(Rr[i],.004)*(1+ring*math.sin(i*2.1))
        vs+=[P[i]+r*(u*math.cos(2*math.pi*a/m)+w*math.sin(2*math.pi*a/m)) for a in range(m)]
        if i: f+=[((i-1)*m+a,(i-1)*m+(a+1)%m,i*m+(a+1)%m,i*m+a) for a in range(m)]
    return np.array(vs),np.array(f)
def skeleton(S):
    B=[]; W=S.w; add=lambda n,a,b,par:B.append((n,np.array(a,float),np.array(b,float),par))
    sp=[W(r,q) for r,q in SPINE]; c=spl(sp,8); add('root',W('body',(0,.6,.22)),W('body',(0,.0,.22)),None)
    ys=np.array([0,.9,1.9,2.9]); at=lambda y:np.array([0,y,np.interp(-y,-c[:,1],c[:,2])])
    add('chest',at(-.1),at(NB[1]),'root'); add('hips',at(.6),at(2.9),'root')
    yn=np.linspace(NB[1],S.HO[1],5); [add(f'neck{i+1}',at(yn[i]),at(yn[i+1]),'chest' if i==0 else f'neck{i}') for i in range(4)]
    add('head',at(S.HO[1]),W('head',(0,-5.9,1.2)),'neck4'); add('jaw',W('head',(0,-4.6,1.0)),W('head',(0,-5.85,.92)),'head')
    yt=np.linspace(2.9,W('tail',(0,9.6,0))[1],9); [add(f'tail{i+1}',at(yt[i]),at(yt[i+1]),'hips' if i==0 else f'tail{i}') for i in range(8)]
    for s,sg in (('L',1),('R',-1)):
        w=lambda q:W('wing',(q[0]*sg,q[1],q[2])); l=lambda q:W('leg',(q[0]*sg,q[1],q[2])); b=lambda q:W('body',(q[0]*sg,q[1],q[2]))
        add('hum'+s,w(WING['sh']),w(WING['el']),'chest'); add('fore'+s,w(WING['el']),w(WING['wr']),'hum'+s)
        for i,f in enumerate(WING['f']): add(f'f{i}a'+s,w(f[0]),w(f[1]),'fore'+s); add(f'f{i}b'+s,w(f[1]),w(f[2]),f'f{i}a'+s); add(f'f{i}c'+s,w(f[2]),w(f[3]),f'f{i}b'+s)
        add('farm'+s,b((.5,-1.15,-.3)),l((.86,-.2,-.92)),'chest'); add('fpaw'+s,l((.86,-.2,-.92)),l((.72,-1.3,-1.1)),'farm'+s)
        add('thigh'+s,b((.46,2.1,-.05)),l((.92,2.55,-.72)),'hips'); add('shin'+s,l((.92,2.55,-.72)),l((.74,3.85,-.66)),'thigh'+s); add('foot'+s,l((.74,3.85,-.66)),l((.74,4.2,-.76)),'shin'+s)
    return B
def segdist(v,a,b): ab=b-a; t=np.clip(((v-a)@ab)/(ab@ab),0,1); return np.linalg.norm(v-a-t[:,None]*ab,axis=1)
def setweights(ob,names,Wt):
    for j,n in enumerate(names):
        w=Wt[:,j]; ix=np.where(w>.004)[0]
        if not len(ix): continue
        g=ob.vertex_groups.new(name=n); q=np.round(w[ix]*50).astype(int)
        for lv in np.unique(q):
            if lv: g.add(ix[q==lv].tolist(),lv/50,'REPLACE')
def dist_weights(v,B,names,soft):
    D=np.stack([segdist(v,a,b)*(1 if not n.startswith(('farm','fpaw','thigh','shin','foot','hum')) else 1.0) for n,a,b,_ in B if n in names],1)
    rad={'root':.75,'chest':.8,'hips':.6}; R0=np.array([rad.get(n,.32 if n.startswith('neck') else .1) for n in names]); D=D-R0; w=np.exp(-(D-D.min(1,keepdims=True))/soft); w[w<.02]=0; return w/w.sum(1,keepdims=True)
def build(name,p,mats,coll):
    """mats: dict skin, membrane, horn, eye"""
    S=Shape(p); B=skeleton(S); W=S.w; h=p['head']; bd={n:(a,b) for n,a,b,_ in B}
    arm=bpy.data.armatures.new(name+'_rig'); rig=bpy.data.objects.new(name+'_rig',arm); coll.objects.link(rig); bpy.context.view_layer.objects.active=rig; bpy.ops.object.mode_set(mode='EDIT')
    for n,a,b,par in B:
        e=arm.edit_bones.new(n); e.head,e.tail=a,b
        if par: e.parent=arm.edit_bones[par]
    bpy.ops.object.mode_set(mode='OBJECT'); obs=[]
    def obj(nm,me,mat):
        o=bpy.data.objects.new(name+nm,me); coll.objects.link(o); me.materials.append(mat); o.parent=rig; o.modifiers.new('Arm','ARMATURE').object=rig; obs.append(o); return o
    # ---- body
    v,f=sculpt_body(S); f=f if ((np.cross(v[f[:200,1]]-v[f[:200,0]],v[f[:200,2]]-v[f[:200,0]]))).any() else f
    sp=spl([W(r,q) for r,q in SPINE],10); near=np.argmin(((v[:,None,1:]-sp[None,::2,1:])**2).sum(2),1) if len(v)<4e5 else np.argmin(np.abs(v[:,1][:,None]-sp[None,::2,1]),1)
    c=sp[::2][near]; rel=v-c; ang=np.arctan2(rel[:,2],np.abs(rel[:,0])); hs=headspace(S,v); inhead=smooth(-4.0,-4.5,hs[:,1])
    legd=np.min(np.stack([segdist(v,*bd[n]) for n in bd if n[:4] in('farm','fpaw','thig','shin','foot')],1),1); leg=smooth(.62,.3,legd)*(rel[:,2]<.1)
    belly=smooth(-.35,-.85,ang)*(1-leg*.9)*(1-inhead)+inhead*smooth(1.06,.92,hs[:,2])
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(sp[::2],axis=0),axis=1))][near]+rel[:,1]*1.0*0; along=v[:,1]
    nrm=rel/(np.linalg.norm(rel,axis=1,keepdims=True)+1e-6); per=.21*(.6+.4*p['fat']); sc=((along/per)%1.0); scute=(sc**2.2-.45)*belly*(1-inhead)*smooth(8.5*p['tail']+1,5*p['tail'],along); v=v+nrm*(scute*.05)[:,None]
    me=newmesh(name+'_body',v,f); attr(me,'rest',v,'FLOAT_VECTOR'); attr(me,'belly',belly); attr(me,'headm',inhead)
    mouth=smooth(.045,.012,np.abs(hs[:,2]-MOUTH(hs[:,1])))*smooth(-4.70,-4.8,hs[:,1])*smooth(.0,.02,0.0+(np.abs(hs[:,2]-MOUTH(hs[:,1]))<.03)*.05); attr(me,'mouth',mouth)
    attr(me,'ridge',smooth(.9,1.45,ang)*(1-inhead)); ew=np.minimum(*[np.linalg.norm(hs-np.array([s*.5,-4.86,1.37]),axis=1) for s in(1,-1)]); attr(me,'eyering',smooth(.34,.2,ew))
    names=[n for n,_,_,_ in B if n!='jaw' and not n.startswith(('fore','f0','f1','f2','f3'))]; w=dist_weights(v,B,names,.13)
    jw=smooth(.03,-.03,hs[:,2]-MOUTH(hs[:,1]))*smooth(-4.45,-4.95,hs[:,1])*(hs[:,1]<-4.3); w=np.c_[w*(1-jw[:,None]),jw]; o=obj('_body',me,mats['skin']); setweights(o,names+['jaw'],w)
    # ---- eyes
    for s,sg in (('L',1),('R',-1)):
        r=.178*h*p['eye']**.8; cen=np.array(W('head',(.388*sg,-4.855,1.345))); import bmesh
        fz=np.array([sg*.80,-.60,.0]); fz/=np.linalg.norm(fz); uy=np.array([0,0,1.]); ux=np.cross(uy,fz); Q=np.stack([ux,uy,fz],1)
        def ball(nu,nv): bm=bmesh.new(); bmesh.ops.create_uvsphere(bm,u_segments=nu,v_segments=nv,radius=1.0); me=bpy.data.meshes.new('eye'); bm.to_mesh(me); bm.free(); me.shade_smooth(); a=np.empty(len(me.vertices)*3,np.float32); me.vertices.foreach_get('co',a); return me,a.reshape(-1,3)
        me,vv=ball(48,32); attr(me,'rest',vv,'FLOAT_VECTOR'); vv=vv.copy(); vv[:,2]+=.09*np.clip((vv[:,2]-.72)/.28,0,1)**.7
        me.vertices.foreach_set('co',((vv@Q.T)*r+cen).astype(np.float32).ravel()); me.update(); o=obj('_eye'+s,me,mats['eye']); setweights(o,['head'],np.ones((len(vv),1)))
        # lids: spherical bands hinged on the horizontal eye axis; angles measured from straight ahead
        lv,lf,bl=[],[],[]; nu,nv=30,10; tilt=math.radians(16)*(1 if p['horn']>.6 else -.2)
        for up,a0,a1,closed in ((1,math.radians(27 if p['horn']>.6 else 44),math.radians(125),math.radians(-20)),(-1,math.radians(36),math.radians(125),math.radians(22))):
            k0=len(lv)
            for iv in range(nv+1):
                for iu in range(nu+1):
                    th=math.pi*(iu/nu)*.98+.03; e=(a0*(math.sin(th)**.45)+(a1-a0)*iv/nv)*up; ec=(closed*(1 if up>0 else -1)+(a1-closed*(1 if up>0 else -1)*up)*iv/nv*1.0) if False else (closed+(a1*up-closed)*iv/nv)
                    rr_=1.075+.05*math.exp(-(iv/1.3)**2)
                    def P_(a): q=np.array([math.cos(th),math.sin(th)*math.sin(a),math.sin(th)*math.cos(a)])*rr_; ct,st_=math.cos(tilt*sg*-1),math.sin(tilt*sg*-1); q=np.array([q[0]*ct-q[1]*st_,q[0]*st_+q[1]*ct,q[2]]); return Q@q*r+cen
                    lv.append(P_(e)); bl.append(P_(ec))
            for iv in range(nv):
                for iu in range(nu): a=k0+iv*(nu+1)+iu; q=(a,a+1,a+nu+2,a+nu+1); lf.append(q if up<0 else q[::-1])
        lv=np.array(lv); me=newmesh(name+'_lid'+s,lv,np.array(lf)); attr(me,'rest',lv,'FLOAT_VECTOR'); attr(me,'headm',np.ones(len(lv))); attr(me,'eyering',np.full(len(lv),.75)); o=bpy.data.objects.new(name+'_lid'+s,me); coll.objects.link(o); me.materials.append(mats['skin']); o.parent=rig
        o.shape_key_add(name='Basis'); k1=o.shape_key_add(name='blink'); k1.value=0; k1.data.foreach_set('co',np.array(bl,np.float32).ravel()); o.modifiers.new('Arm','ARMATURE').object=rig; setweights(o,['head'],np.ones((len(lv),1))); m=o.modifiers.new('So','SOLIDIFY'); m.thickness=.03*h*.6; m.offset=1; m=o.modifiers.new('Su','SUBSURF'); m.levels=m.render_levels=1; obs.append(o)
    # ---- hard parts: horns, teeth, claws, dorsal blades
    hv,hf,hw,off=[],[],[],0; allb=[n for n,_,_,_ in B]
    def hard(vf,bone):
        nonlocal off
        vv,ff=vf; hv.append(vv); hf.append(ff+off); off+=len(vv); hw.append((bone,len(vv)))
    hn=p['horn']
    for sg in (1,-1):
        H=lambda *q:W('head',(q[0]*sg,q[1],q[2])); G2=lambda b,q:W('head',tuple(np.array(b)+(np.array(q)-np.array(b))*hn)*np.array([1,1,1])) if False else W('head',((b[0]+(q[0]-b[0])*hn)*sg,b[1]+(q[1]-b[1])*hn,b[2]+(q[2]-b[2])*hn))
        def H_(pts,rs,**k): hard(horn([G2(pts[0],q) for q in pts],[r*h*(hn**.45) for r in rs],**k),'head')
        H_([(.24,-4.50,1.42),(.40,-3.92,1.86),(.58,-3.15,2.16),(.66,-2.45,2.12),(.62,-1.95,2.0)],[.155,.135,.1,.06,.008],n=36,m=16)
        H_([(.46,-4.3,1.36),(.74,-3.92,1.52),(.94,-3.4,1.55),(1.0,-3.0,1.48)],[.10,.08,.05,.006],n=24)
        H_([(.46,-4.36,1.12),(.68,-4.08,1.12),(.82,-3.74,1.06)],[.075,.055,.005],n=16); H_([(.40,-4.52,.92),(.52,-4.28,.82),(.58,-4.0,.72)],[.06,.042,.004],n=14)
        for b_,t_,r_ in (((.50,-4.86,1.64),(.60,-4.62,1.80),.045),((.58,-4.62,1.68),(.72,-4.34,1.86),.055),((.60,-4.40,1.66),(.76,-4.06,1.80),.05)): hard(horn([G2(b_,b_),G2(b_,[(x+y)/2+(.02 if k==2 else 0) for k,(x,y) in enumerate(zip(b_,t_))]),G2(b_,t_)],[r_*h,r_*.65*h,.003],n=10,m=10,ring=0),'head')
        for j,(y,ln) in enumerate(((-6.0,.17),(-5.80,.09),(-5.60,.10),(-5.40,.08),(-5.2,.065))):   # upper teeth
            x=(.135,.235,.29,.335,.37)[j]; z=float(MOUTH(y)); hard(horn([H(x,y,z+.05),H(x*1.03,y,z-.03),H(x*1.0,y+.02,z-ln)],[.040*h*(1.2 if j in(0,2) else .8),.032*h*(1.2 if j in(0,2) else .8),.003],n=8,m=8,ring=0),'head')
        hard(horn([H(.155,-5.90,.95),H(.175,-5.91,1.05),H(.17,-5.89,1.17)],[.032*h,.026*h,.003],n=8,m=8,ring=0),'jaw')
        l=S.r('leg')
        for foot,d,bn in (((.72,-1.05,-1.1),-1,'fpaw'),((.74,3.85,-.66),1,'foot')):
            for a in (-.55,0,.55):
                x,y,z=foot; q=lambda t,dz:W('leg',((x+math.sin(a)*.3*t)*sg,y+d*.33*math.cos(a)*t,z+dz)); hard(horn([q(.95,-.08),q(1.25,-.10),q(1.5,-.2)],[.052*l,.04*l,.003],n=10,m=8,ring=0),bn+('L' if sg>0 else 'R'))
        wt=lambda q:W('wing',(q[0]*sg,q[1],q[2])); hard(horn([wt((4.72,-1.8,1.15)),wt((4.75,-2.15,1.32)),wt((4.9,-2.45,1.22))],[.085*S.r('wing'),.06*S.r('wing'),.004],n=14),'fore'+('L' if sg>0 else 'R'))
    ch=spl([W(r,q) for r,q in SPINE],40); rr=spl([[x*S.r(r)] for x,(r,q) in zip(SPR,SPINE)],40)[:,0]; Ls=np.r_[0,np.cumsum(np.linalg.norm(np.diff(ch,axis=0),axis=1))]; T=Ls[-1]; s=.55*p['tail']; i=0; bodyb=['chest','hips','root']+[f'neck{k}' for k in range(1,5)]+[f'tail{k}' for k in range(1,9)]
    while s<T-.35*h:
        u=s/T; q=np.array([np.interp(s,Ls,ch[:,k]) for k in range(3)]); r=np.interp(s,Ls,rr); size=(.20+.42*math.exp(-((u-.80)/.13)**2)+.22*math.exp(-((u-.45)/.2)**2))*p['spine']*(.55+.45*min(1,u*5)); tang=np.array([0,1.,0]); base=q+np.array([0,0,r*.93])
        # sit on real surface
        m_=(np.abs(v[:,0])<.06)&(np.abs(v[:,1]-q[1])<.05); base[2]=v[m_][:,2].max()-.05 if m_.any() else base[2]
        hard(blade(base,base+np.array([0,size*.55,size*.95]),size*.30,.035+.05*size,tang),min(bodyb,key=lambda n:segdist(base[None],*bd[n])[0])); s+=.20+.36*size; i+=1
    vv=np.vstack(hv); me=newmesh(name+'_horn',vv,np.vstack(hf)); attr(me,'rest',vv,'FLOAT_VECTOR'); o=obj('_horn',me,mats['horn']); k=0; grp={}
    for bn,n in hw: grp.setdefault(bn,[]).extend(range(k,k+n)); k+=n
    for bn,ix in grp.items(): o.vertex_groups.new(name=bn).add(ix,1.0,'REPLACE')
    # ---- wings: flesh (arm + fingers) by SDF, membrane as ruled panels
    for s_,sg in (('L',1),('R',-1)):
        w=lambda q:W('wing',(abs(q[0]),q[1],q[2])); rw=S.r('wing'); vx=.026 if p['wing']>.9 else .024
        F=[spl([w(q) for q in f_],8) for f_ in WING['f']]; allp=np.vstack(F+[w(WING['sh'])[None],w(WING['el'])[None]]); G=SDF(allp.min(0)-.45,allp.max(0)+.45,vx)
        sh,el,wr=w(WING['sh']),w(WING['el']),w(WING['wr']); G.chain([sh,(sh+el)/2+[0,.02,.05],el],[.23*rw,.19*rw,.135*rw],.08); G.ell((sh*.55+el*.45),np.array([.62,.2,.21])*rw,.15,('Z',32)); G.chain([el,(el+wr)/2+[0,-.05,.04],wr],[.135*rw,.125*rw,.10*rw],.08); G.ell(el*.65+wr*.35,np.array([.6,.17,.16])*rw,.12,('Z',-44)); G.ell(wr,np.array([.16,.16,.13])*rw,.08)
        for i,c_ in enumerate(F):
            n=len(c_)
            for j in range(n-1):
                a,b=j/(n-1),(j+1)/(n-1); rf=lambda t:(.085*(1-t)**.8+.014)*rw*(1.12 if i==0 else .92)*(1+.35*math.exp(-((t-.36)/.035)**2)+.3*math.exp(-((t-.68)/.03)**2)); G.cone(c_[j],c_[j+1],rf(a),rf(b),.04)
        vv,ff=G.mesh(); names=['hum','fore']+[f'f{i}{x}' for i in range(4) for x in 'abc']; Bw=[(n[:-1],a,b,None) for n,a,b,_ in B if n.endswith('L') and n[:-1] in names]; D=np.stack([segdist(vv,a,b) for n in names for (m2,a,b,_) in Bw if m2==n],1); ww=np.exp(-(D-D.min(1,keepdims=True))/.05); ww[ww<.02]=0; ww/=ww.sum(1,keepdims=True)
        flip=np.array([sg,1,1]); vv=vv*flip; ff=ff if sg>0 else ff[:,::-1]; me=newmesh(name+'_arm'+s_,vv,ff); attr(me,'rest',vv,'FLOAT_VECTOR'); attr(me,'belly',np.zeros(len(vv))); attr(me,'arm',np.ones(len(vv))); o=obj('_arm'+s_,me,mats['skin']); setweights(o,[n+s_ for n in names],ww)
        # membrane rays with bone weights
        nm=names+['chest','hips']; ix={n:i for i,n in enumerate(nm)}
        def fw(i):
            def g(s):
                x=np.zeros(len(nm)); a=smooth(.27,.39,s); b=smooth(.6,.74,s); x[ix[f'f{i}a']]=1-a; x[ix[f'f{i}b']]=a*(1-b); x[ix[f'f{i}c']]=a*b; return x
            return g
        hip=W('body',WING['hip']); mid=W('body',(.60,.9,.42)); path=[wr,el,(sh*.75+el*.25),mid,hip]; Pc=np.array(path); Lp=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Pc,axis=0),axis=1))]; Lp/=Lp[-1]
        def pw(s):
            x=np.zeros(len(nm)); K=[('fore',Lp[0]),('fore',Lp[1]*.8),('hum',Lp[1]*1.25),('hum',Lp[2]*.95),('chest',Lp[2]*1.12),('chest',Lp[3]),('hips',Lp[4])]
            for (n1,s1),(n2,s2) in zip(K,K[1:]):
                if s1<=s<=s2: t=(s-s1)/(s2-s1+1e-9); x[ix[n1]]+=1-t; x[ix[n2]]+=t; return x
            x[ix['hips']]=1; return x
        rays=[(curve(c_),fw(i)) for i,c_ in enumerate(F)]+[(curve(path),pw)]; mv,mf,mw,ms,o_=[],[],[],[],0
        for i in range(4):
            A,B_=rays[i],rays[i+1]; vs,fs,st=grid(A[0],B_[0],46,22,.17 if i<3 else .2,.035); mv.append(vs); mf.append(fs+o_); o_+=len(vs); mw.append(np.array([(1-t)*A[1](s)+t*B_[1](s) for s,t in st])); ms.append(np.c_[st,np.full(len(st),i)])
        # leading-edge membrane shoulder - elbow - wrist
        nk=W('neck',(.36,-2.05,.55)) ; e1=curve([nk,(sh+wr)/2+np.array([-.2,-.28,.02])*rw,wr]); e2=curve([sh,el,wr]); vs,fs,st=grid(lambda s:e2(s),lambda s:e1(s),30,12,0,.02); mv.append(vs); mf.append(fs+o_); wl=[]
        for s,t in st:
            x=np.zeros(len(nm)); b=smooth(.45,.62,s); c0=smooth(.22,.0,s); x[ix['chest']]=c0; x[ix['hum']]=(1-b)*(1-c0); x[ix['fore']]=b*(1-c0); wl.append(x)
        mw.append(np.array(wl)); ms.append(np.c_[st,np.full(len(st),4)])
        vv=np.vstack(mv)*flip; ff=np.vstack(mf); ff=ff if sg<0 else ff[:,::-1]; me=newmesh(name+'_mem'+s_,vv,ff); attr(me,'rest',vv,'FLOAT_VECTOR'); st=np.vstack(ms); attr(me,'mem',st,'FLOAT_VECTOR')
        o=bpy.data.objects.new(name+'_mem'+s_,me); coll.objects.link(o); me.materials.append(mats['membrane']); o.parent=rig; o.shape_key_add(name='Basis'); k1=o.shape_key_add(name='billow'); k1.value=0; bl=np.sin(np.pi*st[:,1])*np.sin(np.pi*np.clip(st[:,0],0,1)**.8*.62)*(st[:,2]<4); k1.data.foreach_set('co',(vv+np.c_[np.zeros((len(vv),2)),bl*.62*p['wing']]).astype(np.float32).ravel()); k1.slider_min=-1.5; k1.slider_max=1.5
        o.modifiers.new('Arm','ARMATURE').object=rig; setweights(o,[n+s_ for n in names]+['chest','hips'],np.vstack(mw)); m=o.modifiers.new('Sub','SUBSURF'); m.levels=m.render_levels=1; obs.append(o)
    # ---- fins: ear frills + tail rudder
    fv,ff,fw_,fs_,o_=[],[],[],[],0
    for sg in (1,-1):
        H=lambda *q:W('head',(q[0]*sg,q[1],q[2])); R_=[curve([H(.44,-4.3,1.36),H(.86,-3.75,1.5),H(1.0,-3.0,1.48)]),curve([H(.46,-4.3,1.24),H(.88,-3.7,1.22),H(1.08,-3.15,1.12)]),curve([H(.46,-4.32,1.12),H(.76,-3.85,1.0),H(.86,-3.5,.84)])] if hn>.6 else [curve([H(.44,-4.3,1.4),H(.8,-3.95,1.58),H(.98,-3.55,1.62)]),curve([H(.46,-4.3,1.26),H(.86,-3.9,1.3),H(1.08,-3.55,1.24)]),curve([H(.46,-4.32,1.1),H(.74,-4.0,1.04),H(.88,-3.75,.92)])]
        for a,b in zip(R_,R_[1:]): vs,fs,st=grid(a,b,16,10,.22,.04); fv.append(vs); ff.append(fs+o_); o_+=len(vs); fw_.append(('head',len(vs))); fs_.append(np.c_[st,np.full(len(st),6)])
        t=lambda q:W('tail',(q[0]*sg,q[1],q[2])); R_=[curve([t((.02,8.2,.38)),t((.55,8.55,.40)),t((1.15,9.4,.42)),t((1.35,10.3,.42))]),curve([t((.02,8.7,.39)),t((.42,9.3,.42)),t((.72,10.1,.44)),t((.8,10.75,.44))]),curve([t((.0,9.2,.4)),t((.03,9.8,.43)),t((.05,10.3,.44)),t((.03,10.7,.44))])]
        for a,b in zip(R_,R_[1:]): vs,fs,st=grid(a,b,20,10,.2,.03); fv.append(vs); ff.append(fs+o_); o_+=len(vs); fw_.append(('tail8',len(vs))); fs_.append(np.c_[st,np.full(len(st),6)])
    vv=np.vstack(fv); me=newmesh(name+'_fin',vv,np.vstack(ff)); attr(me,'rest',vv,'FLOAT_VECTOR'); attr(me,'mem',np.vstack(fs_),'FLOAT_VECTOR'); o=obj('_fin',me,mats['membrane']); k=0; grp={}
    for bn,n in fw_: grp.setdefault(bn,[]).extend(range(k,k+n)); k+=n
    for bn,ix in grp.items(): o.vertex_groups.new(name=bn).add(ix,1.0,'REPLACE')
    print(name,'built',{o.name:len(o.data.vertices) for o in obs},flush=True); return rig,obs
