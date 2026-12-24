# World: eroded mountain range, horseshoe gorge, waterfalls, lake, pine forest, mist cards, clouds, aerial haze
import bpy, math, os, random
import numpy as np
from mathutils import Vector as V, Matrix as M
from mats import N, new, mix, rng, math_, A
from dragon import newmesh, attr, spl, smooth
TEX=None; HAZE=None; SUN=np.array([-.86,-.13,.50]); SUN=SUN/np.linalg.norm(SUN)
# ---------------------------------------------------------------- vectorised gradient noise
_r=np.random.default_rng(11); _P=np.r_[_r.permutation(512),]; _P=np.r_[_P,_P,_P]; _G=_r.normal(size=(512,3)); _G/=np.linalg.norm(_G,axis=1,keepdims=True); _G=_G.astype(np.float32)
def noise(x,y,z=0.):
    x,y,z=np.broadcast_arrays(np.asarray(x,np.float32),np.asarray(y,np.float32),np.asarray(z,np.float32)); xi,yi,zi=[np.floor(q).astype(np.int32) for q in(x,y,z)]; xf,yf,zf=x-xi,y-yi,z-zi; f=lambda t:t*t*t*(t*(t*6-15)+10); u,v,w=f(xf),f(yf),f(zf); out=0
    for a in(0,1):
        for b in(0,1):
            for c in(0,1):
                g=_G[_P[_P[_P[(xi+a)&511]+((yi+b)&511)]+((zi+c)&511)]&511]; d=g[...,0]*(xf-a)+g[...,1]*(yf-b)+g[...,2]*(zf-c); out=out+d*(u if a else 1-u)*(v if b else 1-v)*(w if c else 1-w)
    return out*1.6
def fbm(x,y,z=0.,o=5,g=.5,l=2.03,ridge=False):
    s=0;a=1.;t=0;prev=1.
    for i in range(o):
        n=noise(x,y,z+i*17.3)
        if ridge: n=(1-np.abs(n)*1.35); n=np.clip(n,0,1)**2*prev; prev=np.clip(n*1.6,0,1)
        s=s+a*n; t+=a; a*=g; x,y,z=x*l,y*l,z*l
    return s/t
# ---------------------------------------------------------------- hydraulic + thermal erosion (virtual pipes)
def erode(h,cell,it=220,rain=.010,Kc=.9,Ks=.32,Kd=.35,ev=.02,talus=.95):
    h=h.astype(np.float32)/cell; w=np.zeros_like(h); sd=np.zeros_like(h); F=[np.zeros_like(h) for _ in range(4)]; dt=.22; sh=[(0,-1),(0,1),(1,-1),(1,1)]
    def S(a,ax,d): b=np.roll(a,d,ax); i=[slice(None)]*2; i[ax]=0 if d==1 else -1; b[tuple(i)]=a[tuple(i)]; return b
    for k in range(it):
        w+=rain*dt; H=h+w
        for j,(ax,d) in enumerate(sh): F[j]=np.maximum(0,F[j]*.98+dt*9.8*(H-S(H,ax,d)))
        K=np.minimum(1,w/(sum(F)*dt+1e-6)); F=[f*K for f in F]; inn=S(F[1],0,-1)*0
        inn=np.zeros_like(h)
        for j,(ax,d) in enumerate(sh): q=np.roll(F[j],-d,ax); i=[slice(None)]*2; i[ax]=-1 if d==1 else 0; q[tuple(i)]=0; inn+=q
        w2=np.maximum(0,w+dt*(inn-sum(F))); sp=np.minimum(2.5,(sum(F)+inn)*.5/(np.maximum(.03,(w+w2)*.5))); w=w2; gx,gy=np.gradient(h); sl=np.sqrt(gx*gx+gy*gy); C=Kc*np.minimum(.8,.05+sl/np.sqrt(1+sl*sl))*sp*np.minimum(1,w*12)*.09
        e=np.where(C>sd,Ks*(C-sd),Kd*(C-sd))*dt; e=np.clip(e,-.05,.05); h-=e; sd+=e; mv=0
        for ax,d in sh: mv=mv+S(sd,ax,d)
        sd=sd*.45+mv*.1375; w*=1-ev*dt
        if k%2==0:
            for ax,d in sh: df=h-S(h,ax,d); m=np.clip(df-talus,0,.5)*.12; h-=m; q=np.roll(m,-d,ax); i=[slice(None)]*2; i[ax]=-1 if d==1 else 0; q[tuple(i)]=0; h+=q
    return h*cell
# ---------------------------------------------------------------- layout functions
CURVE=[(-235,-420),(-205,-300),(-160,-190),(-122,-95),(-80,-24),(-38,4),(38,4),(84,-24),(130,-96),(172,-190),(215,-300),(245,-420)]
def river_x(y): return 26*np.sin(np.maximum(y,0)/95.)*smooth(20,160,y)
def plateau(x,y):
    r=np.abs(x-river_x(y)); hills=34*fbm(x/210.,y/210.,3.,4)+9*fbm(x/48.,y/48.,9.,4)+95*fbm(x/420.,y/420.,5.,3,ridge=True)*smooth(70,420,r)
    h=101+hills*smooth(34,130,r)+smooth(150,900,y)*70+smooth(90,520,np.abs(x))*60-5.2*smooth(44,33,r); h=h-46*smooth(-40,-380,y); return h
def gorge():
    c=spl(CURVE,40); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))]; n=int(L[-1]/.66); s=np.linspace(0,L[-1],n); P=np.stack([np.interp(s,L,c[:,k]) for k in(0,1)],1)
    for _ in range(12): P[1:-1]=(P[:-2]+2*P[1:-1]+P[2:])/4
    T=np.gradient(P,axis=0); T/=np.linalg.norm(T,axis=1,keepdims=True); O=np.stack([-T[:,1],T[:,0]],1); return P,O,s    # O points into the rock
def gridmesh(name,X,Y,Z,at=None):
    a,b=X.shape; i=np.arange(a*b).reshape(a,b); f=np.stack([i[:-1,:-1],i[1:,:-1],i[1:,1:],i[:-1,1:]],-1).reshape(-1,4); me=newmesh(name,np.stack([X,Y,Z],-1).reshape(-1,3),f)
    for k,v in (at or {}).items(): attr(me,k,np.broadcast_to(v,X.shape).ravel())
    return me
def put(name,me,mat,coll):
    o=bpy.data.objects.new(name,me); coll.objects.link(o)
    if mat: me.materials.append(mat)
    return o
# ---------------------------------------------------------------- materials
def haze_group():
    g=bpy.data.node_groups.new('AerialHaze','ShaderNodeTree'); g.interface.new_socket('Shader',in_out='INPUT',socket_type='NodeSocketShader'); a=g.interface.new_socket('Amount',in_out='INPUT',socket_type='NodeSocketFloat'); a.default_value=1.; g.interface.new_socket('Shader',in_out='OUTPUT',socket_type='NodeSocketShader')
    i=g.nodes.new('NodeGroupInput'); o=g.nodes.new('NodeGroupOutput'); geo=N(g,'NewGeometry'); d=N(g,'CameraData').outputs['View Distance']; z=N(g,'SeparateXYZ',{0:geo.outputs['Position']}); 
    far=math_(g,'SUBTRACT',1.,math_(g,'POWER',2.71828,math_(g,'DIVIDE',d,-7200.))); hi=rng(g,z.outputs[2],0.,2200.,1.,.55); far=math_(g,'MULTIPLY',far,hi)
    # valley mist: denser near the lake and near the foot of the falls
    dx=N(g,'VectorMath',{0:geo.outputs['Position'],1:(0.,-25.,0.)},operation='DISTANCE').outputs[1]; low=math_(g,'POWER',2.71828,math_(g,'DIVIDE',N(g,'Math',{0:z.outputs[2],1:0.},operation='MAXIMUM').outputs[0],-20.)); near=math_(g,'MULTIPLY',math_(g,'MULTIPLY',low,rng(g,dx,30.,230.,.55,.08)),rng(g,d,40.,220.))
    f=N(g,'Math',{0:math_(g,'ADD',far,near),1:.94},operation='MINIMUM').outputs[0]; lp=N(g,'LightPath').outputs['Is Camera Ray']; f=math_(g,'MULTIPLY',math_(g,'MULTIPLY',f,lp),i.outputs[1])
    vd=N(g,'VectorMath',{0:geo.outputs['Incoming'],1:tuple(-SUN)},operation='DOT_PRODUCT').outputs[1]; col=mix(g,rng(g,vd,-.2,.95),(.30,.50,.84),(1.0,.76,.48)); em=N(g,'Emission',{0:col,1:.60}); g.links.new(N(g,'MixShader',{0:f,1:i.outputs[0],2:em.outputs[0]}).outputs[0],o.inputs[0]); return g
def finish(t,out,sh,amt=1.):
    n=t.nodes.new('ShaderNodeGroup'); n.node_tree=HAZE; n.inputs[1].default_value=amt; t.links.new(sh,n.inputs[0]); t.links.new(n.outputs[0],out.inputs[0])
def add_haze(m,amt=1.):
    t=m.node_tree; o=next(n for n in t.nodes if n.type=='OUTPUT_MATERIAL'); s=o.inputs[0].links[0].from_socket; finish(t,o,s,amt)
def img(t,f,vec,col=True):
    p=os.path.join(TEX,f); im=bpy.data.images.load(p,check_existing=True)
    if not col: im.colorspace_settings.name='Non-Color'
    n=N(t,'TexImage',{0:vec},image=im,projection='BOX',projection_blend=.35); return n.outputs[0]
def sc(t,v,s): return N(t,'VectorMath',{0:v,'Scale':s},operation='SCALE').outputs[0]
def land(name,far=False,cliff=False):
    m,t,out=new(name); geo=N(t,'NewGeometry'); P=geo.outputs['Position']; nz=N(t,'SeparateXYZ',{0:geo.outputs['Normal']}).outputs[2]; pz=N(t,'SeparateXYZ',{0:P}).outputs[2]
    a,b=(1/210.,1/47.) if far else (1/34.,1/7.5); wp=N(t,'VectorMath',{0:P,1:sc(t,N(t,'TexNoise',{'Vector':sc(t,P,a*1.7),'Detail':3.}).outputs[1],14. if not far else 90.)},operation='ADD').outputs[0]
    R='rock_face_03' if cliff else 'aerial_rocks_02'; r1=img(t,R+'_diff_2k.jpg',sc(t,wp,a)); r2=img(t,'cliff_side_diff_2k.jpg',sc(t,wp,b)); h1=img(t,R+'_disp_2k.jpg',sc(t,wp,a),False); h2=img(t,'cliff_side_disp_2k.jpg',sc(t,wp,b),False)
    n0=N(t,'TexNoise',{'Vector':sc(t,P,a*.45),'Detail':7.,'Roughness':.62}).outputs[0]; n1=N(t,'TexNoise',{'Vector':sc(t,P,b*2.),'Detail':6.}).outputs[0]
    rock=mix(t,.5 if not far else .12,r1,r2); rock=mix(t,.55 if not far else .72,rock,(.20,.205,.205) if cliff else (.115,.130,.158)); st=N(t,'TexNoise',{'Vector':N(t,'VectorMath',{0:P,1:(a*.5,a*.5,a*(5. if not far else 1.6))},operation='MULTIPLY').outputs[0],'Detail':5.}).outputs[0]
    rock=mix(t,1.,rock,mix(t,rng(t,st,.35,.65),(.78,.79,.82),(1.22,1.16,1.06)),'MULTIPLY'); rock=mix(t,1.,rock,mix(t,rng(t,n0,.3,.7),(.72,.74,.80),(1.25,1.18,1.05)),'MULTIPLY'); hgt=math_(t,'ADD',h1,math_(t,'MULTIPLY',h2,.4 if not far else .08))
    g1=img(t,'leafy_grass_diff_2k.jpg',sc(t,P,1/5. if not far else 1/60.)); grass=mix(t,.6,g1,mix(t,rng(t,n0,.35,.65),(.040,.120,.012),(.19,.24,.030))); grass=mix(t,1.,grass,mix(t,rng(t,n1,.3,.7),(.6,.65,.6),(1.4,1.35,1.2)),'MULTIPLY')
    gm=rng(t,math_(t,'ADD',nz,math_(t,'MULTIPLY',math_(t,'SUBTRACT',n1,.5),.55)),.60 if not cliff else .50,.80 if not cliff else .66); wet=1.
    if far: gm=math_(t,'MULTIPLY',gm,rng(t,math_(t,'ADD',pz,math_(t,'MULTIPLY',math_(t,'SUBTRACT',n0,.5),900.)),520.,900.,1.,0.))
    c=mix(t,gm,rock,grass); rough=.88
    if cliff:
        moss=rng(t,math_(t,'ADD',n0,math_(t,'MULTIPLY',nz,.55)),.50,.66); c=mix(t,math_(t,'MULTIPLY',moss,.88),c,mix(t,rng(t,n1,.35,.65),(.030,.080,.012),(.13,.19,.028))); w=A(t,'wet'); w=math_(t,'MULTIPLY',w,rng(t,n0,.25,.6)); c=mix(t,w,c,mix(t,1.,c,(.30,.34,.36),'MULTIPLY')); rough=rng(t,w,0,1,.88,.28)
    bump=N(t,'Bump',{'Strength':.95 if not far else .8,'Distance':1.1 if not far else 14.,'Height':hgt}); b2=N(t,'Bump',{'Strength':.5,'Distance':.25 if not far else 3.,'Height':n1,'Normal':bump.outputs[0]})
    if far:
        s1=math_(t,'ADD',pz,math_(t,'MULTIPLY',math_(t,'SUBTRACT',n0,.5),620.)); s2=math_(t,'ADD',nz,math_(t,'MULTIPLY',math_(t,'SUBTRACT',hgt,.7),.30)); sn=math_(t,'MULTIPLY',rng(t,s1,820.,1180.),rng(t,s2,.50,.66)); c=mix(t,sn,c,(.83,.87,.93)); rough=rng(t,sn,0,1,.9,.55)
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':rough,'Specular IOR Level':.3,'Normal':b2.outputs[0]}); finish(t,out,p.outputs[0]); return m
def timer(t,rate,F):          # value node that runs linearly with time (24 fps frames 1..F)
    v=N(t,'Value'); s=v.outputs[0]; s.default_value=0.; s.keyframe_insert('default_value',frame=1); s.default_value=rate*(F-1)/24.; s.keyframe_insert('default_value',frame=F); return s
def fallmat(name,F,dens=1.,strands=1.,seed=0.):
    m,t,out=new(name); s=N(t,'SeparateXYZ',{0:A(t,'fall',1)}); u,ta,dr=s.outputs; T=timer(t,1.,F); tt=math_(t,'SUBTRACT',ta,T)
    def ns(fu,ft,det,sd,rough=.6): return N(t,'TexNoise',{'Vector':N(t,'CombineXYZ',{0:math_(t,'MULTIPLY',u,fu),1:math_(t,'MULTIPLY',tt,ft),2:sd+seed}).outputs[0],'Scale':1.,'Detail':det,'Roughness':rough,'Distortion':.25}).outputs[0]
    a,b,c=ns(.16*strands,1.5,4.,1.),ns(.75*strands,2.3,6.,5.),ns(3.2*strands,3.6,5.,9.,.7); q=math_(t,'ADD',math_(t,'ADD',math_(t,'MULTIPLY',a,.42),math_(t,'MULTIPLY',b,.36)),math_(t,'MULTIPLY',c,.22))
    ed=A(t,'edge'); th=rng(t,dr,0.,1.,.30,.47); al=rng(t,math_(t,'SUBTRACT',q,math_(t,'ADD',th,math_(t,'MULTIPLY',ed,.30))),0.,.17/dens); al=math_(t,'MULTIPLY',al,.96)
    col=mix(t,rng(t,q,.38,.62),(.42,.62,.70),(.95,.98,1.)); col=mix(t,rng(t,dr,0.,.12,1.,0.),col,(.16,.40,.42)); bp=N(t,'Bump',{'Strength':.7,'Distance':.7,'Height':q})
    p=N(t,'BsdfPrincipled',{'Base Color':col,'Roughness':.38,'Specular IOR Level':.45,'Normal':bp.outputs[0]}); tr=N(t,'BsdfTranslucent',{0:col}); w=N(t,'MixShader',{0:.42,1:p.outputs[0],2:tr.outputs[0]}); 
    g=t.nodes.new('ShaderNodeGroup'); g.node_tree=HAZE; g.inputs[1].default_value=.8; t.links.new(w.outputs[0],g.inputs[0]); t.links.new(N(t,'MixShader',{0:al,1:N(t,'BsdfTransparent').outputs[0],2:g.outputs[0]}).outputs[0],out.inputs[0]); return m
def lakemat(F):
    m,t,out=new('Lake'); P=N(t,'NewGeometry').outputs['Position']; T=timer(t,1.,F); d=N(t,'VectorMath',{0:P,1:(0.,-16.,0.)},operation='DISTANCE').outputs[1]; dirv=N(t,'VectorMath',{0:N(t,'VectorMath',{0:P,1:(0.,-10.,0.)},operation='SUBTRACT').outputs[0]},operation='NORMALIZE').outputs[0]; fl=N(t,'VectorMath',{0:P,1:N(t,'VectorMath',{0:dirv,'Scale':math_(t,'MULTIPLY',T,-3.2)},operation='SCALE').outputs[0]},operation='ADD').outputs[0]
    def w4(v,s_,sp,det): return N(t,'TexNoise',{'Vector':v,'W':math_(t,'MULTIPLY',T,sp),'Scale':s_,'Detail':det,'Roughness':.58},noise_dimensions='4D').outputs[0]
    r1,r2,r3=w4(fl,.16,.5,5.),w4(P,.045,.3,3.),w4(fl,.55,.7,7.); h=math_(t,'ADD',math_(t,'MULTIPLY',r1,.6),math_(t,'MULTIPLY',r2,1.6)); amp=rng(t,d,20.,240.,1.,.32)
    fo=math_(t,'ADD',rng(t,d,18.,150.,.36,-.24),math_(t,'ADD',math_(t,'MULTIPLY',r3,.62),math_(t,'MULTIPLY',r1,.3))); fo=rng(t,fo,.52,.72); c=mix(t,rng(t,d,20.,330.),(.045,.24,.25),(.008,.075,.098)); c=mix(t,fo,c,(.86,.93,.95)); bp=N(t,'Bump',{'Strength':amp,'Distance':1.5,'Height':h}); bp2=N(t,'Bump',{'Strength':math_(t,'MULTIPLY',fo,.6),'Distance':.5,'Height':r3,'Normal':bp.outputs[0]})
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':rng(t,fo,0,1,.045,.6),'IOR':1.33,'Normal':bp2.outputs[0]}); finish(t,out,p.outputs[0],.75); return m
def mistmat(name,F,col,strength,scale,speed,soft=1.,shade=.5):
    m,t,out=new(name); uv=N(t,'TexCoord').outputs['UV']; c=N(t,'VectorMath',{0:uv,1:(.5,.5,0.)},operation='DISTANCE').outputs[1]; T=timer(t,speed,F); oi=N(t,'ObjectInfo').outputs['Random']; vv=N(t,'VectorMath',{0:N(t,'VectorMath',{0:uv,1:(scale,scale*.6,1.)},operation='MULTIPLY').outputs[0],1:N(t,'CombineXYZ',{0:math_(t,'MULTIPLY',oi,37.),1:math_(t,'MULTIPLY',T,-1.),2:math_(t,'ADD',math_(t,'MULTIPLY',oi,91.),math_(t,'MULTIPLY',T,.35))}).outputs[0]},operation='ADD').outputs[0]
    n=N(t,'TexNoise',{'Vector':vv,'Scale':1.,'Detail':7.,'Roughness':.55,'Distortion':.6}).outputs[0]; a=math_(t,'MULTIPLY',rng(t,c,.5,.05/soft),rng(t,n,.36,.74)); a=N(t,'Math',{0:a,1:1.6},operation='POWER').outputs[0]; a=math_(t,'MULTIPLY',a,strength); fade=rng(t,N(t,'CameraData').outputs['View Distance'],15.,90.); a=math_(t,'MULTIPLY',a,fade)
    sun=mix(t,rng(t,n,.35,.75),tuple(x*shade for x in col),col); em=N(t,'Emission',{0:sun,1:1.}); t.links.new(N(t,'MixShader',{0:a,1:N(t,'BsdfTransparent').outputs[0],2:em.outputs[0]}).outputs[0],out.inputs[0]); return m
def pinemat():
    m,t,out=new('Pine'); r=N(t,'ObjectInfo').outputs['Random']; h=A(t,'tip'); hh=A(t,'hgt'); br=A(t,'bark'); c=mix(t,r,(.012,.055,.022),(.055,.115,.018)); c=mix(t,math_(t,'MULTIPLY',h,.75),c,mix(t,r,(.08,.19,.04),(.24,.26,.04))); c=mix(t,1.,c,mix(t,hh,(.45,.48,.5),(1.25,1.2,1.05)),'MULTIPLY'); c=mix(t,br,c,(.09,.055,.035))
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':.72,'Specular IOR Level':.25}); tr=N(t,'BsdfTranslucent',{0:mix(t,1.,c,(1.5,1.7,.8),'MULTIPLY')}); finish(t,out,N(t,'MixShader',{0:math_(t,'MULTIPLY',math_(t,'SUBTRACT',1.,br),.3),1:p.outputs[0],2:tr.outputs[0]}).outputs[0]); return m
# ---------------------------------------------------------------- vegetation
def pine(seed,H=22.,lod=0):
    R=random.Random(seed); vs,fs,tip,hg,bk=[],[],[],[],[]; W=R.uniform(.19,.25)*H; lean=(R.uniform(-.02,.02),R.uniform(-.02,.02)); ax=lambda z:np.array([lean[0]*z,lean[1]*z,z])
    def tri(a,b,c,ta,tb,tc,b_=0):
        k=len(vs); vs.extend((a,b,c)); fs.append((k,k+1,k+2)); tip.extend((ta,tb,tc)); hg.extend([q[2]/H for q in(a,b,c)]); bk.extend([b_]*3)
    n=6; rr=lambda z:.021*H*(1-z/H)**.9+.01
    for i in range(4):
        z0,z1=H*i/4,H*(i+1)/4*.99
        for k in range(n):
            a,b=2*math.pi*k/n,2*math.pi*(k+1)/n; p=lambda q,z:ax(z)+np.array([rr(z)*math.cos(q),rr(z)*math.sin(q),0]); tri(p(a,z0),p(b,z0),p(b,z1),0,0,0,1); tri(p(a,z0),p(b,z1),p(a,z1),0,0,0,1)
    whorls=(30,15)[lod]; z=.10*H
    for w in range(whorls):
        f=w/(whorls-1); z=H*(.09+.90*f**.92); L=W*(1-f)**.80*(1 if f>.07 else .75)+.25; nb=(8,6)[lod]; off=R.random()*6.28
        for b in range(nb):
            az=off+2*math.pi*b/nb+R.uniform(-.25,.25); l=L*R.uniform(.72,1.12); d=np.array([math.cos(az),math.sin(az),0]); s=np.array([-d[1],d[0],0]); dr=.30+.22*(1-f)+R.uniform(-.06,.08); c0=ax(z); spine=lambda q:c0+d*l*q+np.array([0,0,-dr*l*q*(1.0-.38*q)]); m=(7,3)[lod]
            for j in range(m):
                q0=j/m; q1=min(1.,(j+1.55)/m); wd=l*(.34 if lod==0 else .42)*(1-q0*.72)*R.uniform(.8,1.15); a,e=spine(q0),spine(q1); g=np.array([0,0,-.10*l*(1-q0)]); tri(a,e,a*.45+e*.55+s*wd+g,.1,.9,1.); tri(a,a*.45+e*.55-s*wd+g,e,.1,1.,.9)
                if lod==0: tri(a,e,(a+e)/2+g*2.6+s*R.uniform(-.1,.1)*l,.0,.55,.25)
    k=len(vs); a=ax(H*1.03)
    for q in range(4): tri(ax(H*.95)+.25*np.array([math.cos(q*1.57),math.sin(q*1.57),0]),ax(H*.95)+.25*np.array([math.cos(q*1.57+1.57),math.sin(q*1.57+1.57),0]),a,.5,.5,1.)
    me=newmesh(f'Pine{lod}_{seed}',vs,fs,False); attr(me,'tip',tip); attr(me,'hgt',hg); attr(me,'bark',bk); return me
def boulder(seed):
    import bmesh; bm=bmesh.new(); bmesh.ops.create_icosphere(bm,subdivisions=4,radius=1.); me=bpy.data.meshes.new('Rock%d'%seed); bm.to_mesh(me); bm.free(); a=np.empty(len(me.vertices)*3,np.float32); me.vertices.foreach_get('co',a); a=a.reshape(-1,3); r=np.random.default_rng(seed)
    for _ in range(9): d=r.normal(size=3); d/=np.linalg.norm(d); c=r.uniform(.55,.85); q=a@d; a=a-np.outer(np.maximum(0,q-c),d)*.92
    a=a*(1+.16*fbm(a[:,0]*1.6+seed*7,a[:,1]*1.6,a[:,2]*1.6,4))[:,None]*[1.15,.95,.8]; me.vertices.foreach_set('co',a.astype(np.float32).ravel()); me.update(); me.shade_smooth(); return me
def scatter(name,pts,scl,yaw,idx,meshes,mat,coll,tilt=.04):
    src=bpy.data.collections.new(name+'_src'); 
    for i,me in enumerate(meshes): o=bpy.data.objects.new(f'{name}_{i:02d}',me); me.materials.clear(); me.materials.append(mat); src.objects.link(o)
    me=bpy.data.meshes.new(name+'_pts'); me.vertices.add(len(pts)); me.vertices.foreach_set('co',np.asarray(pts,np.float32).ravel()); r=np.random.default_rng(5); attr(me,'sc',scl); a=me.attributes.new('idx','INT','POINT'); a.data.foreach_set('value',np.asarray(idx,np.int32)); attr(me,'rt',np.c_[r.normal(0,tilt,(len(pts),2)),yaw],'FLOAT_VECTOR')
    o=put(name,me,None,coll); g=bpy.data.node_groups.new(name,'GeometryNodeTree'); g.interface.new_socket('Geometry',in_out='INPUT',socket_type='NodeSocketGeometry'); g.interface.new_socket('Geometry',in_out='OUTPUT',socket_type='NodeSocketGeometry'); n=g.nodes; L=g.links.new; gi,go=n.new('NodeGroupInput'),n.new('NodeGroupOutput'); ci=n.new('GeometryNodeCollectionInfo'); ci.inputs['Collection'].default_value=src; ci.inputs['Separate Children'].default_value=True; ci.inputs['Reset Children'].default_value=True; ip=n.new('GeometryNodeInstanceOnPoints'); ip.inputs['Pick Instance'].default_value=True
    def na(nm,ty): q=n.new('GeometryNodeInputNamedAttribute'); q.data_type=ty; q.inputs[0].default_value=nm; return next(s for s in q.outputs if s.enabled and s.name=='Attribute')
    L(gi.outputs[0],ip.inputs['Points']); L(ci.outputs[0],ip.inputs['Instance']); L(na('idx','INT'),ip.inputs['Instance Index']); er=n.new('FunctionNodeEulerToRotation'); L(na('rt','FLOAT_VECTOR'),er.inputs[0]); L(er.outputs[0],ip.inputs['Rotation']); L(na('sc','FLOAT'),ip.inputs['Scale']); L(ip.outputs[0],go.inputs[0]); o.modifiers.new('Scatter','NODES').node_group=g; return o
def normals(X,Y,Z): gx=np.gradient(Z,axis=0)/np.gradient(X,axis=0); gy=np.gradient(Z,axis=1)/np.gradient(Y,axis=1); return 1/np.sqrt(1+gx*gx+gy*gy)
# ---------------------------------------------------------------- build
def build(tex,F,coll,q=1.):
    """q scales terrain/forest density: 1 = final, 0.5 = preview"""
    global TEX,HAZE; TEX=tex; HAZE=haze_group(); r=np.random.default_rng(3); P,O,s=gorge(); mr=land('Terrain'); mc=land('Cliff',cliff=True); mf=land('Mountains',far=True)
    # gorge walls
    n=len(P); top=plateau(P[:,0]+O[:,0]*11,P[:,1]+O[:,1]*11); rows=200; k=np.arange(rows)/(rows-1.); S,K=np.meshgrid(s,k,indexing='ij'); Tp=top[:,None]; Z=-8+(Tp+8)*K; c=.5*s[-1]; mid=np.exp(-((S-c)/36)**4)
    fx,fy=P[:,0][:,None],P[:,1][:,None]; col=fbm(S/17.,Z/70.,1.,4,ridge=True); big=fbm(S/60.,Z/75.,4.,3); fine=fbm(S/5.5,Z/4.2,7.,5); lay=Z/13.+.9*fbm(S/50.,Z/40.,8.,3); lf=lay-np.floor(lay); led=smooth(0,.72,lf)-smooth(.80,1.,lf); c1=fbm(S/26.+.6*big,Z/150.,1.,3,ridge=True); c2=fbm(S/8.5+.8*big,Z/46.,2.,4,ridge=True); blk=fbm(np.floor(S/6.5+.7*fine)*.77,np.floor(Z/11.+.35*np.sin(S/6.)+.5*fine)*.83,3.,1); D=17*(c1-.4)+7.5*(c2-.35)+15*big+2.2*fine+5.0*blk+3.0*(led-.5)*(big>-.05)+17*(1-K)**3; D=D*(1-.72*mid)+mid*(-3-3*np.sin(K*3.1)); D*=smooth(1.,.93,K)*.85+.15
    X=fx-O[:,0][:,None]*D; Y=fy-O[:,1][:,None]*D; Z=Z+.9*fbm(S/4.,Z/4.,3.,3)*smooth(0,.1,K)*smooth(1,.9,K); ext=np.array([1.5,4.,8.,14.,20.]); xe=fx-O[:,0][:,None]*D[:,-1:]+O[:,0][:,None]*ext; ye=fy-O[:,1][:,None]*D[:,-1:]+O[:,1][:,None]*ext; ze=Tp*(1-smooth(0,14,ext))+plateau(xe,ye)*smooth(0,14,ext)+np.array([.5,.8,.5,.1,-1.5])
    X,Y,Z=np.c_[X,xe],np.c_[Y,ye],np.c_[Z,ze]; wet=np.exp(-((np.c_[S,np.repeat(s[:,None],5,1)]-c)/48)**2); put('GorgeWalls',gridmesh('GorgeWalls',X,Y,Z,{'wet':wet}),mc,coll)
    # plateau heightfield, cut away inside the gorge
    st=2.3/q; x=np.arange(-760,761,st,dtype=np.float32); y=np.arange(-425,1000,st,dtype=np.float32); X,Y=np.meshgrid(x,y,indexing='ij'); H=plateau(X,Y); Pq=P[::5]; Oq=O[::5]; sdv=np.empty(X.size,np.float32); xy=np.stack([X.ravel(),Y.ravel()],1)
    for i in range(0,len(xy),40000): d=xy[i:i+40000,None]-Pq[None]; j=(d**2).sum(2).argmin(1); sdv[i:i+40000]=(d[np.arange(len(j)),j]*Oq[j]).sum(1)
    sd=sdv.reshape(X.shape); Hc=np.where(sd<16,-40+(H+40)*smooth(3,14,sd)-1.8*smooth(24,12,sd),H); put('Plateau',gridmesh('Plateau',X,Y,Hc),mr,coll)
    # mountain range with real erosion
    cs=11./q; x2=np.arange(-6200,6201,cs,dtype=np.float32); y2=np.arange(560,8400,cs,dtype=np.float32); X2,Y2=np.meshgrid(x2,y2,indexing='ij'); wx,wy=X2+260*fbm(X2/900.,Y2/900.,2.,3),Y2+260*fbm(X2/900.,Y2/900.,6.,3); rd=fbm(wx/2100.,wy/2100.,3.,7,.47,ridge=True); env=smooth(700,3300,Y2)*(.55+.45*smooth(300,2600,np.abs(X2+250)))
    pk=lambda px,py,h,w:h*np.maximum(0,1-(np.hypot((X2-px),(Y2-py)*.9)/w))**1.25; H2=150+90*fbm(X2/600.,Y2/600.,1.,4)+1750*rd*env+pk(-900,3900,1500,1700)+pk(780,3300,1020,1250)+pk(1900,4600,1500,1900)+pk(-2500,4300,1250,1700)+pk(150,5600,1700,2000)+pk(-420,2300,330,800); H2=H2+330*env*(fbm(wx/640.,wy/640.,12.,6,.52,ridge=True)-.35); H2=erode(H2,cs,170,talus=1.75); sl=1-normals(X2,Y2,H2); H2=H2+smooth(.05,.35,sl)*(95*(fbm(wx/210.+H2/900.,wy/210.,15.,5,.55,ridge=True)-.35)+30*fbm(X2/60.,Y2/60.,18.,4,.55,ridge=True))
    H2-=smooth(980,880,Y2)*smooth(800,720,np.abs(X2))*70; put('Mountains',gridmesh('Mountains',X2,Y2,H2),mf,coll)
    # water
    lk=put('Lake',gridmesh('Lake',*np.meshgrid(np.linspace(-330,330,60),np.linspace(-640,40,60),indexing='ij'),np.zeros((60,60))),lakemat(F),coll); yr=np.linspace(-1,420,120); xr=np.linspace(-37,37,24); Xr=river_x(yr)[None]+xr[:,None]; rv=put('River',gridmesh('River',Xr,np.broadcast_to(yr,Xr.shape),np.full(Xr.shape,98.6)),lk.data.materials[0],coll)
    def falls(name,base,out,zt,zb,w,v0,mat,dy,nu=110,nt=120,wob=1.):
        G=9.8; T=math.sqrt(2*(zt-zb)/G); u=np.linspace(-1,1,nu); ta=np.linspace(-.9,T,nt); U,Ta=np.meshgrid(u,ta,indexing='ij'); f=np.maximum(Ta,0); drop=.5*G*f*f; sp=1+.16*(drop/(zt-zb)); lx=U*w/2*sp+wob*1.6*noise(U*3.+dy,drop/26.,dy)*smooth(0,20,drop); of=v0*Ta+dy+wob*1.8*noise(U*4.+dy*3,drop/18.,3.+dy)*smooth(0,14,drop)
        ox,oy=out; X=base[0]+lx*oy*-1+of*ox; Y=base[1]+lx*ox+of*oy; Zz=zt-drop; me=gridmesh(name,X,Y,Zz,{'edge':np.abs(U)**5}); attr(me,'fall',np.stack([lx,Ta,drop/(zt-zb)],-1).reshape(-1,3),'FLOAT_VECTOR'); o=put(name,me,mat,coll); return o
    A_=fallmat('FallsCore',F,1.25,1.,0.); B_=fallmat('FallsStrands',F,.85,1.5,20.); C_=fallmat('FallsSpray',F,.6,2.4,40.)
    falls('FallsBack',(0,3.),(0,-1),98.6,-1,70,2.6,A_,-1.6); falls('FallsMid',(0,3.),(0,-1),98.7,-1,67,3.3,B_,-.3); falls('FallsFront',(0,3.),(0,-1),98.8,-1,62,4.2,C_,.6)
    for fi,(ss,wd) in enumerate(((c-104,9.),(c+142,13.),(c+158,4.))): i=int(np.searchsorted(s,ss)); falls(f'SideFall{fi}',P[i]-O[i]*4.5,tuple(-O[i]),float(top[i])-1.5,-1,wd,2.2,B_,1.,16,70,.5)
    # forest: near plateau + ledges, then mountain slopes
    nz=normals(X,Y,H); m=int(21000*q); cand=np.c_[r.uniform(-640,640,m*4),r.uniform(-400,960,m*4)]; ij=np.clip(((cand-[x[0],y[0]])/st).astype(int),0,[len(x)-1,len(y)-1]); ok=(sd[ij[:,0],ij[:,1]]>7)&(nz[ij[:,0],ij[:,1]]>.66)&(np.abs(cand[:,0]-river_x(cand[:,1]))>40)&(fbm(cand[:,0]/70.,cand[:,1]/70.,13.,3)>-.28); cand=cand[ok][:m]; ij=ij[ok][:m]; z=H[ij[:,0],ij[:,1]]-.5
    pm=pinemat(); hi=[pine(i) for i in range(6)]; lo=[pine(20+i,22.,1) for i in range(5)]; dc=np.hypot(cand[:,0],cand[:,1]+260); nr=dc<620; sz=r.uniform(.62,1.45,len(cand))*(1+.25*fbm(cand[:,0]/90.,cand[:,1]/90.,21.,2))
    for nm,mk,ms in (('ForestNear',nr,hi),('ForestMid',~nr,lo)): scatter(nm,np.c_[cand[mk],z[mk]],sz[mk],r.uniform(0,6.28,mk.sum()),r.integers(0,len(ms),mk.sum()),ms,pm,coll)
    w=coll.objects['GorgeWalls'].data; co=np.empty(len(w.vertices)*3,np.float32); w.vertices.foreach_get('co',co); co=co.reshape(-1,3); nn=np.empty_like(co).ravel(); w.vertices.foreach_get('normal',nn); nn=nn.reshape(-1,3); g=np.where((nn[:,2]>.38)&(co[:,2]>6)&(np.abs(co[:,0])>42)&(co[:,2]<top.max()))[0]; g=r.choice(g,min(len(g),int(2600*q)),replace=False); scatter('LedgePines',co[g]-[0,0,.4],r.uniform(.14,.62,len(g))**1.1,r.uniform(0,6.28,len(g)),r.integers(0,6,len(g)),hi,pm,coll,.08)
    n2=normals(X2,Y2,H2); m2=int(52000*q); c2=np.c_[r.integers(0,len(x2),m2*6),r.integers(0,len(y2)//2+90,m2*6)]; hh=H2[c2[:,0],c2[:,1]]; ok=(n2[c2[:,0],c2[:,1]]>.70)&(hh+160*fbm(x2[c2[:,0]]/240.,y2[c2[:,1]]/240.,31.,3)<640)&(np.abs(x2[c2[:,0]])<y2[c2[:,1]]*.85+400); c2=c2[ok][:m2]; hh=hh[ok][:m2]; jit=r.uniform(-.5,.5,(len(c2),2))*cs; scatter('ForestFar',np.c_[x2[c2[:,0]]+jit[:,0],y2[c2[:,1]]+jit[:,1],hh-3],r.uniform(.8,1.5,len(c2)),r.uniform(0,6.28,len(c2)),r.integers(0,5,len(c2)),lo,pm,coll)
    rk=[boulder(i) for i in range(6)]; a=r.uniform(-1.5,1.5,95); rr=r.uniform(24,50,95); pts=[(math.sin(q_)*w_*1.45,-6-math.cos(q_)*w_*.55,-.4) for q_,w_ in zip(a,rr)]+[(-13.,.5,96.8),(-10.5,2.5,97.),(17.,.8,96.9),(19.,2.,97.2),(4.,1.5,96.2)]+[(sg*r.uniform(29,38),r.uniform(-1,5),98.4) for sg in(-1,1) for _ in range(9)]; ix=r.choice(np.where(co[:,2]<4)[0],170); pts+= [tuple(co[i]*[.97,1,0]+[0,0,-.3]) for i in ix]; scatter('Boulders',pts,r.uniform(.6,3.6,len(pts))**1.15,r.uniform(0,6.28,len(pts)),r.integers(0,6,len(pts)),rk,mc,coll,.5)
    # mist at the foot, drifting valley fog, cloud banks between the ridges
    def card(name,p,w,h,mat): me=newmesh(name,[(-w/2,0,-h/2),(w/2,0,-h/2),(w/2,0,h/2),(-w/2,0,h/2)],[(0,1,2,3)],False); uv=me.uv_layers.new(name='UVMap'); uv.data.foreach_set('uv',[0,0,1,0,1,1,0,1]); o=put(name,me,mat,coll); o.location=p; o.rotation_euler=(0,0,r.uniform(-.12,.12)); o.visible_shadow=False; o.visible_diffuse=False; o.visible_glossy=False; return o
    ms=mistmat('Mist',F,(.80,.87,.93),.62,2.6,.42); mv=mistmat('ValleyFog',F,(.72,.80,.90),.26,3.,.05,1.,.7); cl=mistmat('Clouds',F,(1.0,.93,.84),.95,3.4,.012,1.4,.62)
    for i in range(26): a_=i/25; card(f'Mist{i:02d}',(r.normal(0,17),-9-a_*46+r.uniform(-4,4),7+r.uniform(0,13)*(1-a_*.5)),r.uniform(36,70),r.uniform(22,44)*(1-a_*.3),ms)
    for i in range(9): card(f'Fog{i:02d}',(r.uniform(-130,130),-40-i*14,r.uniform(6,20)),r.uniform(130,230),r.uniform(20,36),mv)
    for i,(cx,cy,cz,cw,ch) in enumerate(((-1500,2500,620,1900,420),(900,2300,560,1700,360),(-300,3100,760,2200,460),(2300,3500,840,2400,560),(-2900,3500,900,2600,620),(300,4600,1080,3000,620),(-1200,5400,1350,3600,760),(1700,5600,1400,3400,700),(-350,1500,300,1000,170),(700,1350,310,900,160))): card(f'Cloud{i:02d}',(cx,cy,cz),cw,ch,cl)
    print('env',{o.name:len(o.data.vertices) for o in coll.objects if o.type=='MESH' and len(o.data.vertices)>5000},flush=True)
def sky(sc_,hdr,strength=.72):
    w=bpy.data.worlds.new('Sky'); sc_.world=w; w.use_nodes=True; t=w.node_tree; t.nodes.clear(); im=bpy.data.images.load(hdr); W,H=im.size; px=np.empty(W*H*4,np.float32); im.pixels.foreach_get(px); lum=px.reshape(H,W,4)[:,:,:3].sum(2); u=(int(lum.argmax())%W+.5)/W; az=(.5-u)*2*math.pi-math.atan2(SUN[1],SUN[0])
    e=N(t,'TexEnvironment',{0:N(t,'Mapping',{0:N(t,'TexCoord').outputs['Generated'],2:(0,0,az)}).outputs[0]},image=im); t.links.new(N(t,'Background',{0:e.outputs[0],1:strength}).outputs[0],N(t,'OutputWorld').inputs[0])
    l=bpy.data.lights.new('Sun','SUN'); l.energy=13.; l.color=(1.,.78,.52); l.angle=math.radians(.6); o=bpy.data.objects.new('Sun',l); sc_.collection.objects.link(o); o.rotation_euler=V(tuple(-SUN)).to_track_quat('-Z','Y').to_euler(); return o
