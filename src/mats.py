import bpy
def N(t,typ,ins=None,**at):
    n=t.nodes.new('ShaderNode'+typ)
    for k,v in at.items(): setattr(n,k,v)
    for k,v in (ins or {}).items():
        if isinstance(v,bpy.types.NodeSocket): t.links.new(v,n.inputs[k])
        else: n.inputs[k].default_value=v
    return n
def new(name):
    m=bpy.data.materials.new(name); m.use_nodes=True; t=m.node_tree; t.nodes.clear(); return m,t,N(t,'OutputMaterial')
def mix(t,f,a,b,blend='MIX'):
    c=lambda x:x if isinstance(x,bpy.types.NodeSocket) else tuple(x)+(1,)*(4-len(x)); return N(t,'MixRGB',{0:f,1:c(a),2:c(b)},blend_type=blend).outputs[0]
def rng(t,x,a,b,c=0.,d=1.): return N(t,'MapRange',{0:x,1:a,2:b,3:c,4:d}).outputs[0]
def math_(t,op,a,b=0.): return N(t,'Math',{0:a,1:b},operation=op).outputs[0]
def A(t,n,o=2): return N(t,'Attribute',attribute_name=n).outputs[o]
def scales(t,rest,sc,rough=.35):      # overlapping shingle scales from one voronoi: dome + tilt along the body
    sq=N(t,'VectorMath',{0:rest,1:(1.0,.62,1.0)},operation='MULTIPLY').outputs[0]; v=N(t,'TexVoronoi',{'Vector':sq,'Scale':sc,'Randomness':.62})
    d=N(t,'VectorMath',{0:N(t,'VectorMath',{0:sq,1:sc},operation='SCALE').outputs[0] if False else sq,1:v.outputs['Position']},operation='SUBTRACT').outputs[0]
    dy=math_(t,'MULTIPLY',N(t,'SeparateXYZ',{0:d}).outputs[1],sc); e=N(t,'TexVoronoi',{'Vector':sq,'Scale':sc,'Randomness':.62},feature='DISTANCE_TO_EDGE').outputs[0]
    hgt=math_(t,'ADD',rng(t,e,0.,.16),math_(t,'MULTIPLY',dy,.55)); return hgt,v.outputs['Color'],rng(t,e,.0,.09)
def skin(name,back,mid,belly,accent,scale=13.):
    m,t,out=new(name); rest=A(t,'rest',1); bel=A(t,'belly'); rid=A(t,'ridge'); hd=A(t,'headm'); arm=A(t,'arm')
    h1,cid,edge=scales(t,rest,scale); h2,_,e2=scales(t,rest,scale*2.2); hgt=mix(t,math_(t,'MAXIMUM',hd,math_(t,'MULTIPLY',arm,.8)),h1,h2)
    n1=N(t,'TexNoise',{'Vector':rest,'Scale':1.1,'Detail':5.,'Roughness':.6}).outputs[0]; n2=N(t,'TexNoise',{'Vector':rest,'Scale':14.,'Detail':6.}).outputs[0]
    st=N(t,'TexWave',{'Vector':N(t,'VectorMath',{0:rest,1:(.0,1.,.35)},operation='MULTIPLY').outputs[0],'Scale':.42,'Distortion':7.,'Detail':3.,'Detail Scale':1.2},bands_direction='Y').outputs[1]
    c=mix(t,rng(t,n1,.35,.65),mid,back); c=mix(t,math_(t,'MULTIPLY',rng(t,st,.55,.8),.65),c,back); c=mix(t,math_(t,'MULTIPLY',rid,.8),c,accent); c=mix(t,bel,c,belly)
    cr=N(t,'SeparateColor',{0:cid}).outputs[0]; c=mix(t,.55,c,mix(t,1.,c,N(t,'CombineColor',{0:rng(t,cr,0,1,.55,1.5),1:rng(t,cr,0,1,.6,1.45),2:rng(t,cr,0,1,.65,1.35)}).outputs[0],'MULTIPLY'))
    c=mix(t,math_(t,'MULTIPLY',math_(t,'SUBTRACT',1.,edge),.78),c,tuple(x*.25 for x in back)); c=mix(t,math_(t,'MULTIPLY',A(t,'eyering'),.55),c,accent); c=mix(t,A(t,'mouth'),c,(.10,.012,.015))
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':rng(t,n2,.3,.7,.42,.62),'Subsurface Weight':.06,'Subsurface Scale':.12,'Coat Weight':.06,'Coat Roughness':.35,'Sheen Weight':.10,'Specular IOR Level':.5})
    p.inputs['Subsurface Radius'].default_value=(1,.45,.25)
    b1=N(t,'Bump',{'Strength':.6,'Distance':.022,'Height':hgt}); b2=N(t,'Bump',{'Strength':.25,'Distance':.01,'Height':n2,'Normal':b1.outputs[0]}); t.links.new(b2.outputs[0],p.inputs['Normal']); t.links.new(p.outputs[0],out.inputs[0]); return m
def membrane(name,inner,outer,vein):
    m,t,out=new(name); rest=A(t,'rest',1); s=N(t,'SeparateXYZ',{0:A(t,'mem',1)}); u,v,k=s.outputs
    n=N(t,'TexNoise',{'Vector':rest,'Scale':1.6,'Detail':6.,'Roughness':.62,'Distortion':.5}).outputs[0]
    ve=N(t,'TexVoronoi',{'Vector':N(t,'VectorMath',{0:rest,1:N(t,'VectorMath',{0:N(t,'TexNoise',{'Vector':rest,'Scale':1.3,'Detail':3.}).outputs[1],1:(.9,.9,.9)},operation='MULTIPLY').outputs[0]},operation='ADD').outputs[0],'Scale':1.15},feature='DISTANCE_TO_EDGE').outputs[0]
    ve2=N(t,'TexVoronoi',{'Vector':rest,'Scale':5.},feature='DISTANCE_TO_EDGE').outputs[0]; vein1=rng(t,ve,.0,.035,1.,0.); vein2=rng(t,ve2,0.,.05,.45,0.)
    c=mix(t,rng(t,u,.15,1.),inner,outer); c=mix(t,.6,c,mix(t,1.,c,N(t,'CombineColor',{0:rng(t,n,.3,.7,.6,1.4),1:rng(t,n,.3,.7,.5,1.45),2:rng(t,n,.3,.7,.5,1.4)}).outputs[0],'MULTIPLY')); vv=math_(t,'MULTIPLY',math_(t,'MAXIMUM',vein1,vein2),.6); c=mix(t,vv,c,vein)
    b=N(t,'Bump',{'Strength':.35,'Distance':.03,'Height':math_(t,'ADD',vv,math_(t,'MULTIPLY',n,.8))})
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':.42,'Coat Weight':.12,'Normal':b.outputs[0]}); tr=N(t,'BsdfTranslucent',{0:mix(t,1.,c,(1.6,1.25,1.0),'MULTIPLY'),1:b.outputs[0]}); t.links.new(N(t,'MixShader',{0:.5,1:p.outputs[0],2:tr.outputs[0]}).outputs[0],out.inputs[0]); return m
def hornm(name,base,tip):
    m,t,out=new(name); rest=A(t,'rest',1); n=N(t,'TexNoise',{'Vector':N(t,'VectorMath',{0:rest,1:(9.,1.0,9.)},operation='MULTIPLY').outputs[0],'Scale':3.,'Detail':8.,'Roughness':.7}).outputs[0]
    p=N(t,'BsdfPrincipled',{'Base Color':mix(t,rng(t,n,.15,.85),base,tip),'Roughness':rng(t,n,.3,.7,.25,.5),'Coat Weight':.3,'Subsurface Weight':.05,'Normal':N(t,'Bump',{'Strength':.4,'Distance':.02,'Height':n}).outputs[0]}); t.links.new(p.outputs[0],out.inputs[0]); return m
def eyem(name,iris,iris2):
    m,t,out=new(name); rest=A(t,'rest',1); s=N(t,'SeparateXYZ',{0:rest}); x,y,z=s.outputs; r=N(t,'Math',{0:math_(t,'ADD',math_(t,'MULTIPLY',x,x),math_(t,'MULTIPLY',y,y))},operation='SQRT').outputs[0]
    pup=N(t,'Math',{0:math_(t,'ADD',math_(t,'POWER',math_(t,'DIVIDE',N(t,'Math',{0:x},operation='ABSOLUTE').outputs[0],.13),2.),math_(t,'POWER',math_(t,'DIVIDE',N(t,'Math',{0:y},operation='ABSOLUTE').outputs[0],.40),2.))},operation='SQRT').outputs[0]
    ang=N(t,'Math',{0:y,1:x},operation='ARCTAN2').outputs[0]; ray=N(t,'TexNoise',{'Vector':N(t,'CombineXYZ',{0:math_(t,'MULTIPLY',ang,5.),1:math_(t,'MULTIPLY',r,2.)}).outputs[0],'Scale':3.,'Detail':5.}).outputs[0]
    c=mix(t,rng(t,r,.1,.62),iris2,iris); c=mix(t,rng(t,ray,.35,.7,0.,.55),c,tuple(q*.35 for q in iris)); c=mix(t,rng(t,r,.60,.70),c,(.02,.012,.01)); c=mix(t,rng(t,pup,.92,1.05,1.,0.),c,(.002,.002,.002)); c=mix(t,rng(t,r,.74,.82),c,(.32,.24,.17)); c=mix(t,rng(t,z,.0,.1,1.,0.),c,(.05,.02,.02))
    p=N(t,'BsdfPrincipled',{'Base Color':c,'Roughness':.18,'Coat Weight':1.,'Coat Roughness':.015,'Emission Color':c,'Emission Strength':.12}); t.links.new(p.outputs[0],out.inputs[0]); return m
def family_mats():
    F={}
    F['dad']=dict(skin=skin('dadskin',(.006,.045,.062),(.012,.15,.17),(.62,.40,.17),(.55,.16,.03)),membrane=membrane('dadmem',(.42,.10,.03),(.78,.33,.06),(.16,.03,.02)),horn=hornm('dadhorn',(.045,.03,.025),(.42,.30,.18)),eye=eyem('dadeye',(.75,.34,.02),(1.,.72,.10)))
    F['mom']=dict(skin=skin('momskin',(.12,.012,.03),(.34,.045,.06),(.78,.58,.40),(.80,.42,.08)),membrane=membrane('mommem',(.40,.05,.12),(.85,.40,.22),(.18,.02,.05)),horn=hornm('momhorn',(.20,.13,.08),(.72,.58,.38)),eye=eyem('momeye',(.05,.42,.30),(.35,.85,.45)))
    F['kid1']=dict(skin=skin('k1skin',(.02,.16,.22),(.05,.40,.42),(.80,.62,.36),(.80,.30,.06),14.),membrane=membrane('k1mem',(.55,.18,.05),(.90,.52,.14),(.25,.07,.03)),horn=hornm('k1horn',(.16,.11,.08),(.65,.52,.34)),eye=eyem('k1eye',(.80,.42,.03),(1.,.82,.2)))
    F['kid2']=dict(skin=skin('k2skin',(.45,.10,.03),(.78,.26,.06),(.85,.70,.48),(.10,.30,.32),14.),membrane=membrane('k2mem',(.10,.32,.34),(.35,.66,.55),(.05,.12,.14)),horn=hornm('k2horn',(.18,.12,.08),(.70,.56,.36)),eye=eyem('k2eye',(.04,.38,.55),(.3,.8,.9)))
    F['kid3']=dict(skin=skin('k3skin',(.13,.05,.22),(.32,.15,.46),(.82,.62,.55),(.85,.50,.12),14.),membrane=membrane('k3mem',(.50,.12,.22),(.92,.50,.35),(.22,.04,.10)),horn=hornm('k3horn',(.2,.13,.1),(.7,.56,.4)),eye=eyem('k3eye',(.30,.55,.05),(.75,.95,.25)))
    return F
