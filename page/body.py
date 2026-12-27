"""A person for scale, 1.75 m, lying on the table with the head in the middle of the magnet. Sculpted by eye from smooth-joined shapes; no scan of anyone. -> src/body.json"""
import numpy as np,json,base64,os
S=[]  # (a, b, ra, rb, squash x, squash y): z runs from crown (-0.12) to feet; y is up (face); x is across
def cone(a,b,ra,rb,k=.03,mirror=False,sq=(1,1)):
    for s in((1,-1) if mirror else (1,)): S.append((np.array(a,float)*[s,1,1],np.array(b,float)*[s,1,1],ra,rb,k,sq))
cone((0,.010,-.028),(0,.004,.030),.090,.078,.02,sq=(.86,1.07)); cone((0,.030,.066),(0,.052,.092),.052,.030,.03,sq=(1,.95)); cone((0,.092,.018),(0,.104,.046),.010,.014,.014)   # skull, jaw, nose
cone((.070,-.002,.028),(.074,-.006,.042),.016,.012,.01,True,(.5,1))                                                                                                    # ears
cone((0,-.022,.09),(0,-.036,.19),.055,.060,.04); cone((.05,-.045,.205),(.155,-.045,.235),.062,.066,.05,True)                                                            # neck, shoulders
cone((.075,-.020,.30),(.070,-.030,.40),.098,.090,.07,True,(1,1.06)); cone((0,-.030,.40),(0,-.040,.62),.112,.100,.08,sq=(1.28,.92)); cone((.062,-.044,.72),(.075,-.044,.80),.098,.096,.07,True)      # chest, belly, hips
cone((.195,-.055,.25),(.232,-.075,.52),.047,.038,.035,True); cone((.232,-.075,.52),(.222,-.062,.755),.038,.026,.02,True); cone((.220,-.060,.775),(.212,-.062,.865),.030,.018,.02,True,(.62,1.25))   # arms, hands
cone((.088,-.040,.84),(.082,-.030,1.215),.082,.054,.05,True); cone((.082,-.030,1.215),(.080,-.050,1.36),.052,.054,.03,True); cone((.080,-.052,1.36),(.080,-.052,1.555),.053,.034,.03,True)     # thighs, calves
cone((.080,-.066,1.585),(.086,.062,1.610),.034,.026,.03,True,(1.05,1))                                                                                                 # feet, toes up
def sdf(P):
    d=np.full(P.shape[:-1],9.)
    for a,b,ra,rb,k,sq in S:
        q=np.array((sq[0],sq[1],1)); A,B=a/q,b/q; ab=B-A; W=P/q-A; t=np.clip(W@ab/(ab@ab),0,1); e=np.linalg.norm(W-t[...,None]*ab,axis=-1)-(ra+t*(rb-ra)); h=np.maximum(k-abs(d-e),0)/k; d=np.minimum(d,e)-h*h*k/4
    return d
def nets(F,lo,h):
    """naive surface nets: one point per crossed cell, one quad per crossed grid edge"""
    I=F<0; n=np.array(F.shape)-1; C=[(i,j,k) for i in(0,1) for j in(0,1) for k in(0,1)]; at=lambda A,c:A[c[0]:c[0]+n[0],c[1]:c[1]+n[1],c[2]:c[2]+n[2]]
    num=np.zeros((*n,3)); cnt=np.zeros(n)
    for c in C:
        for ax in range(3):
            if c[ax]: continue
            e=list(c); e[ax]=1; fa,fb=at(F,c),at(F,e); x=(fa<0)!=(fb<0); t=np.where(x,fa/np.where(x,fa-fb,1),0)
            for q in range(3): num[...,q]+=x*(c[q]+(t if q==ax else 0))
            cnt+=x
    on=cnt>0; ids=np.full(n,-1); ids[on]=np.arange(on.sum()); v=(num[on]/cnt[on][:,None]+np.argwhere(on))*h+lo; f=[]
    for ax in range(3):
        u,w=[(1,2),(2,0),(0,1)][ax]; s=[slice(1,-1)]*3; s[ax]=slice(0,-1); g=np.argwhere(I[tuple(s)]!=I[tuple(slice(1,None) if q==ax else slice(1,-1) for q in range(3))])+[0 if q==ax else 1 for q in range(3)]
        def c(du,dw): z=g.copy(); z[:,u]-=du; z[:,w]-=dw; return ids[tuple(z.T)]
        a,b,cc,d=c(1,1),c(0,1),c(0,0),c(1,0); flip=~I[tuple(g.T)]
        q=np.stack([a,b,cc,d],1); q[flip]=q[flip][:,::-1]; f+=[q[:,[0,1,2]],q[:,[0,2,3]]]
    return v,np.vstack(f)
if __name__=='__main__':
    lo=np.array((-.32,-.22,-.16)); h=.0125; ax=[np.arange(lo[i],e,h) for i,e in enumerate((.32,.17,1.72))]; v,f=nets(sdf(np.stack(np.meshgrid(*ax,indexing='ij'),-1)),lo,h)
    lo,hi=v.min(0),v.max(0); q=np.round((v-lo)/(hi-lo)*65535).astype('<u2'); assert len(v)<65536 and f.min()>=0
    json.dump(dict(lo=lo.round(5).tolist(),hi=hi.round(5).tolist(),v=base64.b64encode(q.tobytes()).decode(),f=base64.b64encode(f.astype('<u2').tobytes()).decode()),open(os.path.dirname(os.path.abspath(__file__))+'/src/body.json','w')); print(len(v),'points',len(f),'triangles',lo.round(3),hi.round(3))
