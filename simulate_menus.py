# mean and upper quantile of the TV error of the k-winner trajectory
import json, sys, numpy as np
n,T,M=64,4096,2000; name=sys.argv[1]; rng=np.random.default_rng(1)
p=np.r_[.5,np.full(n-1,.5/(n-1))] if name=="heavy" else 1/np.arange(1,n+1.); p=p/p.sum(); lp=np.log(p).astype(np.float32); R=np.arange(M); out=[]
for k in (2,4,8,16,32,64):
    x=rng.choice(n,M,p=p); C=np.zeros((M,n),np.int32)
    for t in range(T):
        g=lp-np.log(rng.standard_exponential((M,n),dtype=np.float32))
        if k<n:
            u=rng.random((M,n),dtype=np.float32); u[R,x]=-1; m=np.argpartition(u,k-1,axis=1)[:,:k]; x=m[R,np.argmax(g[R[:,None],m],axis=1)]
        else: x=np.argmax(g,axis=1)
        C[R,x]+=1
    e=np.abs(C/T-p).sum(1)/2; r=dict(k=k,mean=float(e.mean()),q=float(np.quantile(e,.99)-e.mean())); out.append(r); print(name,r,flush=True)
json.dump(out,open(f"menus_{name}.json","w"))
