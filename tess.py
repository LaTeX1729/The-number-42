import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
pi=np.pi
a=np.arccosh(np.cos(pi/3)/np.sin(pi/7)); c=np.arccosh(1/np.tan(pi/3)/np.tan(pi/7))
A=np.tanh(a/2)+0j; B=np.tanh(c/2)*np.exp(1j*pi/7)
def geo(p,q,k=14):
    f=lambda z:(z-p)/(1-np.conj(p)*z); w=f(q); t=np.linspace(0,1,k)
    d=2*np.arctanh(abs(w)); u=np.tanh(t*d/2)*w/abs(w); return (u+p)/(1+np.conj(p)*u)
poly=np.concatenate([geo(0j,A)[:-1],geo(A,B)[:-1],geo(B,0j)[:-1]])
def refl(p,q):  # z -> M conj(z)
    T=np.array([[1,-p],[-np.conj(p),1]]);Ti=np.array([[1,p],[np.conj(p),1]])
    w=(q-p)/(1-np.conj(p)*q);e=(w/abs(w))**2
    return Ti@np.array([[e,0],[0,1]])@np.conj(T)
S=[refl(0j,A),refl(A,B),refl(B,0j)]
def app(g,z):
    M,f=g; z=np.conj(z) if f else z; return (M[0,0]*z+M[0,1])/(M[1,0]*z+M[1,1])
cen=poly.mean(); seen={}; q=[(np.eye(2,dtype=complex),0)]; out=[]
key=lambda z:(round(z.real,5),round(z.imag,5)); seen[key(cen)]=1
while q:
    g=q.pop(0); out.append(g)
    for s in S:
        M=g[0]@(np.conj(s) if g[1] else s); M=M/np.sqrt(np.linalg.det(M)+0j); h=(M,1-g[1])
        z=app(h,cen); 
        if abs(z)<.962 and key(z) not in seen: seen[key(z)]=1; q.append(h)
print(len(out))
fig,ax=plt.subplots(figsize=(4.6,4.6))
for g in out:
    z=app(g,poly); ax.fill(z.real,z.imag,fc="#2f5d8a" if g[1] else "#eef3f8",ec="#2f5d8a",lw=.12)
z=poly; ax.fill(z.real,z.imag,fc="#d9822b",ec="#7a3e00",lw=.8,zorder=5)
ax.add_patch(plt.Circle((0,0),1,fill=False,lw=.8,color="#222")); ax.set_aspect("equal"); ax.axis("off")
ax.set_xlim(-1.01,1.01); ax.set_ylim(-1.01,1.01)
fig.savefig("tessellation237.pdf",bbox_inches="tight",pad_inches=.02)
