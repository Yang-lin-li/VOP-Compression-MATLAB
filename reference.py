"""Run with Python, NumPy and SciPy to regenerate the MATLAB fixture."""
import numpy as np
from scipy.io import savemat

def H(x):
    return (x+x.conj().swapaxes(-1,-2))/2

def compress(q,ratio):
    q=H(q)
    peaks=np.linalg.eigvalsh(q)[:,-1]
    u=ratio*peaks.max()
    group=np.full(len(q),-1)
    a=[]
    while (group<0).any():
        left=np.flatnonzero(group<0)
        i=left[peaks[left].argmax()]
        core=q[i]
        group[i]=len(a)
        left=left[left!=i]
        z=np.zeros_like(core)
        scores=np.linalg.eigvalsh(core-q[left])[:,0]
        for j in np.argsort(-scores,kind='stable'):
            if scores[j]<0:
                e,v=np.linalg.eigh(H(core+z-q[left[j]]))
                trial=H(z+(v*np.maximum(-e,0))@v.conj().T)
                if np.linalg.norm(trial,2)>u:
                    break
                z=trial
            group[left[j]]=len(a)
        a.append(core+z)
    a=np.asarray(a)
    margin=np.linalg.eigvalsh(a[group]-q).min()
    assert margin>=-1e-10
    print(f'{len(q)} -> {len(a)}, u={u:.8g}, minimum margin={margin:.4g}')
    return a,group,u

def peak(q,w):
    return np.einsum('it,nij,jt->nt',w.conj(),q,w,optimize=True).real.max(0)

if __name__=='__main__':
    q=np.array([np.diag(x) for x in [[.2,1.2],[.4,.2],[.1,1.5]]])
    a,g,u=compress(q,.10)
    assert g.tolist()==[0,1,0] and np.allclose(a,[np.diag([.2,1.5]),q[1]])
    rng=np.random.default_rng(2011)
    def cn(*shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    f=np.repeat(cn(12,8,5),50,axis=0)+.035*cn(600,8,5)
    q=H(f@f.conj().transpose(0,2,1))/40
    a,g,u=compress(q,.05)
    w=cn(8,1000)
    w/=np.linalg.norm(w,axis=0)
    exact,estimate=peak(q,w),peak(a,w)
    gap=estimate-exact
    print('1000 unit shims, gap range:',gap.min(),gap.max())
    assert gap.min()>=-1e-10 and gap.max()<=u+1e-10
    x=np.stack([q.real,q.imag],axis=-1).reshape(len(q),-1)
    savemat('fixture.mat',dict(X=x,W=w,first=q[0],exact=exact,estimate=estimate))
