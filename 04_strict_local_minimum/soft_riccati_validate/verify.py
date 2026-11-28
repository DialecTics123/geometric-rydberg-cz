"""Directed cellwise Schur complement positivity, all controls of L² regularity."""
from pathlib import Path
import numpy as np,sys,ctypes,os
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'soft_reference'))
from reference import view_batch,length
lib=ctypes.CDLL(str(here/os.getenv('CELLSLIB','cells.so')))
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
iptr=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
ci=ctypes.c_int;cd=ctypes.c_double
lib.testcells.argtypes=[ci,ci,ci,ci,ptr,ptr,iptr,ptr,ptr,ptr,ptr,ptr,cd,cd,cd,cd,ptr]
a=np.load(here.parent/'soft_jacobi/storage.npz');D=int(a['panels']);flag=a['active_strong']
Ks=[np.ascontiguousarray(a[k]) for k in ('K0','K1','D0','D1')]
assert D>0 and D&(D-1)==0 and a['margin']>=.13
assert D == 512 and flag.dtype == bool
expected = np.zeros_like(flag)
expected[[0,3], :D-D//16] = True
expected[[2,5], D//16:] = True
assert np.array_equal(flag, expected)
for k in Ks:
    assert k.shape==(6,D,10,10) and np.all(np.isfinite(k))
    assert (k==k.swapaxes(-1,-2)).all()
def evaluate(part,ids,depth,measure):
    n=len(ids);xlo=(ids%(2**depth)).astype(float)/2**depth;xhi=xlo+2.**-depth
    ix=(ids//(2**depth)).astype(np.int32)
    if not measure:xlo=xhi=(xlo+xhi)/2.
    ul=(ix+xlo)/D;ur=(ix+xhi)/D
    geo=view_batch(part,ul,ur)
    ell=np.ravel(length(part))
    assert len(ell)==2
    res=np.empty((n,3))
    for y in [False,True]:
        mask=flag[part,ix]==y
        if not np.any(mask):continue
        repl=np.empty((sum(mask),3))
        code=lib.testcells(part,int(y),len(repl),D,xlo[mask],xhi[mask],ix[mask],np.ascontiguousarray(geo[mask]),*(k[part] for k in Ks),*map(float,ell),float(a['margin']),float(a['margin']),repl)
        assert code==0,(part,depth,ul[mask],code)
        res[mask]=repl
    return res
def run(part,measure=True,attempt=11):
    rem=np.arange(D,dtype=np.int64);nleaf=0;w=1.;piv=np.inf;hist=[]
    for depth in range(attempt+1):
        bounds=[]
        for group in np.array_split(rem,max(1,int(np.ceil(len(rem)/1024)))):
            bounds.append(evaluate(part,group,depth,measure))
        b=np.vstack(bounds);good=b[:,0]>0;bad=rem[~good]
        if np.any(good):w=min(w,min(b[good,0]));piv=min(piv,min(b[good,2]))
        hist.append((int(good.sum()),int(len(bad))))
        if not measure:
            k=np.argmin(b[:,0]);print('midpoint part',part,'worst/maximum',b[k],max(b[:,1]),'where',rem[k]/D,flush=True);return
        nleaf+=int(good.sum())
        if len(bad)==0:
            print('PASS part',part,'terminal cells',nleaf,'Schur Gershgorin lower',w,'pivot bound',piv,'hist',hist,flush=True);return nleaf,w,piv
        rem=(2*bad[:,None]+[0,1]).ravel()
        if depth>=attempt:
            k=np.argmin(b[:,0]);print('FAIL part',part,'worst',b[k], 'unresolved',len(bad),'hist',hist,flush=True)
            np.save(here/f'bad{part}.npy',bad);raise ValueError('insufficient depth')
if __name__=='__main__':
    point='--point' in sys.argv
    results=[run(part,not point) for part in range(6)]
    if not point:
        count=sum(row[0] for row in results)
        lower=min(row[1] for row in results)
        pivot=min(row[2] for row in results)
        assert lower>5.79e-7 and pivot>.4786
        print('Validated time cells:',count,'minimum Schur margin:',lower,'control pivot:',pivot,'control reserve:',float(a['margin']))
