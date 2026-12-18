"""State-exchange diagnostics. No optimization oracle or network access."""
import numpy as np
from itertools import product
from math import log2
from fractions import Fraction as F

rng=np.random.default_rng(90293)


def z(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def adj(A):
    return A.conj().T


def check(x,y):
    assert np.max(abs(x-y))<1e-9


def root(S,inv=False):
    d,u=np.linalg.eigh(S)
    if inv:
        r=np.zeros_like(d)
        r[d>1e-10]=1/np.sqrt(d[d>1e-10])
    else:
        r=np.sqrt(np.where(d>1e-10,d,0))
    return (u*r)@adj(u)


def form(rho,M,N,K,L):
    a,b,_,_=rho.shape
    return np.einsum("abcd,diaj,cibj",rho,M.reshape(b,L,a,K),
                     N.reshape(a,L,b,K))/np.sqrt(K*L)


def direct(psi,M,N,K,L):
    a,b,r=psi.shape
    source=np.kron(psi.reshape(-1),np.eye(K).reshape(-1)/np.sqrt(K))
    source=source.reshape(a,b,r,K,K).transpose(0,3,1,4,2).reshape(a*b*K*K,r)
    target=np.kron(psi.reshape(-1),np.eye(L).reshape(-1)/np.sqrt(L))
    target=target.reshape(a,b,r,L,L).transpose(1,3,0,4,2).reshape(a*b*L*L,r)
    return np.vdot(target,np.kron(M,N)@source)


def amplitudes():
    count=bad=0
    for a,b,r in [(1,2,2),(2,3,4),(3,2,1),(2,2,3)]:
        for K,L in [(1,1),(2,1),(4,2),(2,4)]:
            for _ in range(4):
                p=z(a,b,r)
                p/=np.linalg.norm(p)
                rho=(p.reshape(-1,r)@adj(p.reshape(-1,r))).reshape(a,b,a,b)
                M,N=z(b*L,a*K),z(a*L,b*K)
                val=direct(p,M,N,K,L)
                check(form(rho,M,N,K,L),val)
                bad+=int(abs(form(rho,M,N.conj(),K,L)-val)>1e-5)
                count+=1
    assert count==bad
    print("Purification vs bilinear form:",count,"spurious conjugations rejected:",bad)


def filters():
    total=0
    for d in (2,4,9):
        for rank in range(1,d+1):
            V=z(d,rank)
            S=V@adj(V)
            J=root(S,True)
            P=J@S@J
            for y in (0,1,rank):
                T=V[:,:y]@adj(V[:,:y])
                U=V[:,y:]@adj(V[:,y:])
                a,b=root(T)@J,root(U)@J
                check(adj(a)@a+adj(b)@b+np.eye(d)-P,np.eye(d))
                check(a@root(S),root(T))
                check(b@root(S),root(U))
                check((np.eye(d)-P)@root(S),0.)
                total+=1
    print("Local instruments including singular parents and zero children:",total)


def classical():
    trials=0
    for a,b in [(2,2),(3,2),(2,5)]:
        for K,L in [(2,4),(1,1),(4,2)]:
            for _ in range(12):
                p=rng.random((a,b))
                p[rng.random((a,b))<0.2]=0
                if not p.any():
                    p[0,0]=1
                p/=p.sum()
                m=p.sum(1)
                n=p.sum(0)
                den=np.outer(m,n)
                C=(p[den>0]**2/den[den>0]).max()
                M,N=z(b*L,a*K),z(a*L,b*K)
                x=(abs(M)**2@np.repeat(m,K)).sum()
                y=(abs(N)**2@np.repeat(n,K)).sum()
                rho=np.diag(p.flatten()).reshape(a,b,a,b)
                assert abs(form(rho,M,N,K,L))**2<=C*x*y/(K*L)+1e-10
                trials+=1
    print("Diagonal certificate incl. zero probabilities:",trials)


def entropy(M):
    q=np.linalg.svd(M,compute_uv=False)**2
    q=q[q>1e-12]
    return -np.sum(q*np.log2(q))


def example():
    # Embed the six reference letters into two flag-and-bit registers.
    ref=[(0,0),(0,1),(2,2),(3,2),(4,4),(6,6)]
    abc=[[(0,0,0),(0,1,1)],[(1,2,2),(2,2,3)],[(3,3,4),(4,4,4)],[(5,5,5)]]
    cnt=0
    for weights in product(range(9),repeat=4):
        if sum(weights)!=8:continue
        P=np.zeros((6,8,6,8))
        for w,terms in zip(weights,abc):
            for a,b,i in terms:
                x,y=ref[i]
                P[a,x,b,y]=np.sqrt(w/(8*len(terms)))
        check(np.linalg.norm(P),1.)
        gain=entropy(P.transpose(2,1,0,3).reshape(48,48))-entropy(P.reshape(48,48))
        check(gain,(weights[0]+weights[1])/8)
        cnt+=1
    print("Direct cut spectra for Eq. (39), grid step 1/8:",cnt)
    def h(x):return -x*log2(x)-(1-x)*log2(1-x)
    print("Asymmetric classical cost %.9f; Lee et al. upper at zero %.9f, exact 1"%
          (3.5-h(.75)-h(.625),1+h(.625)))


def finite():
    checked=0
    for bits,k,l in product(range(1,9),range(10),range(10)):
        # Dephased signs retain only equal labels on each measured bit.
        measured=max(0,bits-max(0,k-l))
        target=F(1,2**max(0,l-k))*sum(F(1,4**measured) for _ in range(2**measured))
        assert target==min(1,F(2**k,2**(bits+l)))
        checked+=1
    print("Uniform sign-register and Bell padding equalities:",checked)


if __name__=="__main__":
    amplitudes()
    filters()
    classical()
    example()
    finite()
