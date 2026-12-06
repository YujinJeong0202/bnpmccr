"""Generic conditional PSBP insertion + joint mask/coefficient MH prototype.

No truth, donor chain, component-number rules, or externally fitted parameters.
Target: alpha~N(0,1), g-integrated u~t_1, truncated geometric knot count.
The nonresidual atoms may be inserted in any other nonresidual position.
Integrated into the native R sampler before allocation and latent-gate refresh.
"""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy import __version__ as _scipy_version
from scipy.special import log_ndtr, logsumexp, gammaln, ndtri
from scipy.optimize import minimize
from scipy.linalg import solve_triangular

# Restrict the finite real-row specialization to the checked SciPy algorithm.
# Other SciPy releases keep their installed implementation and rounding.
_ROW_LSE_COMPATIBLE = _scipy_version == '1.17.0'

def row_logsumexp(a):
    if (not _ROW_LSE_COMPATIBLE or a.dtype != np.float64 or a.ndim != 2
            or not a.size or not a.flags.c_contiguous):
        return logsumexp(a,axis=1)
    # Separate all maxima, retaining SciPy's float64 reductions and log1p
    # order. Unlike max+log(sum(exp(...))), this preserves its finite result.
    with np.errstate(divide='ignore',invalid='ignore'):
        maximum=np.max(a,axis=1,keepdims=True)
        maxima=a==maximum
        residual=a.copy();residual[maxima]=-np.inf
        multiplicity=np.sum(maxima.astype(a.dtype),axis=1,keepdims=True,dtype=a.dtype)
        terms=np.exp(residual-maximum)
        total=np.sum(terms,axis=1,keepdims=True,dtype=terms.dtype)
        scaled=np.where(total==0,total,total/multiplicity)
        result=np.log1p(scaled)+np.log(multiplicity)+maximum
    if not np.all(np.isfinite(result)):
        return logsumexp(a,axis=1)
    return result[:,0]


@dataclass
class State:
    alpha: np.ndarray
    beta: np.ndarray
    mask: np.ndarray
    atoms: np.ndarray

    def copy(self):
        return State(*(v.copy() for v in (self.alpha,self.beta,self.mask,self.atoms)))


def insertion(H, source, destination):
    if not (0 <= source < H-1 and 0 <= destination < H-1 and source != destination):
        raise ValueError('Choose distinct nonresidual positions.')
    order=list(range(H));atom=order.pop(source);order.insert(destination,atom)
    return np.asarray(order), min(source,destination), max(source,destination)


class Problem:
    def __init__(self,B,emission,omega=.2):
        self.B=np.asarray(B,dtype=float);self.em=np.asarray(emission,dtype=float)
        self.n,self.p=self.B.shape;self.H=self.em.shape[1];self.omega=omega
        assert self.em.shape[0]==self.n and self.H>=3 and 0<omega<1
        assert np.all(np.isfinite(self.B)) and np.all(np.isfinite(self.em))
        # One proposal only: emission and coefficient-dependent caches never
        # survive a new Problem. Exact bytes also detect in-place state edits.
        self._pair_key=None;self._pair_value=None
        self._exterior_key=None;self._exterior_value=None
        self._exterior_cache={}

    def block_exterior(self,state,left,right,em,eta):
        # A Problem is recreated for each fixed-emission MH proposal. Insertion
        # changes only the interval; actual outside predictors and atoms must
        # match exactly before reusing its likelihood terms. Keep the original
        # full matrix product: BLAS can round differently for different strides.
        # No fitted proposal or data-dependent value survives across requests.
        outside=list(range(left))+list(range(right+1,self.H))
        # At most two entries / 8 MiB of keys and result arrays per proposal.
        keep=self.n*(len(outside)+3)*8+len(outside)*state.atoms.itemsize<=4*1024*1024
        key=(left,right,eta[:,outside].tobytes(),state.atoms[outside].tobytes()) if keep else None
        if keep and key in self._exterior_cache:
            value=self._exterior_cache.pop(key);self._exterior_cache[key]=value
            self._exterior_key=key;self._exterior_value=value
            return value
        rem=np.zeros(self.n);before=[]
        for h in range(left):
            before.append(rem+log_ndtr(eta[:,h])+em[:,h]);rem+=log_ndtr(-eta[:,h])
        before=logsumexp(np.column_stack(before),axis=1) if before else np.full(self.n,-np.inf)
        prefix=rem;rem=np.zeros(self.n);after=[]
        for h in range(right+1,self.H-1):
            after.append(rem+log_ndtr(eta[:,h])+em[:,h]);rem+=log_ndtr(-eta[:,h])
        after.append(rem+em[:,-1]);tail=logsumexp(np.column_stack(after),axis=1)
        value=(before,prefix,tail)
        if keep:
            if len(self._exterior_cache)>=2:self._exterior_cache.pop(next(iter(self._exterior_cache)))
            self._exterior_cache[key]=value;self._exterior_key=key;self._exterior_value=value
        return value

    @lru_cache(maxsize=512)
    def factor(self,mask):
        sel=np.flatnonzero(mask);Q,T=np.linalg.qr(self.B[:,sel],mode='reduced')
        if not mask[0] or np.min(np.abs(np.diag(T)))<1e-12:
            raise ValueError('Mandatory slope or full-rank design missing.')
        return sel,np.column_stack([np.ones(self.n),np.sqrt(self.n)*Q]),T

    def mask_logprior(self,mask):
        J=int(np.sum(mask)-1);L=self.p-1;o=self.omega
        return np.log(o)+J*np.log1p(-o)-np.log1p(-(1-o)**(L+1))-(gammaln(L+1)-gammaln(J+1)-gammaln(L-J+1))

    def draw_mask(self,rng):
        J=np.arange(self.p);prob=(1-self.omega)**J;prob/=prob.sum()
        j=rng.choice(J,p=prob);mask=np.zeros(self.p,dtype=int);mask[0]=1
        if j: mask[rng.choice(np.arange(1,self.p),j,replace=False)]=1
        return mask

    def logweights(self,state):
        eta=self.B@state.beta[:,:self.H-1]+state.alpha[:self.H-1]
        lq=log_ndtr(-eta);surv=np.column_stack([np.zeros(self.n),np.cumsum(lq,axis=1)])
        return np.column_stack([log_ndtr(eta)+surv[:,:-1],surv[:,-1]])

    def pair_probabilities(self,state):
        # Occupancy of latent components, no truth labels. Nonzero exploration.
        key=(state.alpha.tobytes(),state.beta.tobytes(),state.atoms.tobytes())
        if key==self._pair_key:return self._pair_value
        joint=self.logweights(state)+self.em[:,state.atoms]
        occ=np.exp(joint-logsumexp(joint,axis=1)[:,None]).mean(axis=0)[:-1]
        w=np.sqrt(occ[:,None]*occ[None,:])+.01/(self.H-1)
        np.fill_diagonal(w,0)
        value=w/w.sum()
        self._pair_key=key;self._pair_value=value
        return value

    def pair_logprob(self,state,source,destination):
        return np.log(self.pair_probabilities(state)[source,destination])

    def draw_pair(self,state,rng):
        prob=self.pair_probabilities(state)
        index=rng.choice(prob.size,p=prob.ravel())
        return np.unravel_index(index,prob.shape)


class Block:
    def __init__(self,problem,state,left,right):
        self.p=problem;self.state=state;self.left=left;self.right=right
        self.k=right-left+1;self.As=[];self.factors=[];self.slices=[];theta=[]
        self.maskprior=0
        for h in range(left,right+1):
            f=problem.factor(tuple(int(v) for v in state.mask[:,h]));sel,A,T=f
            self.factors.append(f);self.As.append(A)
            v=np.r_[state.alpha[h],T@state.beta[sel,h]/np.sqrt(problem.n)]
            self.slices.append(slice(len(theta),len(theta)+len(v)));theta.extend(v)
            self.maskprior+=problem.mask_logprior(state.mask[:,h])
        self.theta=np.asarray(theta)
        eta=problem.B@state.beta+state.alpha;em=problem.em[:,state.atoms]
        self.before,self.prefix,self.tail=problem.block_exterior(state,left,right,em,eta)
        self.em=em[:,left:right+1]
        # Keep precisely the original arithmetic order in the prior below.
        self.prior_constants=[]
        for s in self.slices:
            d=s.stop-s.start-1
            self.prior_constants.append((.5*np.log(2*np.pi),gammaln((d+1)/2),
                gammaln(.5),d/2*np.log(np.pi),(d+1)/2))
        # Private C-order workspace; returned gradients/Hessians remain fresh
        # arrays because SciPy can retain them across objective evaluations.
        self._eta=np.empty((problem.n,self.k))
        self._surv=np.empty((problem.n,self.k+1));self._surv[:,0]=0
        self._joint=np.empty((problem.n,self.k+2));self._joint[:,0]=self.before
        self._lp=np.empty_like(self._eta);self._lq=np.empty_like(self._eta)
        self._negative_eta=np.empty_like(self._eta)
        self._logphi=np.empty_like(self._eta)
        self._a=np.empty_like(self._eta);self._b=np.empty_like(self._eta)
        self._score=np.empty_like(self._eta);self._product=np.empty_like(self._eta)
        self._response=np.empty_like(self._joint)
        self._tail_sum=np.empty((problem.n,self.k+1))
        self._log_normal=.5*np.log(2*np.pi)

    def evaluate(self,theta,precision=False,derivatives=True):
        eta=self._eta
        for h,(A,s) in enumerate(zip(self.As,self.slices)):eta[:,h]=A@theta[s]
        lp=self._lp;lq=self._lq
        log_ndtr(eta,out=lp)
        np.negative(eta,out=self._negative_eta);log_ndtr(self._negative_eta,out=lq)
        surv=self._surv;np.cumsum(lq,axis=1,out=surv[:,1:])
        joint=self._joint
        middle=joint[:,1:-1]
        np.add(self.prefix[:,None],lp,out=middle)
        np.add(middle,surv[:,:-1],out=middle)
        np.add(middle,self.em,out=middle)
        joint[:,-1]=self.prefix+surv[:,-1]+self.tail
        li=row_logsumexp(joint)
        derivatives=derivatives or precision
        if derivatives:
            np.subtract(joint,li[:,None],out=self._response)
            np.exp(self._response,out=self._response)
            resp=self._response[:,1:]
            np.cumsum(resp[:,::-1],axis=1,out=self._tail_sum)
            tail=self._tail_sum[:,::-1][:,1:]
            logphi=self._logphi
            np.square(eta,out=logphi);np.multiply(-.5,logphi,out=logphi)
            np.subtract(logphi,self._log_normal,out=logphi)
            a=self._a;b=self._b;r=resp[:,:self.k]
            np.subtract(logphi,lp,out=a);np.exp(a,out=a)
            np.subtract(logphi,lq,out=b);np.exp(b,out=b)
            score=self._score
            np.multiply(r,a,out=score);np.multiply(tail,b,out=self._product)
            np.subtract(score,self._product,out=score)
        g=np.empty_like(theta) if derivatives else None;prior=self.maskprior
        P=np.zeros((len(theta),len(theta))) if precision else None
        for h,(A,s) in enumerate(zip(self.As,self.slices)):
            v=theta[s];u=v[1:];d=len(u);r2=u@u;c=(d+1)/(1+r2)
            normal,gamma_d,gamma_half,pi_d,half_d=self.prior_constants[h]
            prior+=-.5*v[0]**2-normal+gamma_d-gamma_half-pi_d-half_d*np.log1p(r2)
            if derivatives:
                gradient_prior=np.empty_like(v);gradient_prior[0]=v[0];gradient_prior[1:]=c*u
                g[s]=A.T@score[:,h]-gradient_prior
            if precision:
                hd=r[:,h]*(-a[:,h]*(eta[:,h]+a[:,h]))-tail[:,h]*b[:,h]*(b[:,h]-eta[:,h])+r[:,h]*a[:,h]**2+tail[:,h]*b[:,h]**2-score[:,h]**2
                P[s,s]=-A.T@(hd[:,None]*A)
                ph=np.zeros((d+1,d+1));ph[0,0]=1
                ph[1:,1:]=c*np.eye(d)-2*c/(1+r2)*np.outer(u,u);P[s,s]+=ph
                for j in range(h):
                    hj=-(b[:,j]+score[:,j])*score[:,h]
                    cross=-self.As[j].T@(hj[:,None]*A)
                    P[self.slices[j],s]=cross;P[s,self.slices[j]]=cross.T
        return float(li.sum()),float(prior),g,P

    def parameters(self,theta):
        out=self.state.copy()
        for h,(s,(sel,A,T)) in enumerate(zip(self.slices,self.factors),start=self.left):
            out.alpha[h]=theta[s][0];out.beta[:,h]=0
            out.beta[sel,h]=np.linalg.solve(T,np.sqrt(self.p.n)*theta[s][1:])
        return out


@dataclass
class LaplaceT:
    mean: np.ndarray
    chol: np.ndarray
    df: float
    scale: float
    converged: bool
    iterations: int
    clipped: int

    def draw(self,rng):
        noise=solve_triangular(self.chol.T,rng.normal(size=len(self.mean)),lower=False)
        return self.mean+self.scale*noise*np.sqrt(self.df/rng.chisquare(self.df))

    def logpdf(self,x):
        d=len(x);r=self.chol.T@(x-self.mean)/self.scale
        return gammaln((self.df+d)/2)-gammaln(self.df/2)-d/2*np.log(self.df*np.pi)+np.log(np.diag(self.chol)).sum()-d*np.log(self.scale)-(self.df+d)/2*np.log1p(r@r/self.df)


class OrderKernel:
    def __init__(self,problem,df=5.,scale=1.2,maxiter=100):
        self.p=problem;self.df=df;self.scale=scale;self.maxiter=maxiter
        self.cache={}

    def fitted_proposal(self,block):
        # Depends on data, order, chosen masks and unchanged exterior, NOT the
        # current coefficients inside the block. Thus caching is exact.
        st=block.state;l=block.left;r=block.right
        outside=[h for h in range(self.p.H-1) if not l<=h<=r]
        key=(l,r,st.atoms.tobytes(),st.mask[:,l:r+1].tobytes(),st.alpha[outside].tobytes(),st.beta[:,outside].tobytes())
        if key in self.cache:return self.cache[key]
        start=np.zeros_like(block.theta)
        for h,s in enumerate(block.slices,start=l):start[s.start]=ndtri(1/(self.p.H-h))
        def objective(t):
            ll,pr,g,_=block.evaluate(t);return -(ll+pr),-g
        fit=minimize(objective,start,jac=True,method='L-BFGS-B',options={'maxiter':self.maxiter,'ftol':1e-10,'gtol':1e-5,'maxls':25})
        _,_,_,P=block.evaluate(fit.x,precision=True);e,V=np.linalg.eigh((P+P.T)/2)
        floor=1e-4;clipped=int(np.sum(e<floor));P=(V*np.maximum(e,floor))@V.T
        out=LaplaceT(fit.x,np.linalg.cholesky(P),self.df,self.scale,bool(fit.success),fit.nit,clipped)
        self.cache[key]=out
        return out

    def block_mask_q(self,destination,carried):
        # Uniformly choose ONE stick in the interval, redraw its entire mask
        # from the existing model prior. Sum over indistinguishable choices
        # when the sampled mask happens to equal the original mask.
        k=destination.shape[1];changed=np.flatnonzero(np.any(destination!=carried,axis=0))
        if len(changed)>1:return -np.inf
        if len(changed)==1:return self.p.mask_logprior(destination[:,changed[0]])-np.log(k)
        return logsumexp([self.p.mask_logprior(destination[:,h]) for h in range(k)])-np.log(k)

    def ratio(self,old,new,source,destination):
        order,l,r=insertion(self.p.H,source,destination);inverse=np.argsort(order)
        assert np.array_equal(new.atoms,old.atoms[order])
        bm=Block(self.p,old,l,r);bn=Block(self.p,new,l,r)
        qo=self.fitted_proposal(bm);qn=self.fitted_proposal(bn)
        ll0,pr0,_,_=bm.evaluate(bm.theta,derivatives=False);ll1,pr1,_,_=bn.evaluate(bn.theta,derivatives=False)
        mf=self.block_mask_q(new.mask[:,l:r+1],old.mask[:,order[l:r+1]])
        mr=self.block_mask_q(old.mask[:,l:r+1],new.mask[:,inverse[l:r+1]])
        cf=qn.logpdf(bn.theta);cr=qo.logpdf(bm.theta)
        pf=self.p.pair_logprob(old,source,destination);pr=self.p.pair_logprob(new,destination,source)
        ratio=ll1-ll0+pr1-pr0+mr-mf+cr-cf+pr-pf
        return dict(log_ratio=float(ratio),accept_prob=float(np.exp(min(0,ratio))),delta_ll=ll1-ll0,delta_prior=pr1-pr0,mask_q_reverse_minus_forward=mr-mf,coef_q_reverse_minus_forward=cr-cf,pair_q_reverse_minus_forward=pr-pf,forward_log_q=float(mf+cf+pf),reverse_log_q=float(mr+cr+pr),forward_fit_converged=qn.converged,reverse_fit_converged=qo.converged,forward_iterations=qn.iterations,reverse_iterations=qo.iterations,forward_eigen_clipped=qn.clipped,reverse_eigen_clipped=qo.clipped)

    def propose(self,old,rng,pair=None):
        source,destination=self.p.draw_pair(old,rng) if pair is None else pair
        order,l,r=insertion(self.p.H,source,destination);new=old.copy();new.atoms=old.atoms[order]
        new.mask=old.mask[:,order].copy()
        h=rng.integers(l,r+1);new.mask[:,h]=self.p.draw_mask(rng)
        # The carried alpha/beta only initialize the temporary container;
        # fitted_proposal deliberately starts independently of these values.
        new.alpha=old.alpha[order].copy();new.beta=old.beta[:,order].copy()
        new.beta*=new.mask
        b=Block(self.p,new,l,r);q=self.fitted_proposal(b);new=b.parameters(q.draw(rng))
        record=self.ratio(old,new,source,destination)
        record.update(source=int(source+1),destination=int(destination+1),accepted=bool(np.log(rng.random())<min(0,record['log_ratio'])),knots_old=int(old.mask[:,l:r+1].sum()-(r-l+1)),knots_new=int(new.mask[:,l:r+1].sum()-(r-l+1)),destination_knots=int(new.mask[:,destination].sum()-1),pair_forced_for_diagnostic=pair is not None)
        return new,record

    def refresh_g(self,state,rng,left,right):
        # Required if this collapsed-g move is later inserted into a sampler
        # storing g: refresh AFTER accept/reject for the selected final state.
        out=[]
        for h in range(left,right+1):
            sel,A,T=self.p.factor(tuple(int(v) for v in state.mask[:,h]))
            u=T@state.beta[sel,h]/np.sqrt(self.p.n)
            out.append(1/rng.gamma((len(u)+1)/2,2/(self.p.n*(1+u@u))))
        return np.asarray(out)
