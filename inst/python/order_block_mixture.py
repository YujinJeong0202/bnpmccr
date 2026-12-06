"""Fixed-probability mask carry/redraw mixture for the existing order block MH.

No truth labels or dataset-specific rules. The full mixture mask mass is used
in both MH directions, including overlap when redraw reproduces the old mask.
The coefficient proposal and target density are inherited unchanged.
"""
from pathlib import Path
import sys
import numpy as np

from order_block import Problem,State,Block,insertion,OrderKernel as OriginalOrderKernel


class OrderKernel(OriginalOrderKernel):
    def __init__(self,problem,df=5.,scale=1.2,maxiter=100,keep_probability=.5):
        super().__init__(problem,df,scale,maxiter)
        self.keep_probability=float(keep_probability)
        if not 0<=self.keep_probability<=1:
            raise ValueError('keep_probability must be in [0,1]')

    def block_mask_q(self,destination,carried):
        p=self.keep_probability
        same=np.array_equal(destination,carried)
        if p==0:return super().block_mask_q(destination,carried)
        if p==1:return 0. if same else -np.inf
        redraw=np.log1p(-p)+super().block_mask_q(destination,carried)
        keep=np.log(p) if same else -np.inf
        return float(np.logaddexp(keep,redraw))

    def propose(self,old,rng,pair=None):
        if self.keep_probability==0:
            # Exact original random-number path at the legacy endpoint.
            new,rec=super().propose(old,rng,pair)
            order,l,r=insertion(self.p.H,rec['source']-1,rec['destination']-1)
            rec.update(keep_selected=False,refreshed_stick=-1,
                mask_changed=not np.array_equal(new.mask[:,l:r+1],old.mask[:,order[l:r+1]]),
                proposed_first_knots=int(new.mask[:,0].sum()-1),keep_probability=0.)
            return new,rec
        source,destination=self.p.draw_pair(old,rng) if pair is None else pair
        order,l,r=insertion(self.p.H,source,destination)
        new=old.copy();new.atoms=old.atoms[order];new.mask=old.mask[:,order].copy()
        keep=bool(rng.random()<self.keep_probability);refreshed=-1
        if not keep:
            h=int(rng.integers(l,r+1));new.mask[:,h]=self.p.draw_mask(rng);refreshed=h+1
        new.alpha=old.alpha[order].copy();new.beta=old.beta[:,order].copy()*new.mask
        block=Block(self.p,new,l,r);q=self.fitted_proposal(block)
        new=block.parameters(q.draw(rng))
        rec=self.ratio(old,new,source,destination)
        rec.update(source=int(source+1),destination=int(destination+1),
            accepted=bool(np.log(rng.random())<min(0,rec['log_ratio'])),
            knots_old=int(old.mask[:,l:r+1].sum()-(r-l+1)),
            knots_new=int(new.mask[:,l:r+1].sum()-(r-l+1)),
            destination_knots=int(new.mask[:,destination].sum()-1),
            pair_forced_for_diagnostic=pair is not None,keep_selected=keep,
            refreshed_stick=refreshed,
            mask_changed=not np.array_equal(new.mask[:,l:r+1],old.mask[:,order[l:r+1]]),
            proposed_first_knots=int(new.mask[:,0].sum()-1),
            keep_probability=self.keep_probability)
        return new,rec
