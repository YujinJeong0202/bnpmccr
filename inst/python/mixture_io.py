from pathlib import Path
import os,json,time,csv
import numpy as np
from order_block_mixture import Problem,State,OrderKernel


def run_proposal(directory):
    try:
        d=Path(directory);n,p,H,seed=np.fromfile(d/'header.bin',dtype='<i4')
        read=lambda name:np.fromfile(d/(name+'.bin'),dtype='<f8')
        B=read('B').reshape((n,p),order='F');em=read('em').reshape((n,H),order='F')
        state=State(read('alpha'),read('beta').reshape((p,H),order='F'),
                    read('mask').reshape((p,H),order='F').astype(int),np.arange(H))
        omega,keep,df,scale,maxiter=read('config')
        rng=np.random.default_rng(int(seed));problem=Problem(B,em,omega=float(omega))
        kernel=OrderKernel(problem,df=float(df),scale=float(scale),maxiter=int(maxiter),keep_probability=float(keep))
        started=time.perf_counter();candidate,rec=kernel.propose(state,rng)
        chosen=candidate if rec['accepted'] else state
        left=min(rec['source'],rec['destination'])-1;right=max(rec['source'],rec['destination'])-1
        gh=read('gh');gh[left:right+1]=kernel.refresh_g(chosen,rng,left,right)
        for name,value in [('alpha_out',chosen.alpha),('beta_out',chosen.beta),('mask_out',chosen.mask),
                           ('gh_out',gh),('order_out',chosen.atoms+1)]:
            np.asarray(value,dtype='<f8').ravel(order='F').tofile(d/(name+'.bin'))
        rec['proposal_seconds']=time.perf_counter()-started
        keys=['accepted','source','destination','log_ratio','accept_prob','delta_ll','delta_prior',
              'mask_q_reverse_minus_forward','coef_q_reverse_minus_forward',
              'pair_q_reverse_minus_forward','destination_knots','proposal_seconds',
              'keep_selected','mask_changed','refreshed_stick','proposed_first_knots',
              'forward_fit_converged','reverse_fit_converged']
        np.asarray([rec[k] for k in keys],dtype='<f8').tofile(d/'audit.bin')
    finally:
        Problem.factor.cache_clear()
