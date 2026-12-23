"""Check the finite-input criterion by simulation of a chain and a branching graph.
For the cubic with a=.60, r0(t)=b*t on [0,1] is driven by u=b-f(b*t).
The source then evolves freely, with r0(1)=b. Downstream states are never reset.
End points are checks at finite time only. The analytical proof is in the manuscript.
"""
import numpy as np
from scipy.integrate import solve_ivp
a=.6
def f(x): return x*(1-x)*(x-a)
def solve(b,w,shape,method):
    # each edge is (parent,child,weight)
    edges=[(0,1,w)]
    if shape!='link':
        share=.06 if shape=='equal' else .01
        edges.extend([(0,2,.12),(1,3,share),(2,3,.12-share)])
    W=np.zeros((max(j for i,j,v in edges)+1,)*2)
    for i,j,v in edges:W[j,i]=v
    L=W-np.diag(W.sum(axis=1))
    def rhs(t, x):return f(x)+L@x
    def driven(t, y):
        r=np.r_[b*t,y]
        return rhs(t,r)[1:]
    def integrate(h,interval,y):
        t=solve_ivp(h,interval,y,method=method,rtol=2e-11,atol=1e-13)
        assert t.success
        return t.y[:,-1]
    mid=integrate(driven,(0,1),np.zeros(len(W)-1))
    end=integrate(rhs,(1,5000),np.r_[b,mid])
    target=0 if b<a else (a if b==a else 1)
    assert abs(end[0]-target)<1e-8
    if b>a and w<a*a/4:
        assert abs(end[1]-(a-np.sqrt(a*a-4*w))/2)<1e-7
    if b>a and w==a*a/4:
        assert end[1]<=a/2+1e-8
    if b>a and w>a*a/4:
        assert np.max(np.abs(1-end))<1e-8
    if shape!='link' and b>a:
        assert abs(end[2]-1)<1e-8
        if w<=a*a/4: assert end[3]<1-1e-4
    return end
if __name__=='__main__':
    for shape in ['link','equal','unequal']:
        for b in [.5,.6,.61,.95]:
            for w in [.085,.090,.095]:
                both=[solve(b,w,shape,m) for m in ['LSODA','Radau']]
                assert np.max(abs(both[1]-both[0]))<2e-7
                print(shape,'b',b,'weight',w,'at t=5000',both[0])
    print('All 36 cases checked with both solvers.')
