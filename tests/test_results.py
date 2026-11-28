import numpy as np
import resetting as q
from experiment import reconstruct,clock

def test_threshold_and_rates():
    for eta,expected,rate in [(.1,3,.0052377185545),(.2,3,.0131453400748),(.3,2,.00842127787458)]:
        N,_=q.detecting_size(eta,2,8); assert N==expected
        _,R=q.harmonics(eta,2,N+2)
        rates=[q.rhp_over_r(R[:n+1]) for n in range(1,N+3)]
        assert np.all(np.diff(rates)>=-1e-12)
        assert abs(rates[N-1]-rate)<1e-10

def test_weak_extreme():
    for h,n in [(1,20),(2,24),(2.5,27)]: assert q.detecting_size('1e-24',h,30,110)[0]==n

def test_resolution():
    assert abs(q.tail_mass(2)-.25)<1e-12
    assert np.allclose([1/(2*q.quantile(2.5,z)) for z in [.25,.5,.9]],[.535,.688,1.656],atol=.001)
    assert np.isclose(q.shot_budget(.2,2,3)['negative_eigenvalue'],-.00012258913559,rtol=1e-7)

def test_dissipation():
    for rates,n in [([0,0,.5],3),([.4,.3,0],2),([.3,.4,.5],3)]:
        a=[q.pauli_rate(.0001,rates,k) for k in [1,2,3]]
        assert all(v<1e-10 for v in a[:n-1]); assert a[n-1]>1e-9
    Z=np.diag([1,-1]); L=q.lindblad(np.zeros((2,2)),[np.sqrt(.5)*Z]); assert np.isclose(q.general_rate(L,3,.001),q.pauli_rate(.001,[0,0,.5],3),rtol=1e-8)
    assert all(v>0 for v in q.mixed_witnesses(.005,2.5,.001))

def test_reconstruction():
    theta=.71; N=6; k=np.arange(1,N+1)
    G=reconstruct(np.cos(theta)**k,np.sin(theta)*np.cos(theta)**(k-1)); assert np.allclose(G,np.exp(-1j*theta*np.arange(N+1)))
    rng=np.random.default_rng(3); assert all(0<=clock(.2,1,rng)<=1 for _ in range(100))
