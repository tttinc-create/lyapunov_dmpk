import json, mpmath as mp
from k1_series import series
def m_exact(N,t):
    f=lambda s: mp.log(mp.hyp1f2(N-mp.mpf(1)/2,N,N,4*N*N*s*s))
    return mp.diff(f,t)/(4*N)
# 1. series check to higher order for a few N
for N in (2,3,7):
    c=series(N,11)
    ser=mp.taylor(lambda s: m_exact(N,s),0,11)
    print("N=%d series match:"%N, all(abs(ser[i+1]-mp.mpf(c[i].numerator)/c[i].denominator)<1e-8 for i in range(11)))
# 2. large N limit
for t in (0.25,1.0,2.0):
    print("t=%.2f"%t,"  m(N=16,64,256,1024) =",[float(m_exact(N,t)) for N in (16,64,256,1024)],"  large-N formula:",float(mp.sqrt(1+1/(16*t*t))-1/(4*t)))
# 3. simulations (noise in the runs has sigma_H^2 = D = 1+1/N, seen at xi0=0)
r=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'results_bottom.json')))
print("gamma_1: exact finite-N formula vs simulation vs N=inf formula")
for x in sorted(r,key=lambda x:(x['xi0'],x['N'])):
    if x['kind']!='full' or x['xi0']==0: continue
    N=x['N']; D=1+1.0/N; xi=x['xi0']
    g=D*(1-1/(2*N))+xi*float(m_exact(N,xi/D))
    ginf=1-0.25+(xi*xi+1/16)**0.5
    print(f"  xi0={xi:.2f} N={N:3d}: exact {g:.4f}   sim {x['g1']:.4f}   (N=inf {ginf:.4f})")
