from approx import *
import json
N=8;n=N-1
nums=[0,1,4,8,12,16,19,20]
nodes=[Q(j,20) for j in nums]
L=bern(nodes)
def sub(v):
 rows=[v];a=[]
 for k in range(len(v)-1):
  w=rows[-1];rows.append([(x+y)/2 for x,y in zip(w,w[1:])])
 return [r[0]for r in rows],[r[-1]for r in rows[::-1]]
def refine(v,k):
 if k==0:return v
 a,b=sub(v)
 return refine(a,k-1)+refine(b,k-1)
def elevate(v):
 n=len(v)
 return [v[0]]+[(v[i-1]*i+v[i]*(n-i))/n for i in range(1,n)]+[v[-1]]
def prod_bern(nodes):
 v=[Q(1)]
 for x in nodes:
  n=len(v)
  v=[(b*(n-i)*(-x)+a*i*(1-x))/n for i,(a,b) in enumerate(zip([0]+v,v+[0]))]
 return v
def stats():
 dp=4
 a=list(zip(*[refine(list(v),dp)for v in zip(*L)]))
 J=refine([Q(1)]+[Q(0)]*7,dp)
 A=[sum(map(abs,row)) for row in a]
 B=[abs(row[0]) for row in a]
 U=[(x-y)/(1-z) for x,y,z in zip(A,B,J)if z!=1]
 W=refine(prod_bern(nodes),7)
 assert max(A)<Q(21,10) and max(map(abs,W))<Q(52,10**6)
 # Tensor Bernstein norm after excluding the (0,0,0) data site.
 q=10**9
 K=set((math.ceil(x*q),int(y*q),math.ceil(z*q)) for x,y,z in zip(A,B,J))
 for r in itertools.combinations_with_replacement(K,3):
  x,y,z=[math.prod(rr) for rr in zip(*r)]
  assert 2*(x-y)<=21*(q**3-z)
 w=refine(elevate([Q(t,10**6) for t in [0,262,52,52,52,52,52,52]]),7)
 assert all(x>=abs(y) for x,y in zip(w,W))
 w=refine([Q(0),Q(10)]+[Q(12,5)]*6,dp)
 assert all(x>=u-v for x,u,v in zip(w,A,B))
 print('Bernstein majorants passed.')
if not __debug__: raise RuntimeError("Enable assertions")
if __name__=='__main__':stats()
def header():
 import hashlib
 d=json.load(open('bounds.json'))
 assert d['data_sha256']==hashlib.sha256(open('data.json','rb').read()).hexdigest()
 assert d['area_factor_milli']==1010 and d['scale']==10**6
 assert d['order']==8 and d['parts_axy']==[16,8,4]
 def brace(u):
  if type(u)==list:return '{'+','.join(map(brace,u))+'}'
  assert int(u)==u and abs(u)<2**63
  return str(int(u))
 with open('tables.hpp','w') as f:
  print('// Numerators of Lagrange basis in the Bernstein basis',file=f)
  print('constexpr int nodes[8]='+brace(nums)+';',file=f)
  den=[math.lcm(*[e.denominator for e in v])for v in L]
  num=[[q*e for e in v]for q,v in zip(den,L)]
  assert max(max(map(abs,v))for v in num)<2**30
  print('constexpr int denom[8]='+brace(den)+';',file=f)
  print('constexpr int weights[8][8]='+brace(num)+';',file=f)
  print('constexpr I deriv[2][16][8][4][4]={',file=f)
  for i in range(2):
   print('{',file=f)
   for a in range(16):
    print(brace([[d['boxes'][f'{a},{x},{y}'][str(i)]for y in range(4)]for x in range(8)])+',',file=f)
   print('},',file=f)
  print('};',file=f)
if __name__=='__main__':header()

