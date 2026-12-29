from fractions import Fraction as Q
import itertools,math
from math import comb
def bern(nodes):
 N=len(nodes)
 def b(j,t,n=N-1):return comb(n,j)*t**j*(1-t)**(n-j)
 X=[[b(j,t) for j in range(N)]+[int(i==j) for j in range(N)]for i,t in enumerate(nodes)]
 for j in range(N):
  x=X[j][j];X[j]=[v/x for v in X[j]]
  for i in range(N):
   if i!=j:X[i]=[v-X[i][j]*w for v,w in zip(X[i],X[j])]
 return [u[N:]for u in X]
