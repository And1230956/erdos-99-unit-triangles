"""Make the literal array for the verifier. Only Python's standard library."""
from pathlib import Path
import json
data=json.loads(Path('data.json').read_text())
def brace(x):
 if type(x)==int:return str(x)
 return '{'+','.join(map(brace,x))+'}'
with open('parameters.hpp','w') as f:
 f.write('// Integer input for the two calibrations, in units of 10^(-10).\n')
 f.write('static constexpr struct {int k,l; long long c[2][9];} W[2][15]={\n')
 for a in (0,1):
  d=data[str(a)]
  assert d["scale"]==10**10 and len(d['waves'])==15
  f.write('{\n')
  for k,l,v,w in d['waves']:
   assert len(v)==len(w)==9
   f.write(brace([k,l,[v,w]])+',\n')
  f.write('},\n')
 f.write('};\nstatic constexpr long long spin[2][5][2]=')
 f.write(brace([data[str(a)]['spin'] for a in (0,1)])+';\n')

