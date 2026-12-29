"""Check rational box partitions, then run the fixed-point checker on every box."""
from fractions import Fraction as Q
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import subprocess,sys
if not __debug__:
    raise RuntimeError("Enable assertions")
def cover(boxes):
    assert boxes
    if not boxes[0]:
        assert len(boxes)==1
        return
    intervals = {b[0] for b in boxes}
    stops = sorted({x for iv in intervals for x in iv})
    assert stops[0]==0 and stops[-1]==1
    for a,b in zip(stops,stops[1:]):
        cover([q[1:] for q in boxes if q[0][0]<=a and b<=q[0][1]])
def read():
    items=[]
    reduced={0:[],1:[]}
    for line in Path('partition.txt').read_text().splitlines():
        nums=list(map(int,line.replace('/',' ').split()))
        assert len(nums)==9
        h=nums[0]
        assert h in (0,1)
        intervals=[]
        for j in range(1,9,2):
            i,n=nums[j:j+2]
            assert 0<=i<n<=2*10**6
            intervals.append((Q(i,n),Q(i+1,n)))
        items.append(' '.join(map(str,nums))+'\n')
        reduced[h].append(tuple(intervals))
    for h in (0,1):
        cover(reduced[h])
        print("Calibration",h,"covered by",len(reduced[h]),"boxes.",flush=True)
    return items
def check(rows):
    inp=str(len(rows))+'\n'+''.join(rows)
    out=subprocess.run(['./check'],text=True,input=inp,stdout=subprocess.PIPE,check=True)
    assert out.stdout==str(len(rows))+'\n'
    return len(rows)
if __name__=='__main__':
    lines=read()
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    assert 1<=n<=len(lines)
    with ThreadPoolExecutor(n) as pool:
        counts=list(pool.map(check,[lines[j::n] for j in range(n)]))
    assert sum(counts)==len(lines)
    print('All',sum(counts),'boxes certified.')

