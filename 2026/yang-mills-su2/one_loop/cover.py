"""Prove aGap >= 2 for the isolated square on the entire interval x >= 1/8."""
from certificate import Q, certify, outward
from pathlib import Path
import csv

def cells():
    # b = 1/x. The intervals abut. No interpolation of spectral data.
    for start,end,count in [(Q(2,5),Q(8,5),48),(Q(8,5),Q(2),8),
                            (Q(2),Q(4),24),(Q(4),Q(8),32)]:
        step=(end-start)/count
        for i in range(count):
            yield start+i*step,start+(i+1)*step

def enclose(left,right):
    b=(left+right)/2
    degree=8+4*int(b)
    bits=160
    lower=certify(1/b,degree,bits)[4]
    # Use a downward-rounded rational anchor so CSV columns suffice to audit.
    anchor=Q(outward(lower))
    result=(b*anchor-4*(right**2-b**2))/right
    if result < 2:
        raise ArithmeticError('Insufficient bound at '+str(b))
    return degree,bits,outward(anchor),outward(result)

def run():
    data=[]
    prev=Q(2,5)
    for left,right in cells():
        if left!=prev or right<=left:
            raise ValueError('Coverage gap')
        data.append([left,right,(left+right)/2,*enclose(left,right)])
        prev=right
    if prev!=8:
        raise ValueError('Missing endpoint')
    with (Path(__file__).parent/'cover.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['inverse_x_left','inverse_x_right','inverse_x_anchor',
                      'trial_degree','trial_bits','anchor_lower','whole_interval_lower'])
        out.writerows(data)
    print('Number of contiguous intervals:',len(data))
    print('Smallest certified cell bound:',outward(min(Q(t[-1]) for t in data)))

if __name__=='__main__':
    run()
