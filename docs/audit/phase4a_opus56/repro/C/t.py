import re
s=open('fwer.py').read()
s=s.replace('''    return corpus(q,l,st),m
''','''    tile=lambda n,k=4,L=152: [np.tile(x,k) for x in iid(rng,n,L//k)]
    if s=="tan_small": q=tile(40)+iid(rng,200,152); l=[1]*40+[0]*200; m=M2+M34
    if s=="tan_big": q=iid(rng,40,152)+tile(200); l=[1]*40+[0]*200; m=M2+M34
    if s=="tan_bal": q=tile(100)+iid(rng,100,152); l=[1]*100+[0]*100; m=M2+M34
    if s=="tan2_small": q=tile(40,2)+iid(rng,200,152); l=[1]*40+[0]*200; m=M2+M34
    if s=="lower_big1st": q=mk1(rng,40,150,TB)+mk1(rng,200,150,TA); l=[1]*40+[0]*200; m=M34
    return corpus(q,l,st),m
''')
open('fwer2.py','w').write(s)
