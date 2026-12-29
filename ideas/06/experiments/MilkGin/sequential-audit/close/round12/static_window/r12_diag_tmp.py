from fractions import Fraction as F
import heapq, time
import r12_tighten as T, r12_common as C12, r12_core as C12C
import cert_core as C9
kappa=F(16667,10000); wd=F(98,297); wp=F(1,297); h=kappa-1
psi=C12.psi_of(h); polys=C12.polys_f(wd,wp)
stack=[((F(0),F(1)),(F(0),F(1)),(F(0),F(1)))]
heap=[]; counter=0; nsplit=0; leaves=0; t0=time.time()
while leaves<300:
    while stack:
        box=stack.pop(); info,status=T.classify(box,h,polys)
        if status=='outside': continue
        if status=='split': nsplit+=1; stack.extend(C9.split(box)); continue
        counter+=1; heapq.heappush(heap,(-info['hi'],counter,info)); leaves+=1
    neg,_,info=heap[0]; max_hi=-neg
    print('leaves',leaves,'nsplit',nsplit,'t',round(time.time()-t0,1),'diff',float(max_hi-psi),'ch',info['ch'],'mode',info['mode'],'box',[[float(x) for x in iv] for iv in info['box']],'vhi_diff',None if info['vhi'] is None else float(info['vhi']-psi), flush=True)
    heapq.heappop(heap); leaves-=1; nsplit+=1
    stack.extend(C9.split(info['box']))
