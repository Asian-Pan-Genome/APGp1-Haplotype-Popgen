import math, numpy as np

def hudson_t(p1,p2,n1,n2):
    hb=p1*(1-p2)+p2*(1-p1)
    if hb<=0 or n1<=1 or n2<=1: return None
    hw=(p1-p2)**2 - p1*(1-p1)/(n1-1) - p2*(1-p2)/(n2-1)
    fst=hw/hb
    if (not math.isfinite(fst)) or (1-fst)<=0: return None
    return fst, -math.log(1-fst)

def pbscan_site(ac,nind,maf):
    an=[2*n for n in nind]
    if min(nind)<=1: return None
    alt=sum(ac); total=sum(an); ref=total-alt
    if alt==0 or ref==0: return None

    # PBScan chooses the globally minor allele, then applies its pairwise MAF filter.
    minor_alt = ref >= alt
    pm=[]
    for i,j in ((0,1),(0,2),(1,2)):
        den=an[i]+an[j]
        num=(ac[i]+ac[j]) if minor_alt else den-(ac[i]+ac[j])
        pm.append(num/den)
    if any(x<maf for x in pm): return None

    p=[ac[i]/an[i] for i in range(3)]
    x12=hudson_t(p[0],p[1],nind[0],nind[1])
    x13=hudson_t(p[0],p[2],nind[0],nind[2])
    x23=hudson_t(p[1],p[2],nind[1],nind[2])
    if None in (x12,x13,x23): return None
    f12,t12=x12; f13,t13=x13; f23,t23=x23
    b1=(t12+t13-t23)/2
    b2=(t12+t23-t13)/2
    b3=(t13+t23-t12)/2
    gmaf=min(alt/total,1-alt/total)
    return dict(PBS1=b1,PBS2=b2,PBS3=b3,FST12=f12,FST13=f13,FST23=f23,
                AF1=p[0],AF2=p[1],AF3=p[2],global_MAF=gmaf,
                pairMAF12=pm[0],pairMAF13=pm[1],pairMAF23=pm[2])

def maf_bin(x,edges):
    if not math.isfinite(x) or x<edges[0] or x>edges[-1]+1e-12: return -1
    if abs(x-edges[-1])<1e-12: return len(edges)-2
    i=int(np.searchsorted(edges,x,side="right")-1)
    return i if 0<=i<len(edges)-1 else -1
