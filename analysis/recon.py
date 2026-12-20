"""Reconstruct the (a, m) posterior of Lagrange+2026 from their Fig. 3 filled contours; check against their stated mode weights and Ext. Data Fig. 1 percentiles.
recon.draw(n,variant,rng) -> a [au], m [MJup]. Variants: A = contour levels read as 2-D Gaussian sigmas (1-exp(-s^2/2)); B = 1-D sigmas (erf); C = log-uniform over the whole 3-sigma region; D = uniform in linear a,m over the region."""
import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt
from math import erf
im=np.asarray(Image.open('figs/lagrange_fig3.png').convert('RGB')).astype(int); X0,X1,Y1,Y0=258,1377,153,1272
# axis calibration (pixels): x 0.1->255, 1->818, 10->1380; y 1->1275, 10->786, 100->297
PAL=np.array([[255,255,255],[135,206,250],[0,0,255],[255,0,255],[255,0,0],[255,165,0],[255,255,0]]); sub=im[Y1:Y0,X0:X1]; d=np.abs(sub[:,:,None]-PAL).sum(-1); lab=d.argmin(-1); good=d.min(-1)<30
i=distance_transform_edt(~good,return_distances=False,return_indices=True); L=lab[tuple(i)]
yy,xx=np.mgrid[Y1:Y0,X0:X1]; LA=-1+(xx-255)/562.5; LM=2-(yy-297)/489.; inside=L>0
sg=np.array([3,2.5,2,1.5,1,.5]); enc=dict(A=1-np.exp(-sg**2/2),B=np.array([erf(s/2**.5) for s in sg]))
def weights(v):
    W=np.zeros(L.shape)
    if v in enc:
        p=enc[v]/enc[v][0]; p=np.append(p,0.)
        for k in range(6): W[L==k+1]=(p[k]-p[k+1])/(L==k+1).sum()
    elif v=='C': W[inside]=1
    elif v=='D': W[inside]=10**(LA+LM)[inside]
    return W/W.sum()
def draw(n,v,rng):
    k=rng.choice(L.size,n,p=weights(v).ravel()); return 10**(LA.ravel()[k]+(rng.random(n)-.5)/562.5),10**(LM.ravel()[k]+(rng.random(n)-.5)/489.)
def lower_envelope():
    "lowest mass inside the 3-sigma region at each distance"
    c=np.flatnonzero(inside.any(0)); return 10**LA[0,c],10**np.array([LM[np.flatnonzero(inside[:,k]).max(),k] for k in c])
if __name__=='__main__':
    rng=np.random.default_rng(1); print('pixels per band',[int((L==k).sum()) for k in range(1,7)]); print('published: mode weights 78.5 / 7 / 14.5 % (2-3 au / 0.8 au / 0.5 au); Ext. Data Fig. 1 a 16/50/84%% ~ 0.82, 2.33, 3.12 au; m ~ 10.5, 15, 47 MJ; peak 11.5 MJ')
    for v in 'ABCD':
        a,m=draw(200000,v,rng); print(v,'weights a>1.15: %.1f  0.70-1.15: %.1f  <0.70: %.1f %%'%(100*(a>1.15).mean(),100*((a>.7)&(a<=1.15)).mean(),100*(a<=.7).mean()),'| a',np.percentile(a,[16,50,84]).round(2),'m',np.percentile(m,[16,50,84]).round(1))
    a,m=lower_envelope(); print('region: a %.2f-%.2f au; lower envelope'%(a.min(),a.max()),[(round(float(x),2),round(float(np.interp(x,a,m)),1)) for x in (.5,.8,1.2,1.5,2,2.5,3,4,5,6)])
