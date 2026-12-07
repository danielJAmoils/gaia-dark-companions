import pandas as pd, numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from gaiadc import cdn_dr4 as c
m=pd.read_parquet('data/dr4/accel/dr3accel_dr4orbit_cdnsubset.parquet')
m=m[np.isfinite(m.fM)&(m.fM>0)].copy()
acc=np.hypot(m.accel_ra,m.accel_dec); accerr=np.hypot(m.accel_ra_error,m.accel_dec_error)
jer=np.hypot(m.deriv_accel_ra,m.deriv_accel_dec); jerr=np.hypot(m.deriv_accel_ra_error,m.deriv_accel_dec_error)
X=pd.DataFrame({'lacc':np.log10(acc),'lacc_snr':np.log10(acc/accerr),'ljer':np.log10(jer),'ljer_snr':np.log10(jer/jerr),
  'lplx':np.log10(m.parallax_3),'plx_snr':m.parallax_3/m.parallax_error,'sig':m.significance_3,'gof':m.goodness_of_fit,
  'acc9':(m.nss_solution_type=='Acceleration9').astype(int),'lg':np.log10(m.g),'lm2min':np.log10(m.m2min_T3),'lnest':np.log10(m.n_est)})
y=np.log10(m.fM.to_numpy())
groups=c.region_of(m.source_id, c.manifest('Non-single_stars/NssTwoBodyOrbit'))
pred=np.zeros(len(y)); q05=np.zeros(len(y)); q95=np.zeros(len(y))
H=lambda **k: HistGradientBoostingRegressor(max_iter=300,learning_rate=0.05,**k)
for tr,te in GroupKFold(5).split(X,y,groups):
    pred[te]=H().fit(X.iloc[tr],y[tr]).predict(X.iloc[te])
    q05[te]=H(loss='quantile',quantile=0.05).fit(X.iloc[tr],y[tr]).predict(X.iloc[te])
    q95[te]=H(loss='quantile',quantile=0.95).fit(X.iloc[tr],y[tr]).predict(X.iloc[te])
r=y-pred
rs=lambda v:1.4826*np.median(np.abs(v-np.median(v)))
print(f'n={len(y)}  held-out-region R2 = {1-np.var(r)/np.var(y):.3f}; robust residual scatter {rs(r):.3f} dex vs raw spread {rs(y):.3f} dex')
print(f'coverage [q05,q95]: {np.mean((y>=q05)&(y<=q95)):.3f} (target 0.90); above q05: {np.mean(y>=q05):.3f} (target 0.95)')
m['pred']=pred; m['q05']=q05
bh=m[m.source_id==6905816175086865792]
print('BH26: true log fM %.2f, predicted %.2f, q05 %.2f; rank by pred %d / %d; rank by q05 %d'%(np.log10(bh.fM.iloc[0]),bh.pred.iloc[0],bh.q05.iloc[0],(m.pred>bh.pred.iloc[0]).sum()+1,len(m),(m.q05>bh.q05.iloc[0]).sum()+1))
for k in (20,100,500):
    top=m.sort_values('pred',ascending=False).head(k); print('top-%d by prediction: frac fM>0.5 = %.2f, fM>1 = %.2f, median true fM %.3f'%(k,(top.fM>0.5).mean(),(top.fM>1).mean(), top.fM.median()))
print('base rate fM>0.5: %.4f, fM>1: %.4f'%((m.fM>0.5).mean(),(m.fM>1).mean()))
