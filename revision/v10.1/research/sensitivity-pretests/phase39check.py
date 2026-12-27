import numpy as np,os,sys,csv
from pathlib import Path
os.chdir(Path(__file__).resolve().parent/'data')
sys.path.insert(0,str(Path.cwd()/'hardware'))
from robustness import eval_env,rf,Vd
from hardware import series
A=np.load("../real39.npy")
Z=np.random.default_rng(3198).standard_normal((2048,16))
for deg in [5,10,20]:
 E=np.exp(1j*np.deg2rad(deg)*Z)
 P=np.concatenate([eval_env(A[:,None]*block[None,:,None,:]) for block in np.array_split(E,128)],axis=1)
 gap=100*(1-P[:,:,0]/P[:,:,1])
 print('minimum',gap.min(),'RF check',np.max(abs(__import__('robustness').power(np.mean(np.exp(rf((A*E[0]).reshape(-1,16),65536)),axis=1)).reshape(39,2)-P[:,0,:])))
 print(deg,'>1 trial fraction',np.mean(gap>1),'trial winner fraction',np.mean(gap>0),'median>1',sum(np.median(gap,1)>1),'median wins',sum(np.median(gap,1)>0),'median med',np.median(np.median(gap,1)),flush=True)