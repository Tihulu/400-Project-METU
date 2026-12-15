
from pathlib import Path
import numpy as np, base64, json, re, io
from PIL import Image
from scipy.ndimage import correlate

from math import pi
web=Path(__file__).resolve().parents[1]
root=web.parent
archive=json.loads((root/"hawkingradipytsim.ipynb").read_text())
plots={}
for k,left,x0,x1,step in [(3,44,59,364,.1),(6,50,66,370,.05),(4,51,66,370,.25),(7,44,59,364,.2),(10,44,59,364,.1),(9,44,59,364,.1)]:
 c=archive['cells'][k]
 b64=next(''.join(o['data']['image/png']).replace('\n','') for o in c['outputs'] if 'image/png' in o.get('data',{}))
 img=np.asarray(Image.open(io.BytesIO(base64.b64decode(b64))).convert('RGB')).astype(int)
 tick=np.where(img[20:240,left-2,:].max(axis=1)==0)[0][::-1]+20
 slope,offset=np.polyfit(np.arange(len(tick))*step,tick,1)
 rs=np.arange(10 if k in (6,7) else 1,40)/10
 X=np.rint(np.linspace(x0,x1,len(rs))).astype(int)
 y,x=np.ogrid[-3:4,-3:4]
 def score(channel):
  col=np.maximum(img[:,:,channel]-img[:,:,1],0)
  if channel==0:
   col[25:61,:left+130]=np.minimum(255,col[25:61,:left+130]*5)
   col[25:61,left+15:left+23][img[25:61,left+15:left+23,1]<100]=0
  return correlate(col,((x*x+y*y)<11).astype(int))
 red,blue=score(0),score(2)
 coords=[]
 for xi in X:
  xc=int(xi-1+np.argmax(blue[75:232,xi-1:xi+2].max(0)))
  yc=int(np.argmax(red[29:232,xc])+29)
  coords.append([xc,yc if red[yc,xc]>4500 else None])
 exact=pi/16*.5*(1+2.5/rs)**.25
 cum=pi/8*np.cumprod(.5*(1+2.5/rs)**.25)
 if k in [3,6]:
  assert max(abs((v-offset)/slope-h)*abs(slope) for (_,v),h in zip(coords,cum))<.8
 print(k, "hidden",rs[[v is None for _,v in coords]],"unit",1/abs(slope))
 plots[k]=dict(xy=coords,zero=offset,unit=1/abs(slope),b64=b64,w=img.shape[1],h=img.shape[0])
fit=next(''.join(o['data']['image/png']).replace('\n','') for o in archive['cells'][5]['outputs'] if 'image/png' in o.get('data',{}))
(web / "lab-data.js").write_text("const plots="+json.dumps(plots,separators=(",",":"))+";\nconst fitImage="+json.dumps(fit)+";\n")
