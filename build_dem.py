#!/usr/bin/env python3
"""Generate route DEM samples from the exact geometry embedded in index.html.
Source: GSI elevation tiles. Output does not contain GPX elevations.
"""
import collections, concurrent.futures, datetime, hashlib, io, json, math, pathlib, statistics, sys, time, urllib.error, urllib.request
from PIL import Image
BASE='https://cyberjapandata.gsi.go.jp/xyz'
MODELS=[('DEM5A','dem5a_png',15),('DEM5B','dem5b_png',15),('DEM5C','dem5c_png',15),('DEM10B','dem_png',14)]
STEP=10; GAP=300

def load_tracks(path):
    s=pathlib.Path(path).read_text(encoding='utf-8'); raw=s.split('const tracks=',1)[1]; return json.JSONDecoder().raw_decode(raw)[0]
def decode(rgb):
    r,g,b=rgb[:3]; v=(r<<16)|(g<<8)|b
    return None if v==8388608 else (v if v<8388608 else v-16777216)/100

def pixel(lat,lon,z):
    n=256*2**z; x=int((lon+180)/360*n); y=int((1-math.asinh(math.tan(math.radians(lat)))/math.pi)/2*n)
    return x//256,y//256,x%256,y%256

def sample_points(points):
    # exact route endpoints plus regular samples; split at geometry gaps
    out=[(points[0][2],points[0][0],points[0][1],False)]; next_d=points[0][2]+STEP
    for a,b in zip(points,points[1:]):
        d=b[2]-a[2]
        if d<=0: continue
        if d>GAP:
            if out[-1][0]<a[2]: out.append((a[2],a[0],a[1],True))
            out.append((b[2],b[0],b[1],False)); next_d=b[2]+STEP; continue
        while next_d<=b[2]:
            f=(next_d-a[2])/d; out.append((next_d,a[0]+(b[0]-a[0])*f,a[1]+(b[1]-a[1])*f,True)); next_d+=STEP
    b=points[-1]
    if out[-1][0]<b[2]: out.append((b[2],b[0],b[1],True))
    return out

def tile_job(job):
    model,folder,z,x,y,items=job
    url=f'{BASE}/{folder}/{z}/{x}/{y}.png'
    for attempt in range(3):
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'MCT-route-elevation-builder/1.0 (GSI DEM; one-time route analysis)'})
            with urllib.request.urlopen(req,timeout=20) as r: raw=r.read()
            im=Image.open(io.BytesIO(raw)).convert('RGB')
            if im.size!=(256,256): raise ValueError('Unexpected tile dimensions')
            px=im.load(); return [(i,decode(px[u,v]),model) for i,u,v in items],False
        except urllib.error.HTTPError as e:
            if e.code==404: return [],False
            if attempt==2: print(f'HTTP {e.code}: {url}',file=sys.stderr)
        except Exception as e:
            if attempt==2: print(f'Tile error: {url}: {e}',file=sys.stderr)
        time.sleep(2**attempt)
    return [],True

def process(tracks):
    allpts=[]; slices={}
    for t in tracks:
        start=len(allpts); allpts.extend(sample_points(t['points'])); slices[t['id']]=(start,len(allpts))
    values=[None]*len(allpts); models=[None]*len(allpts); failures=0
    for model,folder,z in MODELS:
        groups=collections.defaultdict(list)
        for i,(d,lat,lon,ok) in enumerate(allpts):
            if values[i] is None:
                x,y,u,v=pixel(lat,lon,z); groups[x,y].append((i,u,v))
        print(f'{model}: {len(groups)} tiles',flush=True)
        jobs=[(model,folder,z,x,y,items) for (x,y),items in groups.items()]
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for results,failed in pool.map(tile_job,jobs):
                failures+=int(failed)
                for i,h,m in results:
                    if h is not None: values[i]=h; models[i]=m
    if failures: raise RuntimeError(f'{failures} tile requests failed (not 404); retry before publishing')
    if not any(v is not None for v in values): raise RuntimeError('No elevation data retrieved')
    result={}; coverage={}
    for t in tracks:
        a,b=slices[t['id']]; pts=allpts[a:b]; raw=values[a:b]; src=models[a:b]
        # Median of three adjacent 10m measurements, never across a gap or missing sample.
        smooth=raw.copy()
        for i in range(1,len(raw)-1):
            if pts[i][3] and pts[i+1][3] and all(x is not None for x in raw[i-1:i+2]): smooth[i]=statistics.median(raw[i-1:i+2])
        valid=[False]+[pts[i][3] and smooth[i-1] is not None and smooth[i] is not None for i in range(1,len(pts))]
        # Continuous near-zero elevations can represent ferries/sea; don't treat as verified walking.
        i=0
        while i<len(pts):
            if raw[i] is None or abs(raw[i])>0.1: i+=1; continue
            j=i+1
            while j<len(pts) and pts[j][3] and raw[j] is not None and abs(raw[j])<=0.1: j+=1
            if pts[j-1][0]-pts[i][0]>=500:
                for k in range(i,j): smooth[k]=None; valid[k]=False
                if j<len(pts): valid[j]=False
            i=j
        result[t['id']]=[[round(p[0],3),None if h is None else round(h,2),bool(v),m] for p,h,v,m in zip(pts,smooth,valid,src)]
        known=sum(pts[i][0]-pts[i-1][0] for i in range(1,len(pts)) if valid[i]); total=pts[-1][0]-pts[0][0]
        coverage[t['id']]={'total_m':round(total,3),'known_m':round(known,3),'point_count':len(pts),'models':dict(collections.Counter(x or 'missing' for x in src))}
        print(t['id'],coverage[t['id']],flush=True)
    if coverage['main']['known_m']<=0: raise RuntimeError('No usable main route intervals')
    return result,coverage

def main():
    tracks=load_tracks('index.html'); key=hashlib.sha256(json.dumps([[t['id'],t['points']] for t in tracks],separators=(',',':')).encode()).hexdigest(); samples,coverage=process(tracks)
    out={'schema':1,'route_version':'2026-05-11','geometry_id':key,'source':'国土地理院 標高タイル DEM5A/5B/5C/10B','retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'step_m':STEP,'tracks':samples,'coverage':coverage}
    tmp=pathlib.Path('mct_dem.json.tmp'); tmp.write_text(json.dumps(out,ensure_ascii=False,separators=(',',':')),encoding='utf-8'); tmp.replace('mct_dem.json'); print('Wrote mct_dem.json',flush=True)
if __name__=='__main__': main()
