"""Download DR4 epoch astrometry for a list of source ids, one at a time, politely. Sizes go to epochs/sizes.txt. Does not analyse anything."""
import sys,os,time,urllib.request
for s in sys.argv[1:]:
    p=f'epochs/{s}.csv'
    if os.path.exists(p): continue
    u=f'https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{s}&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&LINKING_PARAMETER=SOURCE_ID&FORMAT=csv'
    for k in range(3):
        try: b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-scout/0.1'}),timeout=120).read(); break
        except Exception as e: b=b''; print(s,'retry',e,flush=True); time.sleep(10)
    if len(b)>2000: open(p,'wb').write(b)
    open('epochs/sizes.txt','a').write(f'{s} {len(b)}\n'); print(s,len(b),b[:40] if len(b)<2000 else '',flush=True); time.sleep(1.5)
