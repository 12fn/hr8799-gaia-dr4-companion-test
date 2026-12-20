"""Small ADQL helper (Gaia TAP sync). dr4_query.q(adql) -> list of dicts, or raises with the server's message."""
import urllib.request,urllib.parse,urllib.error,csv,io
def q(s,t=280):
    try: r=urllib.request.urlopen('https://gea.esac.esa.int/tap-server/tap/sync',data=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s)).encode(),timeout=t).read().decode()
    except urllib.error.HTTPError as e: raise RuntimeError(e.read().decode(errors='replace')[:600])
    return list(csv.DictReader(io.StringIO(r)))
import time
def qa(s,limit=900):
    "async TAP job, for anything the sync service times out on"
    b='https://gea.esac.esa.int/tap-server/tap/async'
    r=urllib.request.urlopen(b,data=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',PHASE='RUN',QUERY=s)).encode(),timeout=120); u=r.geturl(); t=time.time()
    while time.time()-t<limit:
        p=urllib.request.urlopen(u+'/phase',timeout=60).read().decode().strip()
        if p in('COMPLETED','ERROR','ABORTED'): break
        time.sleep(6)
    if p!='COMPLETED': raise RuntimeError(p+' '+urllib.request.urlopen(u+'/error',timeout=60).read().decode(errors='replace')[:400])
    return list(csv.DictReader(io.StringIO(urllib.request.urlopen(u+'/results/result',timeout=200).read().decode())))
