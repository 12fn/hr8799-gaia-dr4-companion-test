"""HR 8799 in Gaia DR4: full gaia_source row plus every nss/exoplanet/bright-star table. Read-only ADQL."""
import urllib.request,urllib.parse,csv,io,time
S='2832463659640297472'; T='https://gea.esac.esa.int/tap-server/tap/sync'
def q(s):
    try: return list(csv.reader(io.StringIO(urllib.request.urlopen(T,data=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s)).encode(),timeout=150).read().decode())))
    except urllib.error.HTTPError as e: return 'ERR '+e.read().decode(errors='replace')[:200].replace('\n',' ')
    except Exception as e: return 'ERR '+repr(e)[:200]
def show(t,r):
    if isinstance(r,str): print(t,r); return
    print(t,'rows',len(r)-1)
    for x in r[1:]: print('   ',{k:v for k,v in zip(r[0],x) if v not in('','null')})
show('gaia_source',q(f'SELECT * FROM gaiadr4.gaia_source WHERE source_id={S}'))
for t in ('all_source_astrometry','all_source_flags','bright_source_astrometry','nss_acceleration_astro','nss_two_body_orbit','nss_multiple_orbits','nss_masses','nss_multiplicity','nss_non_linear_spectro','nss_resolved_pair','nss_vim_fl','gaia_exoplanet_candidates','rvs_two_body_orbit','rv_constrained_single_systems','vari_summary','spurious_signal'):
    show(t,q(f'SELECT * FROM gaiadr4.{t} WHERE source_id={S}')); time.sleep(1)
show('columns',q("SELECT table_name,column_name FROM tap_schema.columns WHERE table_name LIKE 'gaiadr4%' AND (column_name LIKE '%ruwe%' OR column_name LIKE '%excess_noise%' OR column_name LIKE '%has_epoch%')"))
