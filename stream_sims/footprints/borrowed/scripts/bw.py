import json, urllib.request, csv, sys, time
URL="https://app.birdweather.com/graphql"
def q(query):
    req=urllib.request.Request(URL, data=json.dumps({"query":query}).encode(), headers={"Content-Type":"application/json","User-Agent":"research-script/1.0"})
    return json.load(urllib.request.urlopen(req, timeout=120))
rows=[]; after=None
while True:
    a=f', after:"{after}"' if after else ''
    d=q('{ stations(first:500%s){ pageInfo{hasNextPage endCursor} nodes{ id type country state continent coords{lat lon} earliestDetectionAt latestDetectionAt locationPrivacy } } }'%a)
    if 'errors' in d: print(d['errors']); break
    s=d['data']['stations']; 
    for n in s['nodes']:
        c=n.get('coords') or {}
        rows.append([n['id'],n['type'],n['country'],n['state'],n['continent'],c.get('lat'),c.get('lon'),n['earliestDetectionAt'],n['latestDetectionAt'],n['locationPrivacy']])
    print(len(rows), file=sys.stderr)
    if not s['pageInfo']['hasNextPage']: break
    after=s['pageInfo']['endCursor']; time.sleep(0.5)
with open(sys.argv[1],'w',newline='') as f:
    w=csv.writer(f); w.writerow(['station_id','type','country','state','continent','lat','lon','earliest_detection','latest_detection','location_privacy']); w.writerows(rows)
