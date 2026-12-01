set -e
T=/data/scratch/ev-data/raw_iskut
mkdir -p $T/afdc
for d in naturalearth worldclim cams; do ln -sfn /data/ev-visualization/raw/$d $T/$d; done
python3 - <<'PY'
import csv
src='/data/ev-visualization/raw/afdc/st_CA.csv';dst='/data/scratch/ev-data/raw_iskut/afdc/st_CA.csv'
r=csv.DictReader(open(src,encoding='utf-8'));rows=list(r)
x=dict(next(z for z in rows if z['Access Code']=='public' and z['Status Code']=='E' and z['Access Days Time']==''))
x.update({'Station Name':'TEST Iskut (from heat-map Nov 28 cell)','Latitude':'57.84','Longitude':'-129.98','EV Network':'Non-Networked','EV DC Fast Count':'0'})
w=csv.DictWriter(open(dst,'w',encoding='utf-8',newline=''),fieldnames=r.fieldnames);w.writeheader();w.writerows(rows+[x])
PY
cd /home/claude/ev-visualization/model
EV_RAW=$T EV_WORK=/data/scratch/ev-data/work_iskut python3 seasonal.py > /data/scratch/ev-data/iskut.log 2>&1
