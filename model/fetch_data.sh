#!/usr/bin/env bash
# Downloads every model input into $EV_RAW (default /data/ev-visualization/raw), outside the repo.
# WorldClim may not be redistributed: never copy anything from $EV_RAW into the repo.
# Run order afterwards, for each EV_SCOPE in ca us na (Canada only, US only, Canada + US):
#   EV_SCOPE=<scope> python3 graph.py / seasonal.py / critical.py / sens3.py / render.py / export_web.py
# then once: python3 export_base.py; python3 build_site.py
set -euo pipefail
RAW=${EV_RAW:-/data/ev-visualization/raw}
mkdir -p "$RAW"/{naturalearth,worldclim,cams,afdc}

# Natural Earth 10m (public domain)
cd "$RAW/naturalearth"
for p in cultural/ne_10m_roads_north_america cultural/ne_10m_admin_0_countries \
         physical/ne_10m_lakes cultural/ne_10m_admin_1_states_provinces_lines; do
  n=$(basename "$p")
  curl -fsSL --retry 3 -o "$n.zip" "https://naciscdn.org/naturalearth/10m/$p.zip"
  mkdir -p "$n" && unzip -oq "$n.zip" -d "$n"
done

# WorldClim 2.1, 10 arc-min monthly mean temperature, 1970-2000 (non-commercial, no redistribution)
cd "$RAW/worldclim"
curl -fsSL --retry 3 -o wc2.1_10m_tavg.zip "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_tavg.zip"
unzip -oq wc2.1_10m_tavg.zip

# NOAA PSL GHCN-CAMS 2 m air temperature, monthly long-term mean 1991-2020 (acknowledgment requested)
cd "$RAW/cams"
curl -fsSL --retry 3 -o air.mon.ltm.1991-2020.nc "https://downloads.psl.noaa.gov/Datasets/ghcncams/Derived/air.mon.ltm.1991-2020.nc"

# AFDC Canada electric stations, all statuses and access types (any use; no DOE endorsement implied).
# NREL is now NLR: the API moved from developer.nrel.gov to developer.nlr.gov. DEMO_KEY is rate-limited;
# set NLR_API_KEY to use your own key.
cd "$RAW/afdc"
curl -fsSL --retry 3 -o st_CA.csv \
  "https://developer.nlr.gov/api/alt-fuel-stations/v1.csv?api_key=${NLR_API_KEY:-DEMO_KEY}&country=CA&fuel_type=ELEC&status=all&access=all"
date -u +%F > st_CA.downloaded
curl -fsSL --retry 3 -o st_US.csv \
  "https://developer.nlr.gov/api/alt-fuel-stations/v1.csv?api_key=${NLR_API_KEY:-DEMO_KEY}&country=US&fuel_type=ELEC&status=all&access=all"
date -u +%F > st_US.downloaded
echo "done: $RAW"
