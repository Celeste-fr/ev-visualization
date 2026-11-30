# Places and start points per model scope (EV_SCOPE). Shared by seasonal.py, critical.py, build_site.py.
# ca = Canada only, us = United States only, na = Canada + US (border crossings allowed).
PL_CA={'Victoria':(-123.37,48.43),'Kelowna':(-119.50,49.89),'Prince George':(-122.75,53.92),'Prince Rupert':(-130.32,54.31),
 'Calgary':(-114.07,51.05),'Edmonton':(-113.49,53.55),'Regina':(-104.62,50.45),'Winnipeg':(-97.14,49.90),'Thunder Bay':(-89.25,48.38),
 'Toronto':(-79.38,43.65),'Montreal':(-73.57,45.50),'Halifax':(-63.57,44.65),"St. John's":(-52.71,47.56),'Whitehorse':(-135.06,60.72),
 'Dawson City':(-139.43,64.06),'Yellowknife':(-114.37,62.45),'Inuvik':(-133.72,68.36),'Goose Bay':(-60.42,53.30)}
# 18 US places, picked like the Canadian list: major cities across regions plus remote road ends (Fairbanks, Deadhorse).
PL_US={'Portland':(-122.68,45.52),'San Francisco':(-122.42,37.77),'Los Angeles':(-118.24,34.05),'Las Vegas':(-115.14,36.17),
 'Phoenix':(-112.07,33.45),'Salt Lake City':(-111.89,40.76),'Boise':(-116.20,43.62),'Denver':(-104.99,39.74),'Dallas':(-96.80,32.78),
 'Minneapolis':(-93.27,44.98),'Chicago':(-87.63,41.88),'Atlanta':(-84.39,33.75),'Miami':(-80.19,25.76),'Washington':(-77.04,38.91),
 'New York':(-74.01,40.71),'Anchorage':(-149.90,61.22),'Fairbanks':(-147.72,64.84),'Deadhorse':(-148.40,70.20)}
ORIGIN={'ca':('Vancouver',(-123.1207,49.2827)),'na':('Vancouver',(-123.1207,49.2827)),'us':('Seattle',(-122.3321,47.6062))}
CSVS={'ca':('st_CA.csv',),'us':('st_US.csv',),'na':('st_CA.csv','st_US.csv')}
def places(scope):
    return {'ca':PL_CA,'us':PL_US,'na':{**PL_CA,**PL_US}}[scope]
