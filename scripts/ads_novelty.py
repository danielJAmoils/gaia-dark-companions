"""ADS novelty searches for the project's claims (reads ADS_TOKEN from .env; never prints it).
Run: python scripts/ads_novelty.py > data/ads_novelty.txt"""
import requests

ENV = dict(l.split("=", 1) for l in open(".env", encoding="utf-8").read().splitlines()
           if "=" in l and not l.strip().startswith("#"))
TOK = ENV["ADS_TOKEN"].strip().strip('"').strip("'")
URL = "https://api.adsabs.harvard.edu/v1/search/query"

QUERIES = {
    "i  DR3->DR4 orbit confirmation / prospective vetting test":
        'abs:("Gaia DR3" AND ("DR4" OR "Data Release 4") AND (orbit OR "non-single") AND (confirm* OR compar* OR predict*)) year:2024-2026',
    "ii DR3 NSS orbit uncertainties underestimated":
        'abs:("Gaia" AND ("two-body" OR "orbital solution" OR "non-single star") AND (uncertaint* OR error*) AND (underestimat* OR inflat*)) year:2022-2026',
    "iii a0/a1 photocentre vs spectroscopic orbit, luminous companion, population":
        'abs:("Gaia" AND (photocentre OR photocenter) AND ("flux ratio" OR "luminous companion") AND (AstroSpectroSB1 OR spectroscopic)) year:2022-2026',
    "iv  pulsation timing vs Gaia orbits":
        'abs:(("pulsation timing" OR "phase modulation") AND "Gaia" AND (orbit OR astrometric)) year:2022-2026',
    "v   giant primary mass bias in dark-companion searches":
        'abs:("Gaia" AND ("dark companion" OR "black hole") AND (giant OR "red giant") AND (mass) AND (asteroseism* OR APOKASC OR overestimat*)) year:2023-2026',
    "vi  eROSITA x Gaia astrometric binaries / dormant compact objects":
        'abs:(("eROSITA" OR "X-ray") AND "Gaia" AND ("astrometric binar*" OR "dormant" OR "dark companion")) year:2023-2026',
    "vii KIC 3975085 / KIC 10267850":
        'full:("KIC 3975085" OR "KIC 10267850" OR "2127900555635640832" OR "2073227344255464320")',
    "B1  long-period / partial-orbit bias of Gaia orbits, mass function robustness":
        'abs:("Gaia" AND ("partial orbit" OR "orbital period" ) AND (baseline OR "time span" OR "longer than") AND (bias OR degenera*)) year:2022-2026',
    "B2  Gaia DR4 parallax zero point":
        'abs:("Gaia DR4" AND parallax AND ("zero point" OR "zero-point" OR zeropoint OR offset)) year:2026',
    "B3  Gaia epoch RVs to test astrometric dark companions":
        'abs:("Gaia" AND ("epoch radial velocit*" OR "per-transit" OR "epoch RV*") AND ("dark companion" OR "neutron star" OR "black hole" OR "white dwarf")) year:2024-2026',
    "B4  Gaia DR4 black holes X-ray / wind accretion":
        'abs:("Gaia" AND ("black hole" OR "BH15" OR "BH3") AND ("wind accretion" OR "X-ray") AND (dormant OR "DR4")) year:2025-2026',
    "C1  candidate ids (full text)":
        'full:("4600723410759259264" OR "5870509841674585472" OR "3091265538355830144" OR "5256805503783961472" OR "4060423843624457728")',
}


def search(q, rows=12):
    r = requests.get(URL, params={"q": q, "rows": rows, "sort": "date desc",
                                  "fl": "bibcode,title,first_author,year,citation_count"},
                     headers={"Authorization": "Bearer " + TOK}, timeout=180)
    r.raise_for_status()
    js = r.json()["response"]
    return js["numFound"], js["docs"]


for name, q in QUERIES.items():
    try:
        n, docs = search(q)
    except Exception as e:
        print(f"\n## {name}\n  FAILED: {e}")
        continue
    print(f"\n## {name}  (numFound {n})")
    for d in docs:
        t = (d.get("title") or [""])[0]
        print(f"  {d.get('year')} {d.get('bibcode')} {d.get('first_author', '')}: {t[:150]}")
