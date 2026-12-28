#!/usr/bin/env python3
"""Recover collection / release / publication dates for the undated MSV tips.

Least-squares dating of the 933-genome tree (notes/14_dating.md) lets LSD2 pick
dates freely for every tip whose collection year is unknown, and some of those
free dates land past the last real sample (2019). This script gathers, for each
undated accession, whatever date evidence exists so the tree can be re-dated
with those tips pinned instead of floating.

Three date fields per accession:
  collection_date  the /collection_date source qualifier (read from the local
                   GenBank flatfile first; this is the real sampling date)
  release_date     NCBI first-public date (esummary 'createdate')
  pub_year         year of the linked PubMed article, if any
  pubmed_id        the linked PubMed id, if any

A field is left EMPTY when the source carries nothing. Nothing is guessed.

Inputs
  data/processed/msv_metadata.csv        (rows with empty 'year' = the targets)
  data/raw/ncbi/msv_complete.gb          (local flatfile, holds collection_date)
Output
  data/raw/ncbi/undated_accessions_dates.csv

Uses only the Python standard library (urllib) so it runs in base env.
"""
import csv, json, os, re, sys, time, urllib.request, urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
META = ROOT / "data/processed/msv_metadata.csv"
GB   = ROOT / "data/raw/ncbi/msv_complete.gb"
OUT  = ROOT / "data/raw/ncbi/undated_accessions_dates.csv"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "msv_durability"
# NCBI etiquette: E-utilities wants a contact address with each request, so set
# NCBI_EMAIL to your own before running this script.
EMAIL = os.environ.get("NCBI_EMAIL", "")
if not EMAIL:
    raise SystemExit(
        "set NCBI_EMAIL to your own address before running this script; "
        "NCBI asks for a contact with each E-utilities request"
    )

def targets():
    with open(META) as fh:
        return [r["accession"] for r in csv.DictReader(fh) if not r["year"].strip()]

def collection_dates_from_gb(accs):
    """Map accession -> /collection_date string, read from the local flatfile.
    Matches on the VERSION/ACCESSION line so EF547063 etc. map to their block."""
    want = set(accs)
    found = {}
    cur, coll = None, None
    with open(GB) as fh:
        for line in fh:
            if line.startswith("VERSION"):
                # 'VERSION     KY304941.1' -> strip the .version
                cur = line.split()[1].split(".")[0]
                coll = None
            elif line.lstrip().startswith("/collection_date="):
                coll = line.split("=", 1)[1].strip().strip('"')
                if cur in want and cur not in found:
                    found[cur] = coll
            elif line.startswith("//"):
                cur, coll = None, None
    return found

def eutils_get(endpoint, params):
    params = {**params, "tool": TOOL, "email": EMAIL}
    url = f"{EUTILS}/{endpoint}?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read().decode()
        except Exception as e:
            if attempt == 3:
                print(f"  ! {endpoint} failed: {e}", file=sys.stderr)
                return None
            time.sleep(2 * (attempt + 1))

def chunked(seq, n):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]

def release_dates(accs):
    """esummary createdate per accession. Batched by accession id."""
    out = {}
    for batch in chunked(accs, 150):
        txt = eutils_get("esummary.fcgi",
                         {"db": "nuccore", "id": ",".join(batch), "retmode": "json"})
        time.sleep(0.4)
        if not txt:
            continue
        res = json.loads(txt).get("result", {})
        for uid in res.get("uids", []):
            rec = res[uid]
            cap = rec.get("accessionversion", rec.get("caption", "")).split(".")[0]
            cd = rec.get("createdate", "")           # 'YYYY/MM/DD'
            out[cap] = cd.split("/")[0] + "-" + cd.split("/")[1] + "-" + cd.split("/")[2] if cd else ""
    return out

def pubmed_links(accs):
    """elink nuccore->pubmed, then esummary pubmed for the article year."""
    pmid_of, year_of_pmid = {}, {}
    for acc in accs:
        txt = eutils_get("elink.fcgi",
                         {"dbfrom": "nuccore", "db": "pubmed", "id": acc,
                          "retmode": "json"})
        time.sleep(0.4)
        if not txt:
            continue
        try:
            data = json.loads(txt)
            linksets = data.get("linksets", [])
            pmids = []
            for ls in linksets:
                for db in ls.get("linksetdbs", []):
                    if db.get("linkname", "").endswith("pubmed"):
                        pmids += db.get("links", [])
            if pmids:
                pmid_of[acc] = pmids[0]        # primary linked article
        except Exception as e:
            print(f"  ! elink parse {acc}: {e}", file=sys.stderr)
    # resolve years for the distinct pmids
    pmids = sorted(set(pmid_of.values()))
    for batch in chunked(pmids, 150):
        txt = eutils_get("esummary.fcgi",
                         {"db": "pubmed", "id": ",".join(batch), "retmode": "json"})
        time.sleep(0.4)
        if not txt:
            continue
        res = json.loads(txt).get("result", {})
        for uid in res.get("uids", []):
            pd = res[uid].get("pubdate", "")      # 'YYYY ...'
            m = re.match(r"(\d{4})", pd)
            year_of_pmid[uid] = m.group(1) if m else ""
    return pmid_of, year_of_pmid

def main():
    accs = targets()
    print(f"undated target accessions: {len(accs)}")
    coll = collection_dates_from_gb(accs)
    print(f"collection_date found in local flatfile: {len(coll)}")
    rel = release_dates(accs)
    print(f"release_date resolved via esummary: {sum(1 for a in accs if rel.get(a))}")
    pmid_of, year_of_pmid = pubmed_links(accs)
    print(f"pubmed links found: {len(pmid_of)}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["accession", "collection_date", "release_date", "pub_year", "pubmed_id"])
        for a in accs:
            pmid = pmid_of.get(a, "")
            w.writerow([a, coll.get(a, ""), rel.get(a, ""),
                        year_of_pmid.get(pmid, "") if pmid else "", pmid])
    print(f"wrote {OUT}")

if __name__ == "__main__":
    main()
