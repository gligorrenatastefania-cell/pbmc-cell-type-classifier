"""List human blood series in GEO that mention surface proteins and TCR or BCR sequencing. Usage: python scripts/receptors/search_geo.py > list.tsv"""
import json
import time
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PROTEIN = '("CITE-seq" OR "CITEseq" OR "TotalSeq" OR "antibody-derived tag" OR "antibody derived tags" OR "surface protein" OR "feature barcoding" OR "feature barcode" OR ADT)'
RECEPTOR = ('("V(D)J" OR VDJ OR "TCR-seq" OR scTCR OR "BCR-seq" OR scBCR OR "TCR sequencing" OR "BCR sequencing" OR "T cell receptor" OR "B cell receptor" '
            'OR "immune repertoire" OR "Immune profiling" OR TCR OR BCR)')
BLOOD = '(PBMC OR PBMCs OR "peripheral blood" OR blood)'


def get(url):
    for _ in range(5):
        try:
            return json.load(urllib.request.urlopen(BASE + url, timeout=60))
        except OSError:
            time.sleep(2)
    raise SystemExit("NCBI did not answer")


query = f'{PROTEIN} AND {RECEPTOR} AND {BLOOD} AND "Homo sapiens"[orgn] AND gse[ETYP]'
ids = get("esearch.fcgi?db=gds&retmax=1000&retmode=json&term=" + urllib.parse.quote(query))["esearchresult"]["idlist"]
for i in range(0, len(ids), 200):
    page = get("esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[i:i + 200]))["result"]
    for k in page["uids"]:
        print(page[k]["accession"], page[k]["n_samples"], page[k]["pdat"], page[k]["title"], sep="\t")
