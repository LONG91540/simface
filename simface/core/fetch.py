# -*- coding: utf-8 -*-
"""Fetch ortholog sequences from UniProt (no extra dependency)."""
import json
import urllib.parse
import urllib.request

BASE = "https://rest.uniprot.org/uniprotkb/search"


def _get(query, fields="accession,id,protein_name,gene_names,sequence", size=1):
    params = {"query": query, "fields": fields, "format": "tsv", "size": str(size)}
    url = BASE + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "simface/1.0"})
    with urllib.request.urlopen(req, timeout=30) as fh:
        text = fh.read().decode("utf-8")
    lines = [l for l in text.strip().splitlines() if l]
    if len(lines) < 2:
        return []
    head = lines[0].split("\t")
    out = []
    for line in lines[1:]:
        vals = line.split("\t")
        out.append(dict(zip(head, vals)))
    return out


def gene_of(accession):
    rows = _get("accession:%s" % accession)
    if not rows:
        raise RuntimeError("UniProt 查不到 %s" % accession)
    genes = rows[0].get("Gene Names", "") or ""
    sym = genes.split()[0] if genes else ""
    return rows[0].get("Sequence", ""), sym


def fetch_by_taxid(symbol, taxid, reviewed_only=True):
    """Find the sequence of `symbol` in `taxid`."""
    q = "gene_exact:%s AND organism_id:%d" % (symbol, int(taxid))
    if reviewed_only:
        rows = _get(q + " AND reviewed:true")
        if not rows:
            rows = _get(q)
    else:
        rows = _get(q)
    if not rows:
        return None, None
    return rows[0].get("Sequence", ""), rows[0].get("Entry", "")


def build_orthologs(accession, taxids, reviewed_only=True, verbose=True):
    """Return {species_key: {"sequence": ..., "taxid": ..., "accession": ...}}."""
    human_seq, symbol = gene_of(accession)
    out = {"human": {"sequence": human_seq, "taxid": 9606, "accession": accession}}
    if not symbol:
        raise RuntimeError("拿不到基因名，无法按物种检索；请手动提供序列")
    for name, taxid in taxids:
        seq, acc = fetch_by_taxid(symbol, taxid, reviewed_only)
        if seq:
            out[name] = {"sequence": seq, "taxid": taxid, "accession": acc}
            if verbose:
                print("  取到 %-10s taxid=%-6d %s（%d aa）"
                      % (name, taxid, acc, len(seq)))
        elif verbose:
            print("  未取到 %-10s taxid=%d，请手动补充" % (name, taxid))
    return out, symbol


COMMON_TAXIDS = {
    "rhesus": 9544, "marmoset": 9483, "cyno": 9541, "mouse": 10090,
    "rat": 10116, "rabbit": 9986, "dog": 9615, "pig": 9823,
    "bovine": 9913, "horse": 9796, "cat": 9685, "sheep": 9940,
    "hamster": 10036, "guineapig": 10141, "ferret": 9669, "zebrafish": 7955,
}
