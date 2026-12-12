#!/usr/bin/env python3
"""Create a new Zenodo version of this repository's record and upload its files.

Uses only the Python standard library and Zenodo's deposit API
(https://developers.zenodo.org/). Each file given on the command line is
uploaded as a separate file, so the PDFs can be previewed on Zenodo.

Environment:
  ZENODO_TOKEN         personal access token (scopes deposit:write, deposit:actions)
  ZENODO_URL           https://zenodo.org (default) or https://sandbox.zenodo.org
  ZENODO_CONCEPT_DOI   concept DOI of the record; if empty, a new record is created
                       (used for sandbox tests)
  VERSION              release tag, e.g. v1.1.0
  REPO_URL             e.g. https://github.com/yindeng/prime-numbers-papers
  PUBLISH              "true" to publish; anything else leaves a draft to review
Usage: zenodo_release.py .zenodo.json FILE...
"""
import datetime
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

TOKEN = os.environ["ZENODO_TOKEN"]
BASE = os.environ.get("ZENODO_URL", "https://zenodo.org").rstrip("/") + "/api"


def call(method, url, body=None, raw=None):
    headers = {"Authorization": f"Bearer {TOKEN}", "Accept": "application/json"}
    data = None
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    elif raw is not None:
        data = raw
        headers["Content-Type"] = "application/octet-stream"
    req = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=300) as r:
            text = r.read().decode()
            status = r.status
    except urllib.error.HTTPError as e:
        text, status = e.read().decode(errors="replace"), e.code
    print(f"{method} {url.split('?')[0]} -> {status}")
    if status >= 400:
        raise RuntimeError(f"{method} {url} failed ({status}): {text[:2000]}")
    return json.loads(text) if text.strip() else {}


def latest_deposition_id(concept_doi):
    q = urllib.parse.urlencode({"q": f'conceptdoi:"{concept_doi}"', "sort": "mostrecent", "size": 1})
    hits = call("GET", f"{BASE}/records?{q}")["hits"]["hits"]
    if not hits:
        raise RuntimeError(f"no published record with concept DOI {concept_doi}")
    return hits[0]["id"]


def open_draft(concept_doi):
    if not concept_doi:
        return call("POST", f"{BASE}/deposit/depositions", body={})
    dep_id = latest_deposition_id(concept_doi)
    dep = call("GET", f"{BASE}/deposit/depositions/{dep_id}")
    concept_recid = str(dep.get("conceptrecid") or concept_doi.rsplit(".", 1)[-1])

    def is_draft_url(url):
        return bool(url) and url.rstrip("/").split("/")[-1] != str(dep_id)

    draft_url = None
    try:
        made = call("POST", dep["links"]["newversion"])
        draft_url = made.get("links", {}).get("latest_draft")
    except RuntimeError as e:
        print(f"new version not created ({e}); looking for an existing draft")
    if not is_draft_url(draft_url):
        draft_url = call("GET", f"{BASE}/deposit/depositions/{dep_id}")["links"].get("latest_draft")
    if not is_draft_url(draft_url):
        # A draft left by an earlier, interrupted run: find it among the user's drafts.
        for d in call("GET", f"{BASE}/deposit/depositions?status=draft&size=100"):
            if str(d.get("conceptrecid")) == concept_recid:
                draft_url = d["links"]["self"]
                break
    if not is_draft_url(draft_url):
        raise RuntimeError("could not open a draft for the new version")
    return call("GET", draft_url)


def main():
    meta_path, files = sys.argv[1], sys.argv[2:]
    version = os.environ["VERSION"]
    repo_url = os.environ["REPO_URL"].rstrip("/")
    publish = os.environ.get("PUBLISH", "").lower() == "true"
    with open(meta_path, encoding="utf-8") as f:
        meta = json.load(f)
    meta["version"] = version
    meta["publication_date"] = datetime.date.today().isoformat()
    rel = [r for r in meta.get("related_identifiers", []) if "github.com" not in r.get("identifier", "")]
    rel.append({"identifier": f"{repo_url}/tree/{version}", "relation": "isSupplementTo", "scheme": "url"})
    meta["related_identifiers"] = rel

    draft = open_draft(os.environ.get("ZENODO_CONCEPT_DOI", "").strip())
    draft_url = draft["links"]["self"]
    for f in draft.get("files", []):  # files carried over from the previous version
        call("DELETE", f["links"]["self"])
    call("PUT", draft_url, body={"metadata": meta})
    bucket = draft["links"]["bucket"]
    for path in files:
        name = os.path.basename(path)
        with open(path, "rb") as fh:
            call("PUT", f"{bucket}/{urllib.parse.quote(name)}", raw=fh.read())
    if publish:
        done = call("POST", draft["links"]["publish"])
        print(f"Published: {done.get('doi_url') or done.get('links', {}).get('html')}")
    else:
        print(f"Draft ready for review (not published): {draft['links'].get('html')}")


if __name__ == "__main__":
    main()
