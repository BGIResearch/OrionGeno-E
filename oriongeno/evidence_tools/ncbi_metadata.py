"""NCBI metadata requests and target selection shared by evidence searches."""

import json
import time
from http.client import HTTPException
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import HTTPRedirectHandler, Request, build_opener

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/"


class _MetadataRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, *args):
        # urllib can turn a redirected HEAD into a GET. Never request a FASTA body here.
        if req.get_method() == "HEAD":
            return None
        return super().redirect_request(req, *args)


_opener = build_opener(_MetadataRedirect())


def fetch(url, method="GET"):
    for attempt in range(3):
        try:
            with _opener.open(Request(url, method=method), timeout=45) as reply:
                if method == "HEAD":
                    size = reply.headers.get("Content-Length")
                    if not size or not size.isdecimal():
                        raise ValueError(f"Missing or invalid Content-Length for {url}")
                    return int(size)
                return reply.read()
        except (OSError, HTTPException) as exc:
            if attempt == 2 or (
                isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)
            ):
                raise
            time.sleep(2**attempt)


def reports(path, *, single_name=False, **params):
    params["page_size"] = 100
    seen = set()
    n = 0
    total = None
    while True:
        doc = json.loads(fetch(DATASETS + path + "?" + urlencode(params)))
        if (
            not isinstance(doc, dict)
            or "error" in doc
            or not isinstance(doc.get("reports", []), list)
            or ("reports" not in doc and doc and doc.get("total_count") != 0)
        ):
            raise ValueError(f"Invalid NCBI response for {path}")
        if "total_count" in doc:
            if not str(doc["total_count"]).isdecimal():
                raise ValueError(f"Invalid NCBI result count for {path}")
            if total is None:
                total = int(doc["total_count"])
            elif total != int(doc["total_count"]):
                raise ValueError(f"NCBI result count changed for {path}. Retry the search.")
        for row in doc.get("reports", []):
            n += 1
            yield row
        token = doc.get("next_page_token")
        if not token:
            # NCBI counts a single name query once even when it returns several taxa.
            if total is not None and n != total and not (single_name and total == 1 and n > 1):
                raise ValueError(f"Incomplete NCBI result for {path}. Retry the search.")
            return
        if not isinstance(token, str) or token in seen:
            raise ValueError("NCBI returned a repeated page token.")
        seen.add(token)
        params["page_token"] = token


def add_target_args(parser):
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--taxid", type=int, help="Exact NCBI taxonomy ID of the target organism.")
    target.add_argument("--species", help='Current scientific name, e.g. "Pleurodeles waltl".')


def _lookup_species(name):
    path = f"taxonomy/taxon/{quote(name, safe='')}/dataset_report"
    matches = {}
    for item in reports(path, single_name=True):
        if not isinstance(item, dict) or item.get("errors"):
            raise ValueError(
                f"NCBI could not resolve {name!r}. Check the scientific name or use --taxid."
            )
        try:
            tax = item["taxonomy"]
            taxid = tax["tax_id"]
            rank = tax["rank"]
            current = tax["current_scientific_name"]["name"]
        except (KeyError, TypeError) as exc:
            raise ValueError(f"Incomplete NCBI taxonomy response for {name!r}.") from exc
        if type(taxid) is not int or taxid <= 0 or not isinstance(current, str) or not current:
            raise ValueError(f"Invalid NCBI taxonomy response for {name!r}.")
        if rank == "SPECIES":
            matches[taxid] = (current, tax.get("group_name", ""))

    if not matches:
        raise ValueError(f"No NCBI species found for {name!r}. Use a species name or --taxid.")
    if len(matches) == 1:
        taxid, (current, _) = next(iter(matches.items()))
        if current.casefold() == name.casefold():
            return {"name": current, "taxid": taxid}

    choices = "\n".join(
        f"  --taxid {tid}  {label}  {group}".rstrip()
        for tid, (label, group) in sorted(matches.items())
    )
    raise ValueError(
        f"No unique exact species match for {name!r}. "
        f"Replace --species with one of the following options after review.\n{choices}"
    )


def resolve_taxid(args, cache):
    if args.taxid is not None:
        if args.taxid <= 0:
            raise ValueError("Use a positive NCBI TaxID.")
        return args.taxid

    name = " ".join(args.species.split())
    if not any(c.isalpha() for c in name) or "," in name or "/" in name:
        raise ValueError("Use one scientific name with --species or a number with --taxid.")
    match = cache.get("species-name:" + name.casefold(), lambda: _lookup_species(name))
    print(f"NCBI species: {match['name']} (TaxID {match['taxid']})")
    return match["taxid"]
