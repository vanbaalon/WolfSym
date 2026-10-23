#!/usr/bin/env python3
"""Archive small, unevaluated arXiv hep-th notebook attachments; stdlib only.

Requests are serial and spaced >=3.1 seconds apart. No Wolfram parser, kernel,
notebook conversion, or source-archive extraction is involved.
"""
from __future__ import annotations

import argparse
import hashlib
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import time
from urllib.error import HTTPError, URLError
from urllib.parse import unquote, urlencode, urljoin, urlsplit
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


VERSION = "arxiv-notebook-archive/1"
QUERY = "cat:hep-th AND (all:notebook OR all:notebooks)"
NS = {"a": "http://www.w3.org/2005/Atom", "x": "http://arxiv.org/schemas/atom"}
MAX_BYTES = 5 * 1024 * 1024
AGENT = "WolfSymbResearchCorpus/0.1 (serial local archival collection; no evaluation)"


def now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def digest(data):
    return hashlib.sha256(data).hexdigest()


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    temporary.write_bytes(data)
    os.replace(temporary, path)


def save_json(path, value):
    atomic(path, (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode())


def paper_directory(arxiv_id):
    if not re.fullmatch(r"(?:\d{4}\.\d{4,5}|hep-th/\d{7})", arxiv_id):
        raise ValueError(f"Unsupported arXiv ID: {arxiv_id!r}")
    return arxiv_id.replace("/", "_")


def parse_feed(data):
    result = []
    for entry in ET.fromstring(data).findall("a:entry", NS):
        versioned = entry.findtext("a:id", namespaces=NS).split("/abs/")[-1]
        match = re.fullmatch(r"((?:\d{4}\.\d{4,5}|hep-th/\d{7}))(v\d+)", versioned)
        if not match:
            continue
        categories = [e.attrib["term"] for e in entry.findall("a:category", NS)]
        if "hep-th" not in categories:
            continue
        primary = entry.find("x:primary_category", NS)
        result.append({
            "arxiv_id": match[1], "version": match[2], "versioned_id": versioned,
            "title": " ".join(entry.findtext("a:title", "", NS).split()),
            "authors": [e.findtext("a:name", "", NS) for e in entry.findall("a:author", NS)],
            "categories": categories,
            "primary_category": primary.attrib.get("term") if primary is not None else None,
            "published": entry.findtext("a:published", "", NS),
            "updated": entry.findtext("a:updated", "", NS),
            "comment": " ".join(entry.findtext("x:comment", "", NS).split()),
            "abstract_url": "https://arxiv.org/abs/" + versioned,
        })
    return result


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href")
            if href:
                self.hrefs.append(href)


def attachment_links(html, paper):
    parser = Links()
    parser.feed(html)
    versioned = paper["versioned_id"]
    accepted, licenses = set(), set()
    for href in parser.hrefs:
        url = urljoin(paper["abstract_url"], href)
        parts = urlsplit(url)
        if parts.hostname in ("creativecommons.org", "arxiv.org") and (
            "creativecommons.org" in url or "/licenses/" in parts.path
        ):
            licenses.add(url)
        if parts.hostname != "arxiv.org" or parts.scheme != "https" or parts.query or parts.fragment:
            continue
        if not parts.path.lower().endswith(".nb"):
            continue
        # Require an attachment to this exact version, never an arbitrary link.
        prefix = "/src/" + versioned + "/anc/"
        if not parts.path.startswith(prefix):
            continue
        relative = unquote(parts.path[len(prefix):])
        if not relative or any(p in ("", ".", "..") for p in relative.split("/")):
            continue
        accepted.add(url)
    return sorted(accepted), sorted(licenses)


def looks_like_notebook(data):
    # This is a file-format sanity check, not syntax validation or a safety claim.
    if not data or b"\x00" in data[:4096]:
        return False
    head = data[:4096].lstrip(b"\xef\xbb\xbf \t\r\n")
    if head.lower().startswith((b"<!doctype html", b"<html", b"<?xml")):
        return False
    return bool(re.search(rb"\bNotebook\s*\[", data)) and (
        b"Wolfram Notebook File" in head
        or b"application/vnd.wolfram.mathematica" in head
        or head.startswith((b"Notebook[", b"(*"))
    )


class Rejected(Exception):
    pass


class Client:
    def __init__(self, deadline):
        self.previous = 0.0
        self.deadline = deadline

    def get(self, url, limit):
        for attempt in range(3):
            delay = max(0, 3.1 - (time.monotonic() - self.previous))
            if time.monotonic() + delay + 45 > self.deadline:
                raise TimeoutError("Resumable job time limit reached")
            time.sleep(delay)
            self.previous = time.monotonic()
            try:
                with urlopen(Request(url, headers={"User-Agent": AGENT}), timeout=40) as response:
                    final = response.geturl()
                    if urlsplit(final).hostname not in ("arxiv.org", "export.arxiv.org"):
                        raise Rejected("Unexpected redirect outside arXiv: " + final)
                    length = response.headers.get("Content-Length")
                    if length and int(length) > limit:
                        raise Rejected(f"Content-Length {length} exceeds {limit} bytes")
                    data = response.read(limit + 1)
                    if len(data) > limit:
                        raise Rejected(f"Stream exceeds {limit} bytes")
                    return data, {
                        "requested_url": url, "final_url": final, "retrieved_utc": now(),
                        "content_type": response.headers.get("Content-Type"),
                        "content_length": length, "etag": response.headers.get("ETag"),
                        "last_modified": response.headers.get("Last-Modified"),
                        "bytes": len(data), "sha256": digest(data),
                    }
            except HTTPError as error:
                if error.code in (403, 429):
                    # Stop rather than switch hosts or keep hitting a blocked service.
                    raise RuntimeError(f"arXiv returned {error.code}; stopped for resumable retry") from error
                if error.code in (404, 410):
                    raise Rejected(f"HTTP {error.code}") from error
                if error.code not in (500, 502, 503, 504) or attempt == 2:
                    raise
            except (URLError, TimeoutError, ConnectionError):
                if attempt == 2:
                    raise
            time.sleep(5 * (attempt + 1))


def verify(root, manifest):
    errors, seen = [], set()
    records = manifest.get("notebooks", [])
    for item in records:
        path = root / item["path"]
        if not path.resolve().is_relative_to(root.resolve()):
            errors.append(f"Path escapes root: {path}")
            continue
        try:
            raw = path.read_bytes()
        except OSError as error:
            errors.append(str(error))
            continue
        sha = digest(raw)
        if len(raw) != item["bytes"] or sha != item["sha256"]:
            errors.append(f"Size/hash mismatch: {item['path']}")
        if len(raw) > manifest["max_notebook_bytes"] or not looks_like_notebook(raw):
            errors.append(f"Invalid or oversize notebook: {item['path']}")
        if sha in seen:
            errors.append(f"Duplicate notebook: {item['path']}")
        seen.add(sha)
        if "hep-th" not in item["paper"]["categories"]:
            errors.append(f"Missing hep-th category: {item['path']}")
        expected = paper_directory(item["paper"]["arxiv_id"])
        if Path(item["path"]).parts[0] != expected:
            errors.append(f"ID directory mismatch: {item['path']}")
    actual = {str(p.relative_to(root)) for p in root.rglob("*.nb")}
    recorded = {r["path"] for r in records}
    if actual != recorded:
        errors.append(f"Untracked or missing .nb files: {sorted(actual ^ recorded)}")
    return {"checked_utc": now(), "valid": not errors, "errors": errors,
            "notebooks": len(records), "papers": len({r['paper']['arxiv_id'] for r in records}),
            "total_bytes": sum(r["bytes"] for r in records),
            "largest_bytes": max((r["bytes"] for r in records), default=0),
            "target_reached": len(records) == manifest["target_notebooks"]}


def write_index(root, manifest):
    records = sorted(manifest["notebooks"], key=lambda r: (r["paper"]["arxiv_id"], r["path"]))
    rows = ["# arXiv hep-th notebook archive", "",
            "Original notebook bytes, downloaded without opening or evaluating them.",
            "Archival/evaluation-only collection; no training admission. Syntax, mathematics,",
            "code safety and attachment reuse licenses have not been reviewed.", "",
            f"{len(records)} notebooks from {len({r['paper']['arxiv_id'] for r in records})} papers; "
            f"{sum(r['bytes'] for r in records) / 1024**2:.2f} MiB total. Per-file cap: 5 MiB.", "",
            "| arXiv ID | Notebook | KiB | Title |", "|---|---|---:|---|"]
    for r in records:
        p = r["paper"]
        title = p["title"].replace("|", "\\|").replace("\n", " ")
        rows.append(f"| [{p['arxiv_id']}{p['version']}]({p['abstract_url']}) | "
                    f"[{Path(r['path']).name}](<{r['path']}>) | {r['bytes']/1024:.1f} | {title} |")
    atomic(root / "INDEX.md", ("\n".join(rows) + "\n").encode())


def collect(root, target=100, max_papers=400, seconds=3500):
    root.mkdir(parents=True, exist_ok=True)
    manifest_path = root / "manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        if manifest["format"] != VERSION or manifest["target_notebooks"] != target:
            raise ValueError("Existing archive configuration differs")
        check = verify(root, manifest)
        if not check["valid"]:
            raise ValueError("Archive integrity failed: " + repr(check["errors"]))
    else:
        manifest = {"format": VERSION, "created_utc": now(), "query": QUERY,
                    "target_notebooks": target, "max_notebook_bytes": MAX_BYTES,
                    "max_notebooks_per_paper": 2, "max_total_notebook_bytes": target * MAX_BYTES,
                    "usage": "archival/evaluation-only; unevaluated; not admitted to training",
                    "notebooks": [], "papers": {}, "rejections": [], "discovery": []}
    client = Client(time.monotonic() + seconds)
    known_hashes = {r["sha256"] for r in manifest["notebooks"]}

    def checkpoint():
        manifest["updated_utc"] = now()
        manifest["collector_sha256"] = digest(Path(__file__).read_bytes())
        save_json(manifest_path, manifest)
        write_index(root, manifest)

    try:
        for start in range(0, max_papers, 200):
            if len(manifest["notebooks"]) >= target:
                break
            url = "https://export.arxiv.org/api/query?" + urlencode({
                "search_query": QUERY, "start": start, "max_results": min(200, max_papers-start),
                "sortBy": "submittedDate", "sortOrder": "descending"})
            feed_path = root / "_metadata" / f"discovery-{start}.atom"
            if feed_path.exists():
                raw = feed_path.read_bytes()
            else:
                raw, receipt = client.get(url, 4 * 1024 * 1024)
                # Parse before treating an HTTP-200 body as a discovery feed.
                parse_feed(raw)
                atomic(feed_path, raw)
                manifest["discovery"].append(receipt | {"path": str(feed_path.relative_to(root))})
                checkpoint()
            papers = parse_feed(raw)
            # Prefer primary hep-th while retaining eligible cross-listed papers.
            papers.sort(key=lambda p: p["primary_category"] != "hep-th")
            for paper in papers:
                if len(manifest["notebooks"]) >= target:
                    break
                versioned = paper["versioned_id"]
                previous = manifest["papers"].get(versioned)
                if previous and previous.get("complete"):
                    continue
                directory = paper_directory(paper["arxiv_id"])
                page = root / "_metadata" / f"{directory}{paper['version']}.html"
                state = manifest["papers"].setdefault(versioned, {"paper": paper})
                try:
                    if page.exists():
                        html = page.read_text()
                    else:
                        raw, receipt = client.get(paper["abstract_url"], 2 * 1024 * 1024)
                        html = raw.decode("utf-8")
                        atomic(page, raw)
                        state["page_receipt"] = receipt | {"path": str(page.relative_to(root))}
                    urls, licenses = attachment_links(html, paper)
                    state["attachments"] = urls
                    state["paper_license_links"] = licenses
                    already = sum(r["paper"]["arxiv_id"] == paper["arxiv_id"] for r in manifest["notebooks"])
                    attempted = state.setdefault("attempted_urls", [])
                    for attachment in urls:
                        if already >= 2 or len(manifest["notebooks"]) >= target:
                            break
                        if attachment in attempted:
                            continue
                        try:
                            raw, receipt = client.get(attachment, MAX_BYTES)
                            if not looks_like_notebook(raw):
                                raise Rejected("Body does not resemble a textual Mathematica Notebook expression")
                            sha = digest(raw)
                            if sha in known_hashes:
                                raise Rejected("Exact-byte duplicate of an archived notebook")
                            original = unquote(urlsplit(attachment).path.rsplit("/", 1)[-1])
                            filename = re.sub(r"[^A-Za-z0-9_.-]", "_", original)
                            if not filename.lower().endswith(".nb"):
                                raise Rejected("Invalid notebook filename")
                            path = root / directory / filename
                            if path.exists():
                                path = path.with_name(path.stem + "-" + sha[:12] + ".nb")
                            atomic(path, raw)
                            manifest["notebooks"].append(receipt | {
                                "path": str(path.relative_to(root)), "original_filename": original,
                                "paper": paper, "paper_license_links": licenses,
                                "notebook_license_status": "not independently reviewed",
                                "evaluated": False, "training_admitted": False,
                            })
                            known_hashes.add(sha)
                            already += 1
                            print(f"ACCEPT {len(manifest['notebooks'])}/{target} {path.relative_to(root)} {len(raw)} bytes", flush=True)
                        except Rejected as error:
                            manifest["rejections"].append({"paper": versioned, "url": attachment,
                                                            "reason": str(error), "at_utc": now()})
                            print(f"SKIP {versioned}: {error}", flush=True)
                        attempted.append(attachment)
                        checkpoint()
                    state["complete"] = True
                    if not urls:
                        print(f"NO-NB {versioned}", flush=True)
                except Rejected as error:
                    state["complete"] = True
                    state["rejection"] = str(error)
                    print(f"SKIP-PAPER {versioned}: {error}", flush=True)
                checkpoint()
            if len(papers) < min(200, max_papers-start):
                break
    finally:
        checkpoint()
        report = verify(root, manifest)
        save_json(root / "verification.json", report)
        print(json.dumps(report, indent=2), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--target", type=int, default=100)
    parser.add_argument("--max-papers", type=int, default=400)
    parser.add_argument("--seconds", type=int, default=3500)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.target <= 1000 or not 60 <= args.seconds <= 3600:
        parser.error("target must be 1..1000; seconds must be 60..3600")
    if args.verify:
        result = verify(args.output, json.loads((args.output / "manifest.json").read_text()))
        save_json(args.output / "verification.json", result)
        print(json.dumps(result, indent=2))
    else:
        result = collect(args.output, args.target, args.max_papers, args.seconds)
    raise SystemExit(0 if result["valid"] and result["target_reached"] else 1)


if __name__ == "__main__":
    main()
