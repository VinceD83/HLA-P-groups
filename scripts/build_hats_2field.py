import gzip
import io
import json
import os
import re
import urllib.request
from datetime import datetime, timezone

IMGTHLA_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"
PRE2026_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/pre2026/"
SEROTYPE_GRAPHQL_URL = "https://www.serotype.org/api/graphql"
SEROTYPE_DOCS_URL = "https://www.serotype.org/api_docs"

TARGET_LOCI = {"A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"}


def fetch_bytes(url: str, timeout: int = 35, extra_headers: dict | None = None) -> bytes:
    headers = {"User-Agent": "hla-hats-sync-action"}
    if extra_headers:
        headers.update(extra_headers)
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def fetch_text(url: str, timeout: int = 35, extra_headers: dict | None = None) -> str:
    return fetch_bytes(url, timeout=timeout, extra_headers=extra_headers).decode("utf-8", errors="replace")


def normalize_locus(raw: str) -> str:
    return raw.replace("*", "").strip().upper()


def to_two_field(allele: str) -> str:
    parts = allele.strip().split(":")
    return f"{parts[0]}:{parts[1]}" if len(parts) >= 2 else parts[0]


def parse_version(text: str) -> str:
    for line in text.splitlines():
        if line.lower().startswith("# version:"):
            return line.split(":", 1)[1].strip()
    return "Latest"


def clean_token(val: str) -> str:
    v = (val or "").strip()
    if not v or v.lower() in {"-", "—", "0", "?", "na", "n/a", "none", "null"}:
        return ""
    return v


def format_ser(locus: str, val: str) -> str:
    v = clean_token(val)
    if not v:
        return ""
    if v.lower() == "blank":
        return "Blank"
    prefix = (
        "DR" if locus.startswith("DRB")
        else "DQ" if locus.startswith("DQB")
        else "DP" if locus.startswith("DPB")
        else "Cw" if locus == "C"
        else locus
    )
    if v.upper().startswith(prefix.upper()) or v.upper().startswith(locus.upper()):
        return v
    return f"{prefix}{v}"


def canonical_antigen_set(locus: str, raw_text: str) -> set[str]:
    out = set()
    for tok in re.split(r"[,;/\s]+", raw_text or ""):
        fmt = format_ser(locus, tok)
        if not fmt:
            continue
        bare = re.sub(r"^(DR|DQ|DP|Cw|A|B|C)", "", fmt, flags=re.I).strip().lower()
        if bare:
            out.add(bare)
    return out


def parse_rel_ser_ser(text: str) -> tuple[dict, dict, dict]:
    split_to_broad = {}
    assoc_to_parent = {}
    broad_to_splits = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split(";")
        if len(parts) < 2:
            continue
        locus = normalize_locus(parts[0])
        broad = clean_token(parts[1])
        splits = [clean_token(s) for s in (parts[2].split("/") if len(parts) > 2 else [])]
        splits = [s for s in splits if s]
        assocs = [clean_token(a) for a in (parts[3].split("/") if len(parts) > 3 else [])]
        assocs = [a for a in assocs if a]
        if broad:
            broad_to_splits.setdefault(f"{locus}:{broad}", []).extend(splits)
        for sp in splits:
            split_to_broad[f"{locus}:{sp}"] = broad
        for a in assocs:
            assoc_to_parent[f"{locus}:{a}"] = broad
    return split_to_broad, assoc_to_parent, broad_to_splits


def fetch_serotype_bulk_url(api_key: str) -> tuple[dict, str]:
    """
    Se SEROTYPE_BULK_URL (es. URL bulk .json.gz / .csv.gz / .tsv.gz da serotype.org)
    è configurato nei Secret di GitHub Actions, scarica e normalizza i dati HATS completi.
    """
    bulk_url = os.environ.get("SEROTYPE_BULK_URL", "").strip()
    if not bulk_url:
        return {}, ""
    headers = {"x-api-key": api_key} if api_key else {}
    raw = fetch_bytes(bulk_url, timeout=60, extra_headers=headers)
    if bulk_url.endswith(".gz") or raw[:2] == b"\x1f\x8b":
        raw = gzip.GzipFile(fileobj=io.BytesIO(raw)).read()
    text = raw.decode("utf-8", errors="replace")

    out = {}
    stripped = text.lstrip()
    if stripped.startswith("{") or stripped.startswith("["):
        payload = json.loads(stripped)
        rows = payload if isinstance(payload, list) else (payload.get("data") or payload.get("alleles") or [])
        for row in rows:
            allele_raw = re.sub(r"^HLA-", "", str(row.get("allele") or row.get("name") or "")).strip()
            if "*" not in allele_raw:
                continue
            locus, rest = allele_raw.split("*", 1)
            locus = normalize_locus(locus)
            if locus not in TARGET_LOCI:
                continue
            key = f"{locus}*{to_two_field(rest)}"
            out[key] = {
                "qualifier": clean_token(str(row.get("qualifier") or row.get("hats_level") or "")),
                "associated": clean_token(str(row.get("hats_associated") or row.get("hatsAssociated") or "")),
                "split": clean_token(str(row.get("hats_split") or row.get("hatsSplit") or "")),
                "broad": clean_token(str(row.get("hats_broad") or row.get("hatsBroad") or "")),
                "who": clean_token(str(row.get("who") or row.get("who_status") or "")),
            }
        return out, "serotype.org bulk JSON"

    lines = [l for l in text.splitlines() if l.strip()]
    if len(lines) >= 2:
        delim = "\t" if "\t" in lines[0] else (";" if ";" in lines[0] else ",")
        headers_row = [h.strip().strip('"').lower() for h in lines[0].split(delim)]
        idx_all = next((i for i, h in enumerate(headers_row) if "allele" in h), -1)
        if idx_all >= 0:
            idx_q = next((i for i, h in enumerate(headers_row) if "qual" in h or "level" in h), -1)
            idx_a = next((i for i, h in enumerate(headers_row) if "assoc" in h), -1)
            idx_s = next((i for i, h in enumerate(headers_row) if "split" in h), -1)
            idx_b = next((i for i, h in enumerate(headers_row) if "broad" in h), -1)
            idx_w = next((i for i, h in enumerate(headers_row) if h == "who" or "who" in h), -1)
            for line in lines[1:]:
                cols = [c.strip().strip('"') for c in line.split(delim)]
                if idx_all >= len(cols) or "*" not in cols[idx_all]:
                    continue
                locus, rest = re.sub(r"^HLA-", "", cols[idx_all]).split("*", 1)
                locus = normalize_locus(locus)
                if locus not in TARGET_LOCI:
                    continue
                key = f"{locus}*{to_two_field(rest)}"
                out[key] = {
                    "qualifier": clean_token(cols[idx_q]) if 0 <= idx_q < len(cols) else "",
                    "associated": clean_token(cols[idx_a]) if 0 <= idx_a < len(cols) else "",
                    "split": clean_token(cols[idx_s]) if 0 <= idx_s < len(cols) else "",
                    "broad": clean_token(cols[idx_b]) if 0 <= idx_b < len(cols) else "",
                    "who": clean_token(cols[idx_w]) if 0 <= idx_w < len(cols) else "",
                }
            return out, "serotype.org bulk table"
    return {}, ""


def fetch_serotype_org_api(api_key: str) -> tuple[dict, str]:
    """
    Opzionale: se SEROTYPE_API_KEY è configurato nei Secret di GitHub Actions,
    tenta la query GraphQL di serotype.org.
    """
    if not api_key:
        return {}, ""
    query = {
        "query": """
        query TwoFieldAlleles($loci: [String!]) {
          alleles(loci: $loci, resolution: "two_field") {
            allele
            qualifier
            hats_associated
            hats_split
            hats_broad
            who
          }
        }
        """,
        "variables": {"loci": sorted(TARGET_LOCI)},
    }
    body = json.dumps(query).encode("utf-8")
    req = urllib.request.Request(
        SEROTYPE_GRAPHQL_URL,
        data=body,
        headers={
            "Content-Type": "application/json",
            "x-api-key": api_key,
            "User-Agent": "hla-hats-sync-action",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            payload = json.loads(resp.read().decode("utf-8", errors="replace"))
        if payload.get("errors"):
            print(f"Avviso serotype.org GraphQL errors: {payload['errors']}")
            return {}, ""
        items = (payload.get("data") or {}).get("alleles") or []
        out = {}
        for row in items:
            raw_allele = re.sub(r"^HLA-", "", (row.get("allele") or "")).strip()
            if "*" not in raw_allele:
                continue
            locus, rest = raw_allele.split("*", 1)
            locus = normalize_locus(locus)
            if locus not in TARGET_LOCI:
                continue
            key = f"{locus}*{to_two_field(rest)}"
            out[key] = {
                "qualifier": clean_token(row.get("qualifier")),
                "associated": clean_token(row.get("hats_associated")),
                "split": clean_token(row.get("hats_split")),
                "broad": clean_token(row.get("hats_broad")),
                "who": clean_token(row.get("who")),
            }
        return out, "serotype.org GraphQL API"
    except Exception as exc:
        print(f"Avviso serotype.org API: {exc}")
        return {}, ""


def parse_rel_dna_ser_wmda(text: str, split_to_broad: dict, assoc_to_parent: dict) -> dict:
    result = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split(";")]
        if len(parts) < 6:
            continue
        locus = normalize_locus(parts[0])
        if locus not in TARGET_LOCI:
            continue
        key = f"{locus}*{to_two_field(parts[1])}"

        unamb = clean_token(parts[2])
        poss = clean_token(parts[3])
        assumed = clean_token(parts[4])
        expert = clean_token(parts[5])
        hats_raw = clean_token(parts[6]) if len(parts) > 6 else ""
        qual_raw = clean_token(parts[7]) if len(parts) > 7 else ""

        if qual_raw:
            qualifier = qual_raw
        elif hats_raw:
            qualifier = "Full" if unamb else "HATS"
        elif unamb:
            qualifier = "Full"
        elif expert:
            qualifier = "Expert"
        elif assumed:
            qualifier = "Assumed"
        elif poss:
            qualifier = "Possible"
        else:
            qualifier = ""

        source_field = hats_raw or unamb or expert or assumed or poss
        tokens = []
        for tok in re.split(r"[/,\s]+", source_field):
            fmt = format_ser(locus, tok)
            if fmt and fmt not in tokens:
                tokens.append(fmt)

        broads, splits, assocs = [], [], []
        for tok in tokens:
            raw_tok = re.sub(r"^(DR|DQ|DP|Cw|A|B|C)", "", tok, count=1)
            if f"{locus}:{raw_tok}" in split_to_broad or f"{locus}:{tok}" in split_to_broad:
                if tok not in splits:
                    splits.append(tok)
                b_raw = split_to_broad.get(f"{locus}:{raw_tok}") or split_to_broad.get(f"{locus}:{tok}") or ""
                b_fmt = format_ser(locus, b_raw)
                if b_fmt and b_fmt not in broads:
                    broads.append(b_fmt)
            elif f"{locus}:{raw_tok}" in assoc_to_parent or f"{locus}:{tok}" in assoc_to_parent:
                if tok not in assocs:
                    assocs.append(tok)
            else:
                if tok not in broads:
                    broads.append(tok)

        who_raw = unamb or expert or assumed or poss
        who_tokens = []
        for tok in re.split(r"[/,\s]+", who_raw):
            fmt = format_ser(locus, tok)
            if fmt and fmt not in who_tokens:
                who_tokens.append(fmt)

        result[key] = {
            "locus": locus,
            "qualifier": qualifier,
            "associated": ", ".join(assocs),
            "split": ", ".join(splits),
            "broad": ", ".join(broads),
            "who": ", ".join(who_tokens),
        }
    return result


def parse_who_pre2026(text: str) -> dict:
    who_map = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split(";")]
        if len(parts) < 6:
            continue
        locus = normalize_locus(parts[0])
        if locus not in TARGET_LOCI:
            continue
        key = f"{locus}*{to_two_field(parts[1])}"
        raw = clean_token(parts[2]) or clean_token(parts[5]) or clean_token(parts[4]) or clean_token(parts[3])
        tokens = [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw)]
        tokens = [t for t in tokens if t]
        if tokens:
            who_map[key] = ", ".join(dict.fromkeys(tokens))
    return who_map


def main() -> None:
    api_key = os.environ.get("SEROTYPE_API_KEY", "").strip()

    p_text = fetch_text(IMGTHLA_BASE + "hla_nom_p.txt")
    ser_ser_text = fetch_text(IMGTHLA_BASE + "rel_ser_ser.txt")
    dna_ser_text = fetch_text(IMGTHLA_BASE + "rel_dna_ser.txt")

    split_to_broad, assoc_to_parent, _ = parse_rel_ser_ser(ser_ser_text)
    latest_map = parse_rel_dna_ser_wmda(dna_ser_text, split_to_broad, assoc_to_parent)

    who_pre_map = {}
    try:
        pre_text = fetch_text(PRE2026_BASE + "rel_dna_ser.txt")
        who_pre_map = parse_who_pre2026(pre_text)
    except Exception:
        who_pre_map = {}

    serotype_map, serotype_source = fetch_serotype_bulk_url(api_key)
    if not serotype_map:
        serotype_map, serotype_source = fetch_serotype_org_api(api_key)

    imgt_version = parse_version(p_text) or parse_version(dna_ser_text)
    all_keys = sorted(set(latest_map.keys()) | set(serotype_map.keys()))
    alleles_out = {}

    for key in all_keys:
        base = latest_map.get(key, {})
        ext = serotype_map.get(key, {})
        locus = base.get("locus") or key.split("*", 1)[0]

        qualifier = ext.get("qualifier") or base.get("qualifier", "")
        associated = ext.get("associated") or base.get("associated", "")
        split = ext.get("split") or base.get("split", "")
        broad = ext.get("broad") or base.get("broad", "")

        # Usa solo WHO esplicito da serotype.org (se attivo) o pre2026; non inventa differenze quando WHO è vuoto
        who_val = ext.get("who") if "who" in ext else (who_pre_map.get(key) or "")

        hats_set = canonical_antigen_set(locus, " ".join([associated, split, broad]))
        who_set = canonical_antigen_set(locus, who_val)

        diff_who = ""
        if who_val and who_set and hats_set and who_set != hats_set and not who_set.issubset(hats_set):
            diff_who = who_val

        alleles_out[key] = {
            "qualifier": qualifier,
            "associated": associated,
            "split": split,
            "broad": broad,
            "who": who_val,
            "diff_with_who": diff_who,
        }

    p_groups = []
    for line in p_text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split(";")
        if len(parts) < 3:
            continue
        locus = normalize_locus(parts[0])
        pcode = parts[2].strip()
        if locus not in TARGET_LOCI or not pcode:
            continue
        alleles_2f = sorted({to_two_field(a) for a in parts[1].split("/") if a.strip()})
        p_groups.append({
            "locus": locus,
            "pgroup": f"{locus}*{pcode}",
            "alleles": [f"*{a}" for a in alleles_2f],
        })

    output = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "source": "IPD-IMGT/HLA (ANHIG/IMGTHLA Latest + pre2026)" + (f" + {serotype_source}" if serotype_source else " [WMDA derived — HATS Associated/Split require serotype.org API/bulk]"),
        "imgt_version": imgt_version,
        "serotype_api_docs": SEROTYPE_DOCS_URL,
        "serotype_source_active": bool(serotype_map),
        "p_groups": p_groups,
        "alleles": alleles_out,
    }

    os.makedirs("data", exist_ok=True)
    with open("data/hats_2field.json", "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, separators=(",", ":"))

    print(f"Salvato data/hats_2field.json | IMGT v{imgt_version} | serotype_active={bool(serotype_map)} | P-groups={len(p_groups)}")


if __name__ == "__main__":
    main()
