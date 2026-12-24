import json
import os
import re
import urllib.request
from datetime import datetime, timezone

IMGTHLA_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"
PRE2026_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/pre2026/"
SEROTYPE_GRAPHQL_URL = "https://www.serotype.org/api/graphql"

TARGET_LOCI = {"A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"}


def fetch_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "hla-hats-sync-action"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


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


def parse_rel_ser_ser(text: str) -> tuple[dict, dict]:
    split_to_broad = {}
    assoc_to_parent = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split(";")
        if len(parts) < 2:
            continue
        locus = normalize_locus(parts[0])
        broad = parts[1].strip()
        splits = [s.strip() for s in (parts[2].split("/") if len(parts) > 2 else []) if s.strip()]
        assocs = [s.strip() for s in (parts[3].split("/") if len(parts) > 3 else []) if s.strip()]
        for sp in splits:
            split_to_broad[f"{locus}:{sp}"] = broad
        for a in assocs:
            assoc_to_parent[f"{locus}:{a}"] = broad
    return split_to_broad, assoc_to_parent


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


def fetch_serotype_org_api(api_key: str) -> tuple[dict, str]:
    """
    Opzionale: se SEROTYPE_API_KEY è configurato nei Secret di GitHub Actions,
    interroga l'API GraphQL di serotype.org per ottenere i dati HATS completi.
    """
    if not api_key:
        return {}, ""
    query = {
        "query": """
        query TwoFieldAlleles($loci: [String!]) {
          alleles(loci: $loci, resolution: "two_field") {
            allele
            qualifier
            hatsAssociated
            hatsBroad
            hatsSplit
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
                "associated": clean_token(row.get("hatsAssociated")),
                "broad": clean_token(row.get("hatsBroad")),
                "split": clean_token(row.get("hatsSplit")),
                "who": clean_token(row.get("who")),
            }
        return out, "serotype.org GraphQL API"
    except Exception as exc:
        print(f"Avviso serotype.org API: {exc}")
        return {}, ""


def parse_rel_dna_ser_2026(text: str, split_to_broad: dict, assoc_to_parent: dict) -> dict:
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
            "qualifier": qualifier,
            "associated": ", ".join(assocs),
            "broad": ", ".join(broads),
            "split": ", ".join(splits),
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

    split_to_broad, assoc_to_parent = parse_rel_ser_ser(ser_ser_text)
    latest_map = parse_rel_dna_ser_2026(dna_ser_text, split_to_broad, assoc_to_parent)

    who_pre_map = {}
    try:
        pre_text = fetch_text(PRE2026_BASE + "rel_dna_ser.txt")
        who_pre_map = parse_who_pre2026(pre_text)
    except Exception:
        who_pre_map = {}

    api_map, api_source = fetch_serotype_org_api(api_key)
    imgt_version = parse_version(p_text) or parse_version(dna_ser_text)

    all_keys = sorted(set(latest_map.keys()) | set(api_map.keys()))
    alleles_out = {}

    for key in all_keys:
        base = latest_map.get(key, {})
        api = api_map.get(key, {})

        qualifier = api.get("qualifier") or base.get("qualifier", "")
        associated = api.get("associated") or base.get("associated", "")
        broad = api.get("broad") or base.get("broad", "")
        split = api.get("split") or base.get("split", "")

        # Usa solo un valore WHO esplicito (niente fallback inventato se vuoto)
        who_val = api.get("who") if "who" in api else (who_pre_map.get(key) or "")

        hats_tokens = {
            x.strip().lower()
            for x in re.split(r"[,\s/]+", ", ".join([associated, broad, split]))
            if x.strip()
        }
        who_tokens = {
            x.strip().lower()
            for x in re.split(r"[,\s/]+", who_val)
            if x.strip()
        }

        diff_who = ""
        if who_val and hats_tokens and who_tokens != hats_tokens and not who_tokens.issubset(hats_tokens):
            diff_who = who_val

        alleles_out[key] = {
            "qualifier": qualifier,
            "associated": associated,
            "broad": broad,
            "split": split,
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
        "source": f"IPD-IMGT/HLA (ANHIG/IMGTHLA Latest + pre2026)" + (f" + {api_source}" if api_source else ""),
        "imgt_version": imgt_version,
        "serotype_api_active": bool(api_map),
        "p_groups": p_groups,
        "alleles": alleles_out,
    }

    os.makedirs("data", exist_ok=True)
    with open("data/hats_2field.json", "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, separators=(",", ":"))

    print(f"Salvato data/hats_2field.json | IMGT v{imgt_version} | API: {bool(api_map)} | P-groups: {len(p_groups)}")


if __name__ == "__main__":
    main()
