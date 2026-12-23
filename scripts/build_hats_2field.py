import json
import re
import urllib.request
from datetime import datetime, timezone

IMGTHLA_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"
GITHUB_API_HATS_TREE = "https://api.github.com/repos/kosoegawa/HATS/git/trees/main?recursive=1"
RAW_HATS_BASE = "https://raw.githubusercontent.com/kosoegawa/HATS/main/"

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


def parse_imgt_version(text: str) -> str:
    for line in text.splitlines():
        if line.lower().startswith("# version:"):
            return line.split(":", 1)[1].strip()
    return "Latest"


def parse_rel_dna_ser(text: str) -> dict:
    ser_map = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split(";")
        if len(parts) < 6:
            continue
        locus = normalize_locus(parts[0])
        if locus not in TARGET_LOCI:
            continue
        a2f = to_two_field(parts[1])
        key = f"{locus}*{a2f}"
        unamb = parts[2].strip()
        poss = parts[3].strip()
        assumed = parts[4].strip()
        expert = parts[5].strip()
        val = unamb or expert or assumed or poss
        qual = (
            "FULL" if unamb
            else "EXPERT" if expert
            else "ASSUMED" if assumed
            else "POSSIBLE" if poss
            else ""
        )
        if val and val not in {"0", "?"}:
            ser_map[key] = {"raw": val, "qualifier": qual}
    return ser_map


def parse_delimited_hats(text: str, hats_map: dict) -> int:
    lines = [l for l in text.splitlines() if l.strip()]
    if len(lines) < 2:
        return 0
    delim = "\t" if "\t" in lines[0] else (";" if ";" in lines[0] else ",")
    headers = [h.strip().strip('"').lower() for h in lines[0].split(delim)]

    idx_allele = next((i for i, h in enumerate(headers) if "allele" in h), -1)
    if idx_allele < 0:
        return 0
    idx_broad = next((i for i, h in enumerate(headers) if "broad" in h), -1)
    idx_split = next((i for i, h in enumerate(headers) if "split" in h), -1)
    idx_assoc = next((i for i, h in enumerate(headers) if "assoc" in h), -1)
    idx_qual = next((i for i, h in enumerate(headers) if "qual" in h), -1)

    added = 0
    for line in lines[1:]:
        cols = [c.strip().strip('"') for c in line.split(delim)]
        if idx_allele >= len(cols):
            continue
        raw_allele = re.sub(r"^HLA-", "", cols[idx_allele]).strip()
        if "*" not in raw_allele:
            continue
        locus, rest = raw_allele.split("*", 1)
        locus = normalize_locus(locus)
        if locus not in TARGET_LOCI:
            continue
        key = f"{locus}*{to_two_field(rest)}"
        broad = cols[idx_broad].strip() if 0 <= idx_broad < len(cols) else ""
        split = cols[idx_split].strip() if 0 <= idx_split < len(cols) else ""
        assoc = cols[idx_assoc].strip() if 0 <= idx_assoc < len(cols) else ""
        qual = cols[idx_qual].strip() if 0 <= idx_qual < len(cols) else ""

        def clean_val(v: str) -> str:
            return "" if v in {"", "-", "—", "NA", "N/A"} else v

        entry = {
            "broad": clean_val(broad),
            "split": clean_val(split),
            "assoc": clean_val(assoc),
            "qual": clean_val(qual),
        }
        if any(entry.values()):
            hats_map[key] = entry
            added += 1
    return added


def fetch_hats_from_github() -> tuple[dict, list[str]]:
    hats_map = {}
    loaded_files = []
    try:
        tree_json = json.loads(fetch_text(GITHUB_API_HATS_TREE))
        candidates = [
            item["path"]
            for item in tree_json.get("tree", [])
            if item.get("type") == "blob"
            and re.search(r"\.(tsv|csv|txt)$", item.get("path", ""), re.I)
            and re.search(r"(hats|serotype|two_field|2field|table|assign)", item.get("path", ""), re.I)
        ]
        for path in candidates[:25]:
            try:
                content = fetch_text(RAW_HATS_BASE + path)
                count = parse_delimited_hats(content, hats_map)
                if count > 0:
                    loaded_files.append(f"{path} ({count})")
            except Exception:
                continue
    except Exception as exc:
        print(f"Avviso sync HATS: {exc}")
    return hats_map, loaded_files


def main() -> None:
    p_text = fetch_text(IMGTHLA_BASE + "hla_nom_p.txt")
    dna_ser_text = fetch_text(IMGTHLA_BASE + "rel_dna_ser.txt")
    imgt_version = parse_imgt_version(p_text) or parse_imgt_version(dna_ser_text)

    who_map = parse_rel_dna_ser(dna_ser_text)
    hats_map, hats_files = fetch_hats_from_github()

    # Unisce chiavi da WHO e sovrascrive con HATS dove disponibile
    combined_alleles = {}
    all_keys = sorted(set(who_map.keys()) | set(hats_map.keys()))
    for key in all_keys:
        who = who_map.get(key, {})
        hats = hats_map.get(key)
        if hats:
            combined_alleles[key] = {
                "source": "HATS",
                "broad": hats.get("broad", ""),
                "split": hats.get("split", ""),
                "associated": hats.get("assoc", ""),
                "qualifier": hats.get("qual", ""),
            }
        elif who:
            combined_alleles[key] = {
                "source": "WHO",
                "broad": who.get("raw", ""),
                "split": "",
                "associated": "",
                "qualifier": who.get("qualifier", ""),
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
        "imgt_version": imgt_version,
        "hats_files_loaded": hats_files,
        "hats_count": len(hats_map),
        "p_groups": p_groups,
        "alleles": combined_alleles,
    }

    import os
    os.makedirs("data", exist_ok=True)
    with open("data/hats_2field.json", "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, separators=(",", ":"))

    print(f"Salvato data/hats_2field.json | IMGT v{imgt_version} | P-groups: {len(p_groups)} | HATS alleles: {len(hats_map)}")


if __name__ == "__main__":
    main()
