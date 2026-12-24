import json
import os
import re
import urllib.request
from datetime import datetime, timezone

WMDA_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"
PRE2026_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/pre2026/"
HATS_DIRS = [
    "hats_src/output/TWOPRACTICAL",
    "hats_src/output/COMBINED",
    "hats_src/output/PRACTICAL",
    "hats_src/output/TWORESULTS",
    "hats_src/output/RESULTS",
    "hats_src/output/LEGACY",
]
TARGET_LOCI = {"A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1"}


def fetch_text(url: str, timeout: int = 35) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "hla-hats-clean-sync"})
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
        broad = clean_token(parts[1])
        splits = [clean_token(s) for s in (parts[2].split("/") if len(parts) > 2 else []) if clean_token(s)]
        assocs = [clean_token(a) for a in (parts[3].split("/") if len(parts) > 3 else []) if clean_token(a)]
        for sp in splits:
            split_to_broad[f"{locus}:{sp}"] = broad
        for a in assocs:
            assoc_to_parent[f"{locus}:{a}"] = broad
    return split_to_broad, assoc_to_parent


def parse_hats_outputs(split_to_broad: dict, assoc_to_parent: dict) -> tuple[dict, list[str]]:
    hats_map = {}
    files_used = []
    for base_dir in HATS_DIRS:
        if not os.path.isdir(base_dir):
            continue
        for root, _, files in os.walk(base_dir):
            for fn in sorted(files):
                if fn.startswith("."):
                    continue
                path = os.path.join(root, fn)
                try:
                    with open(path, "r", encoding="utf-8", errors="replace") as f:
                        text = f.read()
                except OSError:
                    continue
                parsed = 0
                for line in text.splitlines():
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    delim = "\t" if "\t" in s else (";" if ";" in s else ",")
                    cols = [c.strip().strip('"') for c in s.split(delim)]
                    if len(cols) < 2:
                        continue
                    m = None
                    idx_found = -1
                    for i, c in enumerate(cols[:3]):
                        mm = re.search(r"(?:HLA-)?([A-Z0-9]+)\*([0-9]{1,3}:[0-9]{1,3})", c)
                        if mm:
                            m = mm
                            idx_found = i
                            break
                    if not m:
                        continue
                    locus = normalize_locus(m.group(1))
                    if locus not in TARGET_LOCI:
                        continue
                    key = f"{locus}*{to_two_field(m.group(2))}"
                    qual = ""
                    assoc_l, split_l, broad_l = [], [], []
                    for c in [clean_token(x) for x in cols[idx_found + 1:]]:
                        if not c:
                            continue
                        up = c.upper()
                        if up in {"F", "S", "I", "U", "FULL", "SPLIT", "INTERMEDIATE", "UNCERTAIN", "HATS"}:
                            if not qual:
                                qual = {"F": "Full", "S": "Split", "I": "Intermediate", "U": "Uncertain"}.get(up, c)
                            continue
                        for tok in re.split(r"[/,\s]+", c):
                            fmt = format_ser(locus, tok)
                            if not fmt:
                                continue
                            bare = re.sub(r"^(DR|DQ|DP|Cw|A|B|C)", "", fmt, flags=re.I)
                            if f"{locus}:{bare}" in assoc_to_parent or f"{locus}:{fmt}" in assoc_to_parent:
                                if fmt not in assoc_l:
                                    assoc_l.append(fmt)
                            elif f"{locus}:{bare}" in split_to_broad or f"{locus}:{fmt}" in split_to_broad:
                                if fmt not in split_l:
                                    split_l.append(fmt)
                                b_raw = split_to_broad.get(f"{locus}:{bare}") or split_to_broad.get(f"{locus}:{fmt}") or ""
                                b_fmt = format_ser(locus, b_raw)
                                if b_fmt and b_fmt not in broad_l:
                                    broad_l.append(b_fmt)
                            else:
                                if fmt not in broad_l:
                                    broad_l.append(fmt)
                    if qual or assoc_l or split_l or broad_l:
                        prev = hats_map.get(key, {})
                        hats_map[key] = {
                            "qualifier": qual or prev.get("qualifier", ""),
                            "associated": ", ".join(assoc_l) or prev.get("associated", ""),
                            "split": ", ".join(split_l) or prev.get("split", ""),
                            "broad": ", ".join(broad_l) or prev.get("broad", ""),
                        }
                        parsed += 1
                if parsed:
                    files_used.append(f"{path} ({parsed})")
    return hats_map, files_used


def parse_rel_dna_ser(text: str, split_to_broad: dict, assoc_to_parent: dict) -> dict:
    out = {}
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
        who_raw = unamb or expert or assumed or poss
        who_tokens = [format_ser(locus, t) for t in re.split(r"[/,\s]+", who_raw)]
        who_tokens = [t for t in who_tokens if t]
        who_val = ", ".join(dict.fromkeys(who_tokens))
        qual = "Full" if unamb else ("Expert" if expert else ("Assumed" if assumed else ("Possible" if poss else "")))
        broads, splits, assocs = [], [], []
        for tok in who_tokens:
            bare = re.sub(r"^(DR|DQ|DP|Cw|A|B|C)", "", tok, flags=re.I)
            if f"{locus}:{bare}" in assoc_to_parent or f"{locus}:{tok}" in assoc_to_parent:
                if tok not in assocs:
                    assocs.append(tok)
            elif f"{locus}:{bare}" in split_to_broad or f"{locus}:{tok}" in split_to_broad:
                if tok not in splits:
                    splits.append(tok)
                b_raw = split_to_broad.get(f"{locus}:{bare}") or split_to_broad.get(f"{locus}:{tok}") or ""
                b_fmt = format_ser(locus, b_raw)
                if b_fmt and b_fmt not in broads:
                    broads.append(b_fmt)
            else:
                if tok not in broads:
                    broads.append(tok)
        out[key] = {
            "locus": locus,
            "qualifier": qual,
            "associated": ", ".join(assocs),
            "split": ", ".join(splits),
            "broad": ", ".join(broads),
            "who": who_val,
        }
    return out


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
        toks = [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw)]
        toks = [t for t in toks if t]
        if toks:
            who_map[key] = ", ".join(dict.fromkeys(toks))
    return who_map


def main() -> None:
    p_text = fetch_text(WMDA_BASE + "hla_nom_p.txt")
    ser_ser_text = fetch_text(WMDA_BASE + "rel_ser_ser.txt")
    dna_ser_text = fetch_text(WMDA_BASE + "rel_dna_ser.txt")

    split_to_broad, assoc_to_parent = parse_rel_ser_ser(ser_ser_text)
    hats_map, hats_files = parse_hats_outputs(split_to_broad, assoc_to_parent)
    wmda_map = parse_rel_dna_ser(dna_ser_text, split_to_broad, assoc_to_parent)

    who_pre_map = {}
    try:
        who_pre_map = parse_who_pre2026(fetch_text(PRE2026_BASE + "rel_dna_ser.txt"))
    except Exception:
        who_pre_map = {}

    imgt_version = parse_version(p_text) or parse_version(dna_ser_text)
    all_keys = sorted(set(wmda_map.keys()) | set(hats_map.keys()))
    alleles_out = {}

    for key in all_keys:
        base = wmda_map.get(key, {})
        hats = hats_map.get(key, {})
        locus = base.get("locus") or key.split("*", 1)[0]
        qualifier = hats.get("qualifier") or base.get("qualifier", "")
        associated = hats.get("associated") or base.get("associated", "")
        split = hats.get("split") or base.get("split", "")
        broad = hats.get("broad") or base.get("broad", "")
        who_val = who_pre_map.get(key) or base.get("who", "")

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
        "source": "kosoegawa/HATS + IPD-IMGT/HLA (WMDA)",
        "imgt_version": imgt_version,
        "hats_source_files": hats_files,
        "hats_parsed_count": len(hats_map),
        "p_groups": p_groups,
        "alleles": alleles_out,
    }

    os.makedirs("data", exist_ok=True)
    with open("data/hats_2field.json", "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, separators=(",", ":"))
    print(f"OK: data/hats_2field.json | IMGT v{imgt_version} | HATS={len(hats_map)} | P-groups={len(p_groups)}")


if __name__ == "__main__":
    main()
