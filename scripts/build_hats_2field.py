import json
import os
import re
import urllib.request
from datetime import datetime, timezone

IMGTHLA_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"
PRE2026_BASE = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/pre2026/"
HATS_API_TREE = "https://api.github.com/repos/kosoegawa/HATS/git/trees/main?recursive=1"
HATS_RAW_BASE = "https://raw.githubusercontent.com/kosoegawa/HATS/main/"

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


def format_ser(locus: str, val: str) -> str:
    val = val.strip()
    if not val or val in {"-", "—", "0", "?", "NA", "N/A"}:
        return ""
    if val == "Blank":
        return "Blank"
    prefix = (
        "DR" if locus.startswith("DRB")
        else "DQ" if locus.startswith("DQB")
        else "DP" if locus.startswith("DPB")
        else "Cw" if locus == "C"
        else locus
    )
    if val.upper().startswith(prefix.upper()) or val.upper().startswith(locus.upper()):
        return val
    return f"{prefix}{val}"


def load_hats_override_map(split_to_broad: dict, assoc_to_parent: dict) -> tuple[dict, list[str]]:
    """
    Recupera le tabelle a 2 campi dal repository kosoegawa/HATS (priorità a TWOPRACTICAL / COMBINED).
    """
    hats_map = {}
    loaded_files = []
    try:
        tree = json.loads(fetch_text(HATS_API_TREE))
        all_candidates = [
            item["path"]
            for item in tree.get("tree", [])
            if item.get("type") == "blob"
            and re.search(r"\.(tsv|csv|txt)$", item.get("path", ""), re.I)
            and re.search(r"(TWOPRACTICAL|COMBINED|hats|serotype|two_field|2field|table|assign)", item.get("path", ""), re.I)
        ]
        # Ordina dando priorità ai file TWOPRACTICAL / COMBINED
        all_candidates.sort(
            key=lambda p: (0 if re.search(r"(TWOPRACTICAL|COMBINED)", p, re.I) else 1, p)
        )

        for path in all_candidates[:30]:
            try:
                text = fetch_text(HATS_RAW_BASE + path)
                lines = [l for l in text.splitlines() if l.strip()]
                if len(lines) < 2:
                    continue
                delim = "\t" if "\t" in lines[0] else (";" if ";" in lines[0] else ",")
                headers = [h.strip().strip('"').lower() for h in lines[0].split(delim)]
                i_all = next((i for i, h in enumerate(headers) if "allele" in h or "protein" in h), -1)
                if i_all < 0:
                    continue
                i_broad = next((i for i, h in enumerate(headers) if "broad" in h), -1)
                i_split = next((i for i, h in enumerate(headers) if "split" in h), -1)
                i_assoc = next((i for i, h in enumerate(headers) if "assoc" in h), -1)
                i_qual = next((i for i, h in enumerate(headers) if "qual" in h), -1)

                added = 0
                for line in lines[1:]:
                    cols = [c.strip().strip('"') for c in line.split(delim)]
                    if i_all >= len(cols) or "*" not in cols[i_all]:
                        continue
                    locus, rest = re.sub(r"^HLA-", "", cols[i_all]).split("*", 1)
                    locus = normalize_locus(locus)
                    if locus not in TARGET_LOCI:
                        continue
                    key = f"{locus}*{to_two_field(rest)}"

                    raw_b = cols[i_broad] if 0 <= i_broad < len(cols) else ""
                    raw_s = cols[i_split] if 0 <= i_split < len(cols) else ""
                    raw_a = cols[i_assoc] if 0 <= i_assoc < len(cols) else ""
                    raw_q = cols[i_qual] if 0 <= i_qual < len(cols) else ""

                    b_fmt = ", ".join(filter(None, [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw_b)]))
                    s_fmt = ", ".join(filter(None, [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw_s)]))
                    a_fmt = ", ".join(filter(None, [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw_a)]))
                    q_val = "" if raw_q in {"", "-", "—", "NA", "N/A"} else raw_q.strip()

                    # Se presente uno split ma broad vuoto, risali al broad tramite rel_ser_ser
                    if s_fmt and not b_fmt:
                        inferred_broads = []
                        for sp in [x.strip() for x in s_fmt.split(",") if x.strip()]:
                            raw_tok = re.sub(r"^(DR|DQ|DP|Cw|A|B|C)", "", sp, count=1)
                            b_raw = split_to_broad.get(f"{locus}:{raw_tok}") or split_to_broad.get(f"{locus}:{sp}") or ""
                            bf = format_ser(locus, b_raw)
                            if bf and bf not in inferred_broads:
                                inferred_broads.append(bf)
                        b_fmt = ", ".join(inferred_broads)

                    if any([b_fmt, s_fmt, a_fmt, q_val]):
                        hats_map[key] = {
                            "broad": b_fmt,
                            "split": s_fmt,
                            "associated": a_fmt,
                            "qualifier": q_val,
                        }
                        added += 1

                if added > 0:
                    loaded_files.append(f"{path} ({added})")
            except Exception:
                continue
    except Exception as exc:
        print(f"Avviso HATS override: {exc}")
    return hats_map, loaded_files


def parse_rel_dna_ser_latest(text: str, split_to_broad: dict, assoc_to_parent: dict) -> dict:
    """
    Legge il rel_dna_ser.txt aggiornato (post-2026) da ANHIG/IMGTHLA.
    Supporta sia il formato classico a 6 colonne sia le colonne HATS aggiuntive.
    """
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

        unamb = parts[2]
        poss = parts[3]
        assumed = parts[4]
        expert = parts[5]
        hats_raw = parts[6] if len(parts) > 6 else ""
        qual_raw = parts[7] if len(parts) > 7 else ""

        # Determina Qualifier (PRIORITÀ HATS -> IMGT)
        if qual_raw and qual_raw not in {"-", "—"}:
            qualifier = qual_raw
        elif hats_raw and hats_raw not in {"-", "—", "0", "?"}:
            qualifier = "FULL" if unamb else "HATS"
        elif unamb and unamb not in {"0", "?"}:
            qualifier = "FULL"
        elif expert:
            qualifier = "EXPERT"
        elif assumed:
            qualifier = "ASSUMED"
        elif poss:
            qualifier = "POSSIBLE"
        else:
            qualifier = ""

        # Estrae token HATS se presenti, altrimenti usa la migliore assegnazione disponibile
        tokens = []
        source_field = hats_raw if (hats_raw and hats_raw not in {"-", "—", "0", "?"}) else (unamb or expert or assumed or poss)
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

        # Valore WHO di riferimento (per confronto differenze)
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
        raw = parts[2] or parts[5] or parts[4] or parts[3] or ""
        tokens = [format_ser(locus, t) for t in re.split(r"[/,\s]+", raw)]
        tokens = [t for t in tokens if t]
        if tokens:
            who_map[key] = ", ".join(dict.fromkeys(tokens))
    return who_map


def main() -> None:
    p_text = fetch_text(IMGTHLA_BASE + "hla_nom_p.txt")
    ser_ser_text = fetch_text(IMGTHLA_BASE + "rel_ser_ser.txt")
    dna_ser_text = fetch_text(IMGTHLA_BASE + "rel_dna_ser.txt")

    split_to_broad, assoc_to_parent = parse_rel_ser_ser(ser_ser_text)

    # Livello 1: Override diretto dalle tabelle HATS ufficiali (kosoegawa/HATS)
    hats_override_map, hats_files = load_hats_override_map(split_to_broad, assoc_to_parent)

    # Livello 2: File rel_dna_ser.txt di ANHIG/IMGTHLA Latest
    latest_map = parse_rel_dna_ser_latest(dna_ser_text, split_to_broad, assoc_to_parent)

    # Livello 3: Riferimento storico WHO pre-2026 per il confronto delle differenze
    who_pre_map = {}
    try:
        pre_text = fetch_text(PRE2026_BASE + "rel_dna_ser.txt")
        who_pre_map = parse_who_pre2026(pre_text)
    except Exception:
        who_pre_map = {}

    imgt_version = parse_version(p_text) or parse_version(dna_ser_text)

    all_keys = sorted(set(latest_map.keys()) | set(hats_override_map.keys()))
    alleles_out = {}
    for key in all_keys:
        base = latest_map.get(key, {})
        ov = hats_override_map.get(key, {})

        # Unione con priorità a kosoegawa/HATS senza sovrascrivere lo split con il broad
        qualifier = ov.get("qualifier") or base.get("qualifier", "")
        associated = ov.get("associated") or base.get("associated", "")
        split = ov.get("split") or base.get("split", "")
        broad = ov.get("broad") or base.get("broad", "")

        who_val = who_pre_map.get(key) or base.get("who", "")
        hats_summary = ", ".join(
            dict.fromkeys([x for x in [associated, broad, split] if x])
        )
        diff_who = ""
        if who_val and hats_summary and who_val.lower() != hats_summary.lower():
            hats_set = {x.strip().lower() for x in hats_summary.split(",")}
            who_set = {x.strip().lower() for x in who_val.split(",")}
            if not who_set.issubset(hats_set):
                diff_who = f"WHO: {who_val}"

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
        "source": "IPD-IMGT/HLA (ANHIG/IMGTHLA Latest + pre2026) + kosoegawa/HATS",
        "imgt_version": imgt_version,
        "hats_files_loaded": hats_files,
        "hats_override_count": len(hats_override_map),
        "p_groups": p_groups,
        "alleles": alleles_out,
    }

    os.makedirs("data", exist_ok=True)
    with open("data/hats_2field.json", "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, separators=(",", ":"))

    print(
        f"Salvato data/hats_2field.json | IMGT v{imgt_version} | "
        f"P-groups: {len(p_groups)} | Alleles: {len(alleles_out)} | "
        f"HATS override: {len(hats_override_map)}"
    )


if __name__ == "__main__":
    main()
