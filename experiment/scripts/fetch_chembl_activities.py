"""ChEMBL에서 특정 타겟의 활성 데이터를 받아 학습용 CSV로 정리한다.

사용: python3 -I fetch_chembl_activities.py CHEMBL3105 <출력디렉터리>
출력: activities_raw.csv (원본 행), activities_clean.csv (분자별 집계된 학습셋)
"""
import csv, json, os, sys, time, urllib.parse, urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
FIELDS = ["molecule_chembl_id", "canonical_smiles", "pchembl_value", "standard_type",
          "standard_relation", "standard_value", "standard_units", "assay_type",
          "assay_chembl_id", "target_organism", "document_chembl_id"]


def fetch_all(target, limit=200):
    rows, offset, total = [], 0, None
    while True:
        q = urllib.parse.urlencode({
            "target_chembl_id": target,
            "pchembl_value__isnull": "false",
            "limit": limit,
            "offset": offset,
        })
        req = urllib.request.Request(f"{BASE}?{q}", headers={"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = json.load(r)
        if total is None:
            total = data["page_meta"]["total_count"]
            print(f"total_count = {total:,}")
        batch = data["activities"]
        rows.extend(batch)
        print(f"  {len(rows):,} / {total:,}", flush=True)
        offset += limit
        if offset >= total or not batch:
            break
        time.sleep(1)
    return rows


def main():
    target, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    raw_path = os.path.join(outdir, "activities_raw.csv")
    clean_path = os.path.join(outdir, "activities_clean.csv")
    for p in (raw_path, clean_path):
        assert not os.path.exists(p), f"이미 있음, 덮어쓰지 않음: {p}"

    rows = fetch_all(target)
    with open(raw_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # 분자 단위로 집계한다. 같은 분자에 여러 측정이 있으면 중앙값을 쓴다.
    per_mol = {}
    skipped = {"no_smiles": 0, "no_pchembl": 0, "non_human": 0, "not_binding": 0}
    for r in rows:
        smi = r.get("canonical_smiles")
        pch = r.get("pchembl_value")
        if not smi:
            skipped["no_smiles"] += 1
            continue
        if pch in (None, ""):
            skipped["no_pchembl"] += 1
            continue
        if r.get("target_organism") != "Homo sapiens":
            skipped["non_human"] += 1
            continue
        if r.get("assay_type") != "B":   # B = binding assay
            skipped["not_binding"] += 1
            continue
        e = per_mol.setdefault(r["molecule_chembl_id"], {"smiles": smi, "vals": [], "types": set()})
        e["vals"].append(float(pch))
        e["types"].add(r.get("standard_type"))

    def median(v):
        v = sorted(v)
        n = len(v)
        return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2

    with open(clean_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["molecule_chembl_id", "smiles", "pchembl", "n_measurements", "spread", "types"])
        for mid, e in sorted(per_mol.items()):
            vals = e["vals"]
            w.writerow([mid, e["smiles"], round(median(vals), 3), len(vals),
                        round(max(vals) - min(vals), 3) if len(vals) > 1 else 0,
                        "|".join(sorted(t for t in e["types"] if t))])

    summary = {"target": target, "raw_rows": len(rows), "unique_molecules": len(per_mol),
               "skipped": skipped}
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    with open(os.path.join(outdir, "fetch_summary.json"), "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)


if __name__ == "__main__":
    main()
