"""S0 検証準備スクリプト:
  1. data/leejaponic_coordinates.csv: leejaponic 59 変種すべての緯度経度表
     (CLDF 既存 9 変種を保持し、欠損 50 変種は仮定 A2 に基づき県庁所在地・島中心・歴史的都の座標で補完)
  2. data/leejaponic_wold_borrowing.csv: leejaponic 210 概念と WOLD (lexibank/wold) 借用率スコアの対応表
     (Concepticon_ID 経由で公式 WOLD CLDF parameters.csv から取得、古典語のみ 12 概念フラグ付き)
"""
from __future__ import annotations

import hashlib
import math
import sys
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LEEJAPONIC, ROOT, RYUKYU, write_json  # noqa: E402

WOLD_URL = "https://raw.githubusercontent.com/lexibank/wold/master/cldf/parameters.csv"

# 仮定 A2: CLDF で緯度経度が空の 50 変種の代表座標 (県庁所在地 / 島中心 / 歴史的都)
PROXY_COORDS: dict[str, tuple[float, float, str]] = {
    "MiddleJapanese": (35.0116, 135.7681, "historical_capital_proxy (Muromachi Kyoto)"),
    "Aichi": (35.1802, 136.9066, "prefectural_capital_proxy (Nagoya)"),
    "Akita": (39.7186, 140.1024, "prefectural_capital_proxy (Akita)"),
    "Chiba": (35.6051, 140.1233, "prefectural_capital_proxy (Chiba)"),
    "Ehime": (33.8416, 132.7657, "prefectural_capital_proxy (Matsuyama)"),
    "Fukui": (36.0652, 136.2216, "prefectural_capital_proxy (Fukui)"),
    "Fukuoka": (33.6064, 130.4183, "prefectural_capital_proxy (Fukuoka)"),
    "Fukushima": (37.7503, 140.4676, "prefectural_capital_proxy (Fukushima)"),
    "Gifu": (35.3912, 136.7223, "prefectural_capital_proxy (Gifu)"),
    "Gunma": (36.3911, 139.0608, "prefectural_capital_proxy (Maebashi)"),
    "Hirara": (24.8055, 125.2811, "island_center_proxy (Miyakojima Hirara)"),
    "Hiroshima": (34.3963, 132.4596, "prefectural_capital_proxy (Hiroshima)"),
    "Hokkaido": (43.0642, 141.3469, "prefectural_capital_proxy (Sapporo)"),
    "Hyogo": (34.6913, 135.1830, "prefectural_capital_proxy (Kobe)"),
    "Ibaraki": (36.3418, 140.4468, "prefectural_capital_proxy (Mito)"),
    "Ishigaki": (24.3407, 124.1556, "island_center_proxy (Ishigaki)"),
    "Ishikawa": (36.5947, 136.6256, "prefectural_capital_proxy (Kanazawa)"),
    "Iwate": (39.7036, 141.1527, "prefectural_capital_proxy (Morioka)"),
    "Kagawa": (34.3401, 134.0434, "prefectural_capital_proxy (Takamatsu)"),
    "Kanagawa": (35.4478, 139.6425, "prefectural_capital_proxy (Yokohama)"),
    "Kochi": (33.5597, 133.5311, "prefectural_capital_proxy (Kochi)"),
    "Kumamoto": (32.7898, 130.7417, "prefectural_capital_proxy (Kumamoto)"),
    "Kyoto": (35.0116, 135.7681, "prefectural_capital_proxy (Kyoto)"),
    "Mie": (34.7303, 136.5086, "prefectural_capital_proxy (Tsu)"),
    "Miyagi": (38.2688, 140.8721, "prefectural_capital_proxy (Sendai)"),
    "Miyazaki": (31.9111, 131.4239, "prefectural_capital_proxy (Miyazaki)"),
    "Nagano": (36.6513, 138.1810, "prefectural_capital_proxy (Nagano)"),
    "Nagasaki": (32.7448, 129.8737, "prefectural_capital_proxy (Nagasaki)"),
    "Nara": (34.6851, 135.8327, "prefectural_capital_proxy (Nara)"),
    "Naze": (28.3772, 129.4938, "island_center_proxy (Amami Naze)"),
    "Niigata": (37.9026, 139.0236, "prefectural_capital_proxy (Niigata)"),
    "Oita": (33.2382, 131.6126, "prefectural_capital_proxy (Oita)"),
    "Okayama": (34.6618, 133.9344, "prefectural_capital_proxy (Okayama)"),
    "Okinawa": (26.2124, 127.6809, "prefectural_capital_proxy (Naha/Shuri)"),
    "Osaka": (34.6863, 135.5200, "prefectural_capital_proxy (Osaka)"),
    "Saga": (33.2494, 130.2988, "prefectural_capital_proxy (Saga)"),
    "Saitama": (35.8570, 139.6489, "prefectural_capital_proxy (Saitama)"),
    "Shiga": (35.0045, 135.8686, "prefectural_capital_proxy (Otsu)"),
    "Shimane": (35.4723, 133.0505, "prefectural_capital_proxy (Matsue)"),
    "Shizuoka": (34.9769, 138.3831, "prefectural_capital_proxy (Shizuoka)"),
    "Taketomi": (24.3267, 124.0886, "island_center_proxy (Taketomi)"),
    "Tochigi": (36.5657, 139.8836, "prefectural_capital_proxy (Utsunomiya)"),
    "Tokushima": (34.0658, 134.5593, "prefectural_capital_proxy (Tokushima)"),
    "Tokyo": (35.6895, 139.6917, "prefectural_capital_proxy (Tokyo)"),
    "Tottori": (35.5039, 134.2377, "prefectural_capital_proxy (Tottori)"),
    "Toyama": (36.6953, 137.2113, "prefectural_capital_proxy (Toyama)"),
    "Wakayama": (34.2260, 135.1675, "prefectural_capital_proxy (Wakayama)"),
    "Yamagata": (38.2404, 140.3633, "prefectural_capital_proxy (Yamagata)"),
    "Yamaguchi": (34.1861, 131.4705, "prefectural_capital_proxy (Yamaguchi)"),
    "Yamanashi": (35.6642, 138.5684, "prefectural_capital_proxy (Kofu)"),
}

# 設計書 1.2 F3 で指摘された古典語のみ値を持つ 12 概念
CLASSICAL_ONLY_12 = {
    "125_toflow", "132_thou", "135_twenty", "166_onehundred",
    "188_lake", "199_if", "32_tochoose", "60_liver",
    "63_sharp", "76_fifty", "88_tosqueeze", "97_onethousand",
}


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


def build_coordinates() -> pd.DataFrame:
    L = pd.read_csv(LEEJAPONIC / "languages.csv")
    rows = []
    for _, r in L.iterrows():
        lid = str(r["ID"])
        if pd.notna(r["Latitude"]) and pd.notna(r["Longitude"]):
            lat, lon, src = float(r["Latitude"]), float(r["Longitude"]), "leejaponic_cldf"
        else:
            if lid not in PROXY_COORDS:
                raise KeyError(f"Missing proxy coordinate for {lid}")
            lat, lon, src = PROXY_COORDS[lid]
        reg = "historical" if lid in {"OldJapanese", "MiddleJapanese"} else ("hachijyo" if lid == "Hachijyo" else ("ryukyu" if lid in RYUKYU else "mainland"))
        rows.append({
            "Language_ID": lid,
            "Name": r["Name"],
            "region": reg,
            "Latitude": round(lat, 4),
            "Longitude": round(lon, 4),
            "coord_source": src,
        })
    df = pd.DataFrame(rows).sort_values("Language_ID").reset_index(drop=True)
    assert len(df) == 59 and df["Latitude"].notna().all() and df["Longitude"].notna().all()

    kyoto = df.loc[df["Language_ID"] == "Kyoto", ["Latitude", "Longitude"]].iloc[0]
    kago = df.loc[df["Language_ID"] == "Kagoshima", ["Latitude", "Longitude"]].iloc[0]
    df["dist_kyoto_km"] = [round(haversine_km(r.Latitude, r.Longitude, kyoto.Latitude, kyoto.Longitude), 1) for r in df.itertuples()]
    df["dist_kagoshima_km"] = [round(haversine_km(r.Latitude, r.Longitude, kago.Latitude, kago.Longitude), 1) for r in df.itertuples()]
    out = ROOT / "data" / "leejaponic_coordinates.csv"
    df.to_csv(out, index=False)
    print(f"[OK] Wrote {out} ({len(df)}/59 varieties; CLDF={(df['coord_source']=='leejaponic_cldf').sum()}, proxy={(df['coord_source']!='leejaponic_cldf').sum()})")
    return df


def build_wold_mapping() -> tuple[pd.DataFrame, str]:
    req = urllib.request.Request(WOLD_URL, headers={"User-Agent": "comp-hist-ling-s0/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        raw_bytes = resp.read()
    wold_sha = hashlib.sha256(raw_bytes).hexdigest()
    from io import StringIO
    W = pd.read_csv(StringIO(raw_bytes.decode("utf-8")), dtype={"Concepticon_ID": str})
    W = W[W["Concepticon_ID"].notna() & (W["Concepticon_ID"].str.strip() != "")].copy()
    W["Borrowed_score"] = pd.to_numeric(W["Borrowed_score"], errors="coerce")
    W["Age_score"] = pd.to_numeric(W["Age_score"], errors="coerce")
    W["Simplicity_score"] = pd.to_numeric(W["Simplicity_score"], errors="coerce")

    # 同一 Concepticon_ID に複数の WOLD 意味が対応する場合は平均値を採用し件数を記録
    W_agg = W.groupby("Concepticon_ID", as_index=False).agg(
        wold_n_matches=("ID", "count"),
        wold_ids=("ID", lambda s: ";".join(s.astype(str))),
        wold_borrowed_score=("Borrowed_score", "mean"),
        wold_age_score=("Age_score", "mean"),
        wold_simplicity_score=("Simplicity_score", "mean"),
        wold_semantic_field=("Semantic_field", "first"),
    )

    P = pd.read_csv(LEEJAPONIC / "parameters.csv", dtype={"Concepticon_ID": str})
    M = P.merge(W_agg, on="Concepticon_ID", how="left")
    M["is_classical_only_12"] = M["ID"].isin(CLASSICAL_ONLY_12)
    M["wold_matched"] = M["wold_borrowed_score"].notna()
    for col in ("wold_borrowed_score", "wold_age_score", "wold_simplicity_score"):
        M[col] = M[col].round(4)

    out = ROOT / "data" / "leejaponic_wold_borrowing.csv"
    M.to_csv(out, index=False)
    n_matched = int(M["wold_matched"].sum())
    print(f"[OK] Wrote {out} ({n_matched}/{len(M)} concepts matched to WOLD via Concepticon_ID; WOLD sha256={wold_sha[:16]}...)")
    return M, wold_sha


def main() -> None:
    cdf = build_coordinates()
    wdf, wsha = build_wold_mapping()
    write_json(ROOT / "data" / "s0_validation_tables_meta.json", {
        "coordinates_file": "data/leejaponic_coordinates.csv",
        "n_varieties": int(len(cdf)),
        "n_cldf_coords": int((cdf["coord_source"] == "leejaponic_cldf").sum()),
        "n_proxy_coords": int((cdf["coord_source"] != "leejaponic_cldf").sum()),
        "wold_file": "data/leejaponic_wold_borrowing.csv",
        "wold_source_url": WOLD_URL,
        "wold_source_sha256": wsha,
        "n_concepts": int(len(wdf)),
        "n_wold_matched": int(wdf["wold_matched"].sum()),
        "n_wold_unmatched": int((~wdf["wold_matched"]).sum()),
        "n_classical_only_12": int(wdf["is_classical_only_12"].sum()),
    })


if __name__ == "__main__":
    main()
