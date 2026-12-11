#!/usr/bin/env python3
"""Re-check ASAS-SN variable catalogue (II/366/catv2021) for survivors whose only UNVERIFIED service in
survivor_novelty_v3.csv was this catalogue (its gate failed during the VizieR outage of 2026-12-11 ~16:19Z).
Gate: a known ASAS-SN variable must come back with its type, else everything stays UNVERIFIED.
Writes data/v3/asassn_ii366_recheck.csv."""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v3_novelty_common import V3, now_utc, vizier_cone  # noqa: E402

cols = ["ASASSN-V", "Type"]
st, g = vizier_cone("II/366/catv2021", 332.84103, -29.16240, 5, cols, service="ASASSN_gate")
gate = st == "OK" and len(g) >= 1 and str(g.iloc[0]["Type"]).strip() == "EW"
GATE_T = "J221121.85-290944.6 (EW) at 332.84103,-29.16240, 5\""
print("gate", st, gate, None if g is None else g.head(1).to_dict("records"))
d = pd.read_csv(os.path.join(V3, "survivor_novelty_v3.csv"))
todo = d[~d.asassn_status.astype(str).str.startswith("OK")] if "asassn_status" in d.columns else d[d.novelty_class == "UNVERIFIED"]
rows = []
for r in todo.itertuples():
    if not gate:
        rows.append(dict(source_id=r.source_id, utc=now_utc(), status="UNVERIFIED (gate failed)", n_15as=None, hits="", gate_target=GATE_T, gate_ok=False)); continue
    st, df = vizier_cone("II/366/catv2021", r.ra_J2000, r.dec_J2000, 15, cols, service="ASASSN_recheck")
    rows.append(dict(source_id=r.source_id, utc=now_utc(), status=st if st != "OK" else "OK",
                     n_15as=None if st != "OK" else len(df),
                     hits="" if st != "OK" or not len(df) else "; ".join(f"{a} [{t}]" for a, t in zip(df["ASASSN-V"], df["Type"])),
                     gate_target=GATE_T, gate_ok=True))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(V3, "asassn_ii366_recheck.csv"), index=False)
print(out.to_string())
