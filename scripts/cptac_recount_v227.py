#!/usr/bin/env python3
"""v227 step 0 item 3 (CPTAC): recount events and cells by the rule of plan section 6.1 from the frozen v225 task list (labels only). Prints counts only."""
import json, collections, sys
t = json.load(open("docs/v225/tasklist_v225.json"))["tasks"]; d = [x for x in t if x["label_kind"] == "driver"]
ev = collections.defaultdict(list)
for x in d: ev[(x["kind"], x["gene"])].append(x)
out = {}; cells = 0; kept = []
for k, v in sorted(ev.items()):
    pos = sum(x["pos"] for x in v); n = sum(x["pos"] + x["neg"] for x in v); share = pos / n; cs = [x["cohort"] for x in v if x["pos"] >= 20 and x["neg"] >= 20]
    ok = len(cs) >= 2 and 0.10 <= share <= 0.90; out[f"{k[1]}_{k[0]}"] = dict(share=round(share, 3), cohorts=cs, passes=ok)
    if ok: kept.append(k); cells += len(cs)
coh = {c for k, v in ev.items() if k in kept for x in v for c in [x["cohort"]]}
res = dict(events=len(kept), cells=cells, cohorts=len(coh), s13_verdict_allowed=bool(cells >= 15 and len(coh) >= 6), detail=out)
json.dump(res, open("docs/v227/cptac_recount_v227.json", "w"), indent=1); print({k: res[k] for k in ("events", "cells", "cohorts", "s13_verdict_allowed")}); print({k: (v["share"], len(v["cohorts"]), v["passes"]) for k, v in out.items()})
