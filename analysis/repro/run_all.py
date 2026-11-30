"""One-command reproduction of every pre-registered outcome and headline number behind the forcing-half paper.
Usage: python3 run_all.py      (set PRC_DATA to the folder holding the cloned data repositories; see data/README.md)
Runs each analysis script as a subprocess, stores its log under repro/logs/, parses the PASS/KILL scorecard, compares it with the SEALED
record below, extracts headline numbers into repro/results.json, and exits non-zero on any disagreement."""
import subprocess, re, json, sys, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent; SRC = HERE.parent; LOGS = HERE/"logs"; LOGS.mkdir(exist_ok=True)
QUICK = False
# script -> {prediction: sealed outcome}. Scripts with {} carry no sealed predictions (descriptive or post hoc).
SEALED = {
    "f1_hub.py":      {"F1-A": "PASS", "F1-B": "PASS", "F1-C": "PASS", "F1-D": "KILL"},
    "fs_flu.py":      {"FS-A": "PASS", "FS-B": "PASS", "FS-C": "KILL", "FS-D": "PASS", "FS-E": "KILL"},
    "fs_vint.py":     {"FS-V": "KILL", "FS-R": "PASS"},
    "cp_trackers.py": {"CP-1": "KILL", "CP-2": "PASS", "CP-3": "PASS", "CP-4": "KILL"},
    "cp_post.py":     {},
    "tx_taxi.py":     {"TX-1": "PASS", "TX-2": "PASS", "TX-3": "PASS", "TX-4": "PASS"},
    "l_fit.py":       {"L-1": "KILL", "L-2": "KILL"},
    "eps_leak.py":    {},
    "test_trackers.py": {},
}
# headline numbers to lift from the logs: name -> (script, regex with one group)
NUMBERS = {
    "flu_h1_strong_growth_miss_pct": ("fs_flu.py", r"h=1: n=\s*\d+[^\n]*strong growth:\s*([\d.]+)%"),
    "flu_h1_strong_decline_miss_pct": ("fs_flu.py", r"h=1: n=\s*\d+\s+strong decline:\s*([\d.]+)%"),
    "flu_swing_h1_pts": ("fs_flu.py", r"h=1:\s*([\d.]+) pts"), "flu_swing_h4_pts": ("fs_flu.py", r"h=4:\s*([\d.]+) pts"),
    "flu_FSC_h1_reduction_pct": ("fs_flu.py", r"h=1: unadjusted.*?reduction (\d+)%"),
    "flu_FSV_bins_changed_pct": ("fs_vint.py", r"differs from final-data bin in ([\d.]+)%"),
    "cp_matched_covid_h4_published": ("cp_post.py", r"COVID cases h=4: published: swing\s*([\d.]+)"),
    "cp_matched_covid_h4_schedule": ("cp_post.py", r"COVID cases h=4:[^\n]*schedule: swing\s*([\d.]+)"),
    "cp_matched_flu_h3_P": ("cp_post.py", r"flu hosp h=3:[^\n]*?\| P: swing\s*([\d.]+)"),
    "cp_matched_flu_h3_schedule": ("cp_post.py", r"flu hosp h=3:[^\n]*schedule: swing\s*([\d.]+)"),
    "taxi_tracker_ratio": ("tx_taxi.py", r"tracker alone[^\n]*\| ratio ([\d.]+)x"), "taxi_schedule_ratio": ("tx_taxi.py", r"schedule\+tracker, test half[^\n]*\| ratio ([\d.]+)x"),
    "taxi_matched_tracker_pts": ("tx_taxi.py", r"matched 90% coverage: tracker swing ([\d.]+)"), "taxi_matched_schedule_pts": ("tx_taxi.py", r"schedule\+tracker ([\d.]+) \("),
    "L_cases_a": ("l_fit.py", r"COVID cases:[^\n]*fit a = ([\d.]+)"), "L_cases_R2": ("l_fit.py", r"COVID cases:[^\n]*R\^2 = ([\d.]+)"),
    "L_flu_a": ("l_fit.py", r"flu hosp:[^\n]*fit a = ([\d.]+)"), "L_flu_R2": ("l_fit.py", r"flu hosp:[^\n]*R\^2 = ([\d.]+)"),
}
def parse_scorecard(text, preds):
    found = {}
    for p in preds:
        # the LAST occurrence of "<pred> ... PASS|KILL" within 60 chars decides (scripts print the verdict after the detail lines)
        hits = re.findall(re.escape(p) + r"[^\n]{0,80}?(PASS|KILL)", text)
        if p == "TT-3": hits = re.findall(r"criterion \[90,99\]: (PASS|KILL)", text); found[p] = "PASS" if hits and all(h == "PASS" for h in hits) else ("KILL" if hits else None); continue
        if p == "MB-1": found[p] = "KILL" if "KILL as registered" in text else ("PASS" if re.search(r"MB-1[^\n]*PASS", text) else None); continue
        if p in ("SG-1", "SG-2", "SG-3"):
            m = re.search(p + r" as registered: (PASS|KILL)", text); found[p] = m.group(1) if m else None; continue
        if p in ("F1-D", "FS-E"):          # the verdict is on the line(s) after the tag
            i = text.find(p); seg = text[i:i+600] if i >= 0 else ""; m = re.findall(r"->\s*(PASS|KILL)", seg); found[p] = m[0] if m else None; continue
        found[p] = hits[-1] if hits else None
    return found
results, scorecard, failures = {}, {}, []
for script, preds in SEALED.items():
    t0 = time.time(); log = LOGS/(script.replace(".py", ".log"))
    proc = subprocess.run([sys.executable, str(SRC/script)], capture_output=True, text=True, cwd=str(SRC)); text = proc.stdout + proc.stderr; log.write_text(text)
    rc = proc.returncode; got = parse_scorecard(proc.stdout, preds)
    for p, exp in preds.items():
        scorecard[p] = {"sealed": exp, "reproduced": got.get(p)}
        if got.get(p) != exp: failures.append(f"{p}: sealed {exp}, reproduced {got.get(p)} ({script})")
    if script == "test_trackers.py" and rc != 0: failures.append("test_trackers.py failed")
    for name, (s, rx) in NUMBERS.items():
        if s == script:
            m = re.search(rx, proc.stdout); results[name] = float(m.group(1)) if m else None
    print(f"{script:18s} rc={rc} {time.time()-t0:6.0f}s  " + "  ".join(f"{p}:{got.get(p)}" for p in preds))
json.dump({"scorecard": scorecard, "numbers": results, "quick": QUICK}, open(HERE/"results.json", "w"), indent=1)
md = ["# Reproduction record", "", "Generated by analysis/repro/run_all.py.", "", "| Prediction | Sealed | Reproduced |", "|---|---|---|"]
md += [f"| {p} | {v['sealed']} | {v['reproduced']} |" for p, v in scorecard.items()]
md += ["", "## Headline numbers", "", "| quantity | value |", "|---|---|"] + [f"| {k} | {v} |" for k, v in results.items()]
md += ["", "## Disagreements", ""] + (failures or ["none"]); (HERE/"REPRO.md").write_text("\n".join(md))
print("\n".join(failures) if failures else "ALL SEALED OUTCOMES REPRODUCED"); sys.exit(1 if failures else 0)
