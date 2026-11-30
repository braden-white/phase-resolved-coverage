# Data

## In this folder
- `taxi_hourly_top60.npy` — 60 × 8760 hourly yellow-taxi pickup counts for the 60 busiest TLC zones, 2023 (hour 0 = 2023-01-01 00:00). Derived from the NYC Taxi & Limousine Commission trip records (38.3M trips), which are public: https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page
- `taxi_zones.npy` — the 60 zone ids, in row order.

The COVID hub's own truth files are Git LFS pointers in a sparse clone, which is why truth for COVID comes from the JHU CSSE repository. Truth for influenza comes from the CDC repositories (final values, plus the weekly `as_of` snapshots used in the vintage analysis). The hubs' data are released under their own terms (see each repository); nothing from them is redistributed here.

Note: the FluSight hub is updated weekly, so a fresh clone contains forecast dates later than those in the paper. The scripts use whatever is present; the 2025-26 season numbers will shift slightly as the season fills in. The logs in `analysis/repro/logs/` record the run of 2026-11-05.
