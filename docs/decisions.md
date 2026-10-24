# Decisions and legacy quirks

See SCOPE.md for the 2026-10-24 scope decisions. Add quirks as they are confirmed against the IDL oracle.

## Known legacy quirks to reproduce (from earlier attempt; unverified here)

- `mircx_gdt.pro`: unchecked `WHERE` returning -1 zeroes the last VIS channel of unflagged rows.
- `mircx_cal.script`: tautological `t3.mjd eq t3.mjd` in averaged-T3 match.
- `mircx_v2_calchunkavg.pro`: hard-coded 20 min gap ignores `timegap` argument.
- T3 transfer scales switch to 10 h / 90 deg when median phase error > 10 deg and the change persists across later iterations.
