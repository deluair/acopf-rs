# Hourly grid profiles

VERIFIED on 2026-12-31 against the US Energy Information Administration [Form EIA-930 Hourly Electric Grid Monitor](https://www.eia.gov/electricity/930-content/about.html), calendar 2025 in local standard time. These are byte-for-byte copies of the same filenames staged in `/tmp/sota-data/`. The original staging date is unknown. The checksums pin the vintage because EIA can revise its files.

| Extract | Authority | Data rows | Columns | SHA-256 |
| --- | --- | ---: | ---: | --- |
| [ercot_hourly_2025.csv](ercot_hourly_2025.csv) | ERCO | 8,760 | 6 | `7ff15391e0ea0ff50f24298d3a98f6972095cd49f5e2ae492b4737e8905de84b` |
| [pjm_hourly_2025.csv](pjm_hourly_2025.csv) | PJM | 8,760 | 6 | `3371983e72c79b7cb89eba35afe283fd5b2a920195d5895cc5626bee0bb9aa17` |

## Upstream balance files

- [January–June](https://www.eia.gov/electricity/gridmonitor/sixMonthFiles/EIA930_BALANCE_2025_Jan_Jun.csv), SHA-256 `fac4bb991dfa1dab3b4b35300ccab54ac99be13a40ce91954db8ddafb2816242`.
- [July–December](https://www.eia.gov/electricity/gridmonitor/sixMonthFiles/EIA930_BALANCE_2025_Jul_Dec.csv), SHA-256 `1146158b972439db7c7f4cc7d0491e07644ddbf244d03b8ecb44cb2c833d10f1`.

Filter by Balancing Authority and sort by UTC Time at End of Hour. Subtract seven hours for ERCO or six for PJM to get the hour **start** in fixed local standard time (UTC−6 or UTC−5). `hour_idx` starts at zero. `lst_timestamp` runs from 2025-01-01 00:00 through 2025-12-31 23:00 with no daylight saving shifts.

`demand_mw`, `wind_mw` and `solar_mw` match adjusted demand and adjusted net generation from wind and solar without integrated battery storage. The staged series linearly interpolate missing adjusted values between the nearest valid hours at ERCO indices 8112–8135 inclusive and PJM index 7343. Comparison after interpolation matched all three columns within 1e-8 MW. Adjusted values can also include EIA imputations. `vre_mw` sums the two generation columns. All power fields are hourly averages in MW. These files contain no network topology, nodal voltages or prices.
